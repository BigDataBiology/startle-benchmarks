"""Production / HPC metagenomic model-bank builder for the proGenomes4 + SPIRE union.

Three resumable stages (sharing all clustering primitives with `bench.bank`):

1. ``select``:
   Reads SPIRE v1 HQ metadata and/or proGenomes4 metadata (+ optional Codetta
   genetic-code calls), filters to HQ genomes (`completeness >= 90`,
   `contamination < 5`, `gunc_pass`), and selects one representative per GTDB
   genus (plus lowest-rank fallback clades for `genus == null` unless
   `--named-genera-only`), keeping species-level resolution for recoded
   lineages (tables 4 & 25). Within each clade, prefers proGenomes4 isolates
   over SPIRE MAGs, then assemblies with `n_contigs <= 200`, then highest
   `completeness - 5 * contamination`, then fewest contigs. Writes a
   deterministic manifest TSV.

2. ``train``:
   Trains one `startle` `.model` file per manifest genome into `--models-dir`
   (skips existing models for clean resume; supports `--shard I/N` for SLURM
   array jobs). Uses `-g 11,4` whenever a genome's translation table is not
   pinned by Codetta.

3. ``cluster``:
   Reads the trained models (using each model's actual fitted `table`), splits
   into four biological strata (`b11`, `a11`, `t4`, `t25`), computes pairwise
   JSD + upstream-motif + start-codon distance matrices (parallelized and
   optionally cached in `--dist-cache` for instant `k` / weighting sweeps),
   runs deterministic weighted PAM (`k_medoids`), and pools clusters via
   `startle bank build`.

Example HPC workflow::

    # 1. Select union clades (add --holdout-benchmark-families for benchmarking)
    python -m bench.bank_hpc select \\
        --spire-meta /data/spire/spire_v1_genome_metadata.tsv.gz \\
        --spire-fasta-template '/data/spire/mags/{genome_id}.fa.gz' \\
        --progenomes-meta /data/progenomes4/genomes.tsv.gz \\
        --progenomes-fasta-template '/data/progenomes4/fna/{genome_id}.fna.gz' \\
        --out work/selected_union.tsv

    # 2. Train models (single node or SLURM array --shard $SLURM_ARRAY_TASK_ID/16)
    python -m bench.bank_hpc train \\
        --manifest work/selected_union.tsv \\
        --models-dir work/models --workers 64

    # 3. Cluster & build banks (reuse --dist-cache to sweep k and weighting)
    python -m bench.bank_hpc cluster \\
        --manifest work/selected_union.tsv \\
        --models-dir work/models --dist-cache work/dist \\
        --k-bact 68 --k-arch 20 --k4 6 --k25 6 \\
        --weighting inv_sqrt_family --workers 64 \\
        --out work/startle_v1_k100.bank.gz
"""

from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import polars as pl

from . import bank, paths

# Curated GTDB taxa known to use table 25 (TGA = Gly) vs table 4 (TGA = Trp);
# matches data/spire_lineages.tsv and is used when Codetta calls are absent.
T25_ORDERS = frozenset({'Absconditabacterales', 'BD1-5'})
T25_PHYLA = frozenset({'Patescibacteria'})
T4_ORDERS = frozenset({'Mycoplasmatales', 'Entomoplasmatales'})

RANK_PREFIX_RE = re.compile(r'^[dpcofgs]__')

MANIFEST_COLUMNS = [
    'genome_id', 'source', 'fasta_path', 'species_cluster',
    'domain', 'phylum', 'class', 'order', 'family', 'genus', 'species',
    'completeness', 'contamination', 'n_contigs', 'gunc_pass',
    'table_hint', 'codetta_table', 'clade_key', 'stratum_hint',
]


def _clean_taxon(val: str | None) -> str | None:
    if val is None:
        return None
    s = RANK_PREFIX_RE.sub('', str(val).strip())
    return s if s and s.lower() not in ('na', 'none', 'null', 'unclassified') else None


def parse_gtdb_taxonomy(tax: str | None) -> dict[str, str | None]:
    """Parse a GTDB semicolon-delimited taxonomy string into clean rank names."""
    ranks = {'domain': None, 'phylum': None, 'class': None, 'order': None,
             'family': None, 'genus': None, 'species': None}
    if not tax:
        return ranks
    prefix_map = {'d__': 'domain', 'p__': 'phylum', 'c__': 'class', 'o__': 'order',
                  'f__': 'family', 'g__': 'genus', 's__': 'species'}
    for part in str(tax).split(';'):
        part = part.strip()
        if len(part) >= 3 and part[:3] in prefix_map:
            ranks[prefix_map[part[:3]]] = _clean_taxon(part[3:])
    return ranks


def _pick_col(cols: set[str], candidates: tuple[str, ...]) -> str | None:
    for c in candidates:
        if c in cols:
            return c
    return None


def _normalize_metadata(
    meta_path: Path,
    source: str,
    fasta_template: str | None = None,
    genome_ids: set[str] | None = None,
) -> pl.DataFrame:
    """Load SPIRE or proGenomes4 metadata into a unified Polars schema."""
    df = pl.read_csv(meta_path, separator='\t', infer_schema_length=20000,
                     null_values=['', 'NA', 'NaN', 'null', 'None'])
    cols = set(df.columns)

    id_col = _pick_col(cols, ('genome_id', 'genome', 'accession', 'biosample', 'id'))
    if id_col is None:
        raise ValueError(f'{meta_path}: could not find genome ID column in {sorted(cols)}')
    if genome_ids is not None:
        df = df.filter(pl.col(id_col).cast(pl.String).is_in(genome_ids))

    # Extract taxonomy from either separate rank columns or a single GTDB string.
    tax_col = _pick_col(cols, ('gtdb_taxonomy', 'gtdb_tax', 'taxonomy'))
    rank_names = ('domain', 'phylum', 'class', 'order', 'family', 'genus', 'species')
    have_ranks = all(r in cols for r in ('domain', 'phylum', 'family', 'genus'))
    if have_ranks:
        rank_exprs = [
            pl.col(r).cast(pl.String).str.replace(r'^[dpcofgs]__', '').replace({'': None}).alias(r)
            if r in cols else pl.lit(None, dtype=pl.String).alias(r)
            for r in rank_names
        ]
        df = df.with_columns(rank_exprs)
    elif tax_col is not None:
        parsed = [parse_gtdb_taxonomy(t) for t in df[tax_col].to_list()]
        df = df.with_columns([
            pl.Series(r, [row[r] for row in parsed], dtype=pl.String) for r in rank_names
        ])
    else:
        raise ValueError(f'{meta_path}: need rank columns or gtdb_taxonomy column')

    sp_col = _pick_col(cols, ('spire_cluster', 'species_cluster', 'specI', 'speci', 'mOTU', 'species'))
    comp_col = _pick_col(cols, ('completeness', 'checkm2_completeness', 'checkm_completeness'))
    cont_col = _pick_col(cols, ('contamination', 'checkm2_contamination', 'checkm_contamination'))
    ctg_col = _pick_col(cols, ('n_contigs', 'contigs', 'num_contigs'))
    gunc_col = _pick_col(cols, ('gunc_pass', 'gunc_passed'))
    tbl_col = _pick_col(cols, ('translation_table', 'gcode', 'genetic_code'))
    fa_col = _pick_col(cols, ('fasta_path', 'fna_path', 'path'))

    exprs: list[pl.Expr] = [
        pl.col(id_col).cast(pl.String).alias('genome_id'),
        pl.lit(source).alias('source'),
        (pl.col(sp_col).cast(pl.String) if sp_col else pl.col(id_col).cast(pl.String)).alias('species_cluster'),
        (pl.col(comp_col).cast(pl.Float64) if comp_col else pl.lit(100.0)).alias('completeness'),
        (pl.col(cont_col).cast(pl.Float64) if cont_col else pl.lit(0.0)).alias('contamination'),
        (pl.col(ctg_col).cast(pl.Int64) if ctg_col else pl.lit(1)).alias('n_contigs'),
        (pl.col(tbl_col).cast(pl.Int64) if tbl_col else pl.lit(None, dtype=pl.Int64)).alias('table_hint'),
    ]
    if gunc_col is not None:
        dtype = df.schema[gunc_col]
        if dtype == pl.Boolean:
            exprs.append(pl.col(gunc_col).fill_null(False).alias('gunc_pass'))
        elif dtype.is_numeric():
            exprs.append((pl.col(gunc_col) == 1).fill_null(False).alias('gunc_pass'))
        else:
            exprs.append(
                pl.col(gunc_col).cast(pl.String).str.to_lowercase()
                .is_in(['true', '1', '1.0', 'pass', 'passed', 'yes'])
                .fill_null(False)
                .alias('gunc_pass')
            )
    else:
        exprs.append(pl.lit(True).alias('gunc_pass'))

    if fa_col is not None:
        exprs.append(pl.col(fa_col).cast(pl.String).alias('fasta_path'))
    elif fasta_template is not None:
        ids = df[id_col].cast(pl.String).to_list()
        paths_list = [fasta_template.format(genome_id=gid) for gid in ids]
        exprs.append(pl.Series('fasta_path', paths_list, dtype=pl.String))
    else:
        raise ValueError(f'{meta_path}: no fasta_path column and no --{source}-fasta-template provided')

    out = df.with_columns(exprs).select([
        'genome_id', 'source', 'fasta_path', 'species_cluster',
        'domain', 'phylum', 'class', 'order', 'family', 'genus', 'species',
        'completeness', 'contamination', 'n_contigs', 'gunc_pass', 'table_hint',
    ])
    return out.filter(pl.col('completeness').is_not_null() & pl.col('contamination').is_not_null())


def classify_recoded_stratum(
    table: int,
    domain: str | None,
    phylum: str | None,
    order: str | None,
    codetta_table: int | None,
) -> str:
    """Assign a genome to one of the four clustering strata: b11, a11, t4, t25."""
    if table == 4:
        if codetta_table == 25:
            return 't25'
        if codetta_table == 4:
            return 't4'
        if (order in T25_ORDERS) or (phylum in T25_PHYLA):
            return 't25'
        return 't4'
    return 'a11' if domain == 'Archaea' else 'b11'


def select_union_clades(
    frames: list[pl.DataFrame],
    codetta: pl.DataFrame | None = None,
    min_completeness: float = 90.0,
    max_contamination: float = 5.0,
    recoded_min_completeness: float = 85.0,
    preferred_max_contigs: int = 200,
    include_no_genus: bool = True,
    holdout_benchmark_families: bool = False,
) -> pl.DataFrame:
    """Combine proGenomes4 and SPIRE HQ metadata and select 1 representative per
    clade (genus + optional no-genus fallback for table 11; species cluster for
    recoded table 4 / 25 lineages)."""
    if not frames:
        raise ValueError('at least one metadata source is required')
    df = pl.concat(frames, how='vertical_relaxed')

    if codetta is not None and codetta.height > 0:
        cod = codetta.select(
            pl.col('genome_id').cast(pl.String),
            pl.col('codetta_table').cast(pl.Int64),
            pl.col('tga_n_used').cast(pl.Int64) if 'tga_n_used' in codetta.columns else pl.lit(999, dtype=pl.Int64).alias('tga_n_used'),
        ).unique('genome_id', keep='first')
        df = df.join(cod, on='genome_id', how='left')
    else:
        df = df.with_columns(
            pl.lit(None, dtype=pl.Int64).alias('codetta_table'),
            pl.lit(None, dtype=pl.Int64).alias('tga_n_used'),
        )

    # Filter out chimeric/low-quality genomes.
    df = df.filter(pl.col('gunc_pass') == True)  # noqa: E712

    if holdout_benchmark_families:
        base_fam = pl.col('family').str.replace(r'_[A-Z]+$', '')
        df = df.filter(pl.col('family').is_null() | ~base_fam.is_in(bank.BENCHMARK_FAMILIES))

    if not include_no_genus:
        df = df.filter(pl.col('genus').is_not_null())

    # Identify likely recoded candidates so they can be kept at species resolution
    # (and with slightly relaxed completeness threshold).
    is_recoded = (
        (
            pl.col('codetta_table').is_in([4, 25]).fill_null(False)
            & (pl.col('tga_n_used').fill_null(0) >= 100)
        )
        | (
            pl.col('codetta_table').is_null()
            & (
                pl.col('table_hint').is_in([4, 25]).fill_null(False)
                | pl.col('order').is_in(T25_ORDERS | T4_ORDERS).fill_null(False)
            )
        )
    ).fill_null(False)
    df = df.with_columns(
        _is_recoded=is_recoded,
        _source_rank=pl.when(pl.col('source') == 'progenomes4').then(0).otherwise(1),
        _contig_tier=pl.when(pl.col('n_contigs').fill_null(999999) <= preferred_max_contigs).then(0).otherwise(1),
        _qscore=pl.col('completeness') - 5.0 * pl.col('contamination'),
    )
    df = df.filter(
        (pl.col('contamination') < max_contamination)
        & (
            (pl.col('_is_recoded') & (pl.col('completeness') >= recoded_min_completeness))
            | (~pl.col('_is_recoded') & (pl.col('completeness') >= min_completeness))
        )
    )

    # Keep only Bacteria and Archaea (drop unplaced/viral if any).
    df = df.filter(pl.col('domain').is_in(['Bacteria', 'Archaea']))

    # Assign preliminary stratum and deduplication key:
    # - Recoded (t4/t25): deduplicate at species_cluster level.
    # - Table 11 (b11/a11): deduplicate at genus level (+ family -> order -> species_cluster fallback).
    stratum_expr = (
        pl.when(pl.col('_is_recoded') & (
            (pl.col('codetta_table') == 25)
            | (pl.col('codetta_table').is_null() & (pl.col('order').is_in(T25_ORDERS) | pl.col('phylum').is_in(T25_PHYLA)))
        )).then(pl.lit('t25'))
        .when(pl.col('_is_recoded')).then(pl.lit('t4'))
        .when(pl.col('domain') == 'Archaea').then(pl.lit('a11'))
        .otherwise(pl.lit('b11'))
    )
    clade_expr = (
        pl.when(pl.col('_is_recoded'))
        .then(pl.coalesce([pl.col('species_cluster'), pl.col('species'), pl.col('genome_id')]))
        .otherwise(pl.coalesce([pl.col('genus'), pl.col('family'), pl.col('order'), pl.col('species_cluster'), pl.col('genome_id')]))
    )
    df = df.with_columns(
        stratum_hint=stratum_expr,
        clade_key=clade_expr,
    )

    # Deterministic priority within each (stratum_hint, clade_key):
    # proGenomes4 isolate > SPIRE MAG, then contiguous <= preferred_max_contigs,
    # then highest quality score, then fewest contigs, then genome_id.
    selected = (
        df.sort(
            ['_source_rank', '_contig_tier', '_qscore', 'n_contigs', 'genome_id'],
            descending=[False, False, True, False, False],
        )
        .unique(subset=['stratum_hint', 'clade_key'], keep='first', maintain_order=True)
        .sort(['stratum_hint', 'genome_id'])
        .select(MANIFEST_COLUMNS)
    )
    return selected


def parse_shard(spec: str | None) -> tuple[int, int]:
    """Parse `--shard I/N` (0-indexed) into `(idx, total)`."""
    if not spec:
        return 0, 1
    parts = spec.split('/')
    if len(parts) != 2:
        raise ValueError(f'invalid --shard {spec!r}: expected I/N (0-indexed)')
    idx, total = int(parts[0]), int(parts[1])
    if total < 1 or not (0 <= idx < total):
        raise ValueError(f'invalid --shard {spec!r}: require 0 <= I < N and N >= 1')
    return idx, total


def shard_rows(rows: list[dict], shard_idx: int, shard_total: int) -> list[dict]:
    """Deterministically partition `rows` across `shard_total` shards."""
    return [r for i, r in enumerate(rows) if i % shard_total == shard_idx]


def model_path_for(models_dir: Path, genome_id: str) -> Path:
    safe_id = genome_id.replace('/', '_')
    return models_dir / f'{safe_id}.model'


def read_model_table(model_path: Path) -> int:
    """Read the fitted `table <N>` line from a `startle-model v1` file."""
    with open(model_path) as f:
        for line in f:
            s = line.strip()
            if s.startswith('table '):
                return int(s.split()[1])
    raise ValueError(f'{model_path}: missing table header')


def _train_manifest_one(args: tuple[dict, str, str, Path, bool]) -> tuple[str, Path, bool]:
    row, binary, model_name, models_dir, auto_table = args
    gid = row['genome_id']
    mpath = model_path_for(models_dir, gid)
    if mpath.exists() and mpath.stat().st_size > 0:
        return gid, mpath, False

    fa = Path(row['fasta_path'])
    if not fa.exists():
        raise FileNotFoundError(f'{gid}: FASTA not found at {fa}')

    cod = row.get('codetta_table')
    if cod in (4, 25):
        tbl_arg = '4'
    elif cod == 11:
        tbl_arg = '11'
    elif auto_table:
        tbl_arg = '11,4'
    else:
        hint = row.get('table_hint')
        tbl_arg = '4' if hint in (4, 25) else '11'

    comment = (
        f"genome={gid} source={row.get('source') or 'unk'} "
        f"domain={row.get('domain') or 'unk'} phylum={row.get('phylum') or 'unk'} "
        f"family={row.get('family') or 'unk'} genus={row.get('genus') or 'unk'}"
    )
    tmp = mpath.with_suffix('.model.tmp')
    subprocess.run(
        [binary, 'predict', '-i', str(fa), '-g', tbl_arg,
         '--model', model_name, '--save-model', str(tmp),
         '--model-comment', comment],
        check=True, capture_output=True,
    )
    tmp.replace(mpath)
    return gid, mpath, True


def _dist_cache_key(genome_ids: list[str]) -> str:
    h = hashlib.sha256('\n'.join(genome_ids).encode()).hexdigest()
    return h[:16]


def load_or_compute_dist(
    grp: str,
    entries: list[tuple[str, int, Path, dict]],
    workers: int,
    dist_cache: Path | None,
) -> tuple[np.ndarray, list[float]]:
    if not entries:
        return np.zeros((0, 0), dtype=np.float64), []
    gids = [e[0] for e in entries]
    key = _dist_cache_key(gids)
    cache_file = dist_cache / f'{grp}_{len(entries)}_{key}.npz' if dist_cache is not None else None
    if cache_file is not None and cache_file.exists():
        z = np.load(cache_file)
        return z['dist'], z['gcs'].tolist()
    dist, gcs = bank.compute_distance_matrix(entries, workers=workers)
    if cache_file is not None:
        dist_cache.mkdir(parents=True, exist_ok=True)
        np.savez(cache_file, dist=dist, gcs=np.asarray(gcs, dtype=np.float64))
    return dist, gcs


def cmd_select(a: argparse.Namespace) -> int:
    frames: list[pl.DataFrame] = []
    if a.progenomes_meta:
        frames.append(_normalize_metadata(Path(a.progenomes_meta), 'progenomes4', a.progenomes_fasta_template))
    if a.spire_meta:
        frames.append(_normalize_metadata(Path(a.spire_meta), 'spire', a.spire_fasta_template))
    if not frames:
        raise SystemExit('error: specify at least one of --spire-meta or --progenomes-meta')

    codetta = pl.read_csv(a.codetta, separator='\t') if a.codetta else None
    if codetta is not None and 'source' in codetta.columns and a.spire_meta and not a.progenomes_meta:
        codetta = codetta.filter(pl.col('source') == 'spire')

    selected = select_union_clades(
        frames,
        codetta=codetta,
        min_completeness=a.min_completeness,
        max_contamination=a.max_contamination,
        recoded_min_completeness=a.recoded_min_completeness,
        preferred_max_contigs=a.preferred_max_contigs,
        include_no_genus=not a.named_genera_only,
        holdout_benchmark_families=a.holdout_benchmark_families,
    )
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    selected.write_csv(out, separator='\t')

    print(f'Wrote {selected.height:,} selected clades to {out}')
    print('By source:', selected.group_by('source').len().sort('source').to_dicts())
    print('By stratum_hint:', selected.group_by('stratum_hint').len().sort('stratum_hint').to_dicts())
    print('Phyla:', selected['phylum'].drop_nulls().n_unique(),
          '| Families:', selected['family'].drop_nulls().n_unique(),
          '| Named genera:', selected['genus'].drop_nulls().n_unique(),
          '| No-genus:', selected.filter(pl.col('genus').is_null()).height)
    return 0


def cmd_train(a: argparse.Namespace) -> int:
    t0 = time.monotonic()
    df = pl.read_csv(a.manifest, separator='\t', infer_schema_length=20000, null_values=[''])
    rows = df.to_dicts()
    shard_idx, shard_total = parse_shard(a.shard)
    rows = shard_rows(rows, shard_idx, shard_total)

    models_dir = Path(a.models_dir)
    models_dir.mkdir(parents=True, exist_ok=True)
    jobs = [(r, a.binary, a.model, models_dir, not a.no_auto_table) for r in rows]
    newly = 0
    with concurrent.futures.ProcessPoolExecutor(max_workers=a.workers) as ex:
        for _, _, did_train in ex.map(_train_manifest_one, jobs):
            newly += int(did_train)
    print(f'Shard {shard_idx}/{shard_total}: {len(rows):,} models ready '
          f'({newly:,} newly trained, {len(rows) - newly:,} cached) in {time.monotonic() - t0:.1f}s',
          flush=True)
    return 0


def cmd_cluster(a: argparse.Namespace) -> int:
    t0 = time.monotonic()
    df = pl.read_csv(a.manifest, separator='\t', infer_schema_length=20000, null_values=[''])
    models_dir = Path(a.models_dir)
    dist_cache = Path(a.dist_cache) if a.dist_cache else None

    by_grp: dict[str, list[tuple[str, int, Path, dict]]] = {'b11': [], 'a11': [], 't4': [], 't25': []}
    missing = 0
    for row in df.to_dicts():
        gid = row['genome_id']
        mpath = model_path_for(models_dir, gid)
        if not mpath.exists():
            missing += 1
            continue
        tbl = read_model_table(mpath)
        cod = row.get('codetta_table')
        grp = classify_recoded_stratum(tbl, row.get('domain'), row.get('phylum'), row.get('order'), cod)
        by_grp[grp].append((gid, tbl, mpath, row))

    if missing and not a.allow_missing:
        raise SystemExit(f'error: {missing} trained models missing from {models_dir} (pass --allow-missing to proceed)')
    print(f"Loaded models: b11={len(by_grp['b11']):,} a11={len(by_grp['a11']):,} "
          f"t4={len(by_grp['t4']):,} t25={len(by_grp['t25']):,} (missing={missing})", flush=True)

    clusters: list[tuple[str, list[Path]]] = []
    for grp, k, wt in (
        ('b11', a.k_bact, a.weighting),
        ('a11', a.k_arch, a.weighting),
        ('t4', a.k4, 'none'),
        ('t25', a.k25, 'none'),
    ):
        ge = by_grp[grp]
        if not ge or k <= 0:
            continue
        tg = time.monotonic()
        dist, gcs = load_or_compute_dist(grp, ge, workers=a.workers, dist_cache=dist_cache)
        print(f'Distance {grp} (N={len(ge):,}) ready in {time.monotonic() - tg:.1f}s', flush=True)
        clusters.extend(bank.cluster_table(ge, k, grp, weighting=wt, workers=a.workers, dist_and_gcs=(dist, gcs)))

    out_path = Path(a.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    plain_path = out_path.with_suffix('') if out_path.name.endswith('.gz') else out_path
    spec_path = plain_path.with_suffix('.spec.tsv')
    with open(spec_path, 'w') as f:
        for name, mpaths in clusters:
            for mp in mpaths:
                f.write(f'{name}\t{mp}\n')

    comment = (
        f"union-bank weight={a.weighting} "
        f"b11={len(by_grp['b11'])}->{a.k_bact} a11={len(by_grp['a11'])}->{a.k_arch} "
        f"t4={len(by_grp['t4'])}->{a.k4} t25={len(by_grp['t25'])}->{a.k25}"
    )
    if a.comment:
        comment = f'{a.comment} {comment}'
    subprocess.run([a.binary, 'bank', 'build', '-o', str(out_path),
                    '--spec', str(spec_path), '--comment', comment], check=True)
    print(f'Built {out_path} ({len(clusters)} models, {out_path.stat().st_size / 1e6:.2f} MB) '
          f'in {time.monotonic() - t0:.1f}s', flush=True)
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog='python -m bench.bank_hpc',
                                description='3-stage HPC model-bank builder for proGenomes4 + SPIRE.')
    sub = p.add_subparsers(dest='cmd', required=True)

    ps = sub.add_parser('select', help='Select deduplicated HQ clade representatives from metadata')
    ps.add_argument('--spire-meta', help='path to spire_v1_genome_metadata.tsv.gz')
    ps.add_argument('--spire-fasta-template', help='Python format template, e.g. /data/spire/{genome_id}.fa.gz')
    ps.add_argument('--progenomes-meta', help='path to proGenomes4 metadata TSV(.gz)')
    ps.add_argument('--progenomes-fasta-template', help='Python format template, e.g. /data/pg4/{genome_id}.fna.gz')
    ps.add_argument('--codetta', help='optional Codetta TSV (genome_id, codetta_table, tga_n_used)')
    ps.add_argument('--min-completeness', type=float, default=90.0)
    ps.add_argument('--max-contamination', type=float, default=5.0)
    ps.add_argument('--recoded-min-completeness', type=float, default=85.0)
    ps.add_argument('--preferred-max-contigs', type=int, default=200)
    ps.add_argument('--named-genera-only', action='store_true', help='drop genomes with genus == null')
    ps.add_argument('--holdout-benchmark-families', action='store_true',
                    help='strictly exclude the 22 benchmark GTDB families (for evaluation banks)')
    ps.add_argument('--out', required=True, help='output manifest TSV')
    ps.set_defaults(func=cmd_select)

    pt = sub.add_parser('train', help='Train startle .model files for a selected manifest')
    pt.add_argument('--manifest', required=True, help='manifest TSV from `select`')
    pt.add_argument('--models-dir', required=True, help='directory for trained .model files')
    pt.add_argument('--shard', help='optional 0-indexed shard I/N for SLURM array jobs')
    pt.add_argument('--workers', type=int, default=8)
    pt.add_argument('--no-auto-table', action='store_true',
                    help='use metadata table_hint instead of `-g 11,4` when Codetta is absent')
    pt.add_argument('--model', default='coding-start-context-mix-length-beta-seed-overlap-gen-stopfree')
    pt.add_argument('--binary', default=str(paths.STARTLE_BIN))
    pt.set_defaults(func=cmd_train)

    pc = sub.add_parser('cluster', help='Cluster trained models and build a startle-bank file')
    pc.add_argument('--manifest', required=True, help='manifest TSV from `select`')
    pc.add_argument('--models-dir', required=True, help='directory of trained .model files')
    pc.add_argument('--dist-cache', help='optional directory to cache pairwise distance matrices (.npz)')
    pc.add_argument('--k-bact', type=int, default=68)
    pc.add_argument('--k-arch', type=int, default=20)
    pc.add_argument('--k4', type=int, default=6)
    pc.add_argument('--k25', type=int, default=6)
    pc.add_argument('--weighting', choices=('none', 'inv_sqrt_family', 'inv_family'), default='inv_sqrt_family')
    pc.add_argument('--workers', type=int, default=8)
    pc.add_argument('--allow-missing', action='store_true')
    pc.add_argument('--comment', default='')
    pc.add_argument('--binary', default=str(paths.STARTLE_BIN))
    pc.add_argument('--out', required=True, help='output startle-bank path (.bank or .bank.gz)')
    pc.set_defaults(func=cmd_cluster)

    return p


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    return args.func(args)


if __name__ == '__main__':
    sys.exit(main())
