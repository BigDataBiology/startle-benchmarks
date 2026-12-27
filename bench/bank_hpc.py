"""Production / HPC metagenomic model-bank builder for GlobDB r232 (or SPIRE/proGenomes).

Four reproducible, resumable stages (sharing clustering primitives with `bench.bank`):

1. ``select``:
   Reads GlobDB r232 metadata (downloaded from public globdb.org via
   `python -m bench.globdb fetch`, or an existing mirror via `--globdb-dir` /
   `$GLOBDB_DIR`) and/or SPIRE/proGenomes metadata, filters to HQ genomes
   (`completeness >= 90`, `contamination < 5`, `gunc_pass`), and selects one
   representative per GTDB genus (plus lowest-rank fallback clades for
   `genus == null` unless `--named-genera-only`), keeping species-level
   resolution for candidate recoded lineages (metadata table 4/25 or curated
   recoded orders) so no recoded species are collapsed before training. Within
   each clade, prefers RefSeq isolates (`GCF_`) > proGenomes > GenBank (`GCA_`)
   > MAGs, then assemblies with `n_contigs <= 200` and `contamination < 2%`,
   then highest `completeness - 5 * contamination`, then fewest contigs. Writes
   a deterministic manifest TSV.

2. ``train``:
   Trains one `startle` `.model` file per manifest genome into `--models-dir`
   using `startle`'s built-in `-g 11,4` translation-table auto-detection (skips
   existing models for clean resume; supports `--shard I/N` for SLURM array
   jobs). Any `startle` quality warning flags (`not_one_genome`, `mixed_code`,
   `weak_coding_model`, `no_genes`) are recorded in `<id>.flags` so chimeric or
   degenerate MAGs are automatically excluded in `cluster`.

3. ``codetta`` *(required)*:
   Finds every manifest genome where `startle -g 11,4` fitted `table 4` (and
   was not flagged as chimeric/degenerate) and runs pinned Codetta
   (`bench.codetta` / `bench.codetta_run`, `seed=0`) on each one (resumable per
   genome under `--codetta-dir`; supports `--shard I/N`). When Codetta assigns
   `table 11`, re-trains that genome with `-g 11` into `<models-dir>/<id>.t11.model`.
   Table 4 (`TGA=W`) and Table 25 (`TGA=G`) assignments require at least
   `--min-tga-used` (default `100`) aligned TGA columns so small amounts of
   contamination cannot produce weak false positives.

4. ``cluster``:
   Always uses `table 11` when `startle -g 11,4` chose `table 11`; for every
   genome where `startle` chose `table 4`, requires a Codetta verification
   result from `--codetta-dir`:
   - Codetta `4` with `tga_n_used >= 100`  -> `t4` (species resolution)
   - Codetta `25` with `tga_n_used >= 100` -> `t25` (species resolution)
   - Codetta `11`                          -> re-trained `.t11.model` in `b11`/`a11`
   - Codetta weak (`tga_n_used < 100`) or other code -> excluded
   Excludes any model carrying a `startle` warning flag (`not_one_genome`,
   `mixed_code`, `weak_coding_model`, `no_genes`), deduplicates `b11`/`a11` to
   1 best rep per `genus_clade_key`, computes pairwise distance matrices
   (parallelized and optionally cached in `--dist-cache`), runs deterministic
   weighted PAM (`k_medoids`), and pools clusters via `startle bank build`.

Example workflow (download GlobDB r232 publicly, or pass `--globdb-dir` / `$GLOBDB_DIR`)::

    # 0. Download public GlobDB r232 (skip if using an existing mirror via $GLOBDB_DIR)
    pixi run globdb-fetch

    # 1. Select clades (add --holdout-benchmark-families for benchmarking)
    python -m bench.bank_hpc select --globdb --out generated/bank_globdb_r232/selected.tsv

    # 2. Train models with startle -g 11,4 (or use `pixi run bank` via bench/jug_bank.py)
    python -m bench.bank_hpc train \\
        --manifest generated/bank_globdb_r232/selected.tsv \\
        --models-dir generated/bank_globdb_r232/models --workers 64

    # 3. Required Codetta verification on all startle-detected table-4 genomes
    python -m bench.bank_hpc codetta \\
        --manifest generated/bank_globdb_r232/selected.tsv \\
        --models-dir generated/bank_globdb_r232/models \\
        --codetta-dir generated/bank_globdb_r232/codetta \\
        --workers 16 --codetta-jobs 4

    # 4. Cluster & build banks (reuse --dist-cache to sweep k and weighting)
    python -m bench.bank_hpc cluster \\
        --manifest generated/bank_globdb_r232/selected.tsv \\
        --models-dir generated/bank_globdb_r232/models \\
        --codetta-dir generated/bank_globdb_r232/codetta \\
        --dist-cache generated/bank_globdb_r232/dist \\
        --k-bact 68 --k-arch 20 --k4 6 --k25 6 \\
        --weighting inv_sqrt_family --workers 64 \\
        --out generated/bank_globdb_r232/banks/startle_globdb_k100.bank.gz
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

from . import bank, codetta as codetta_mod, globdb, paths

# Curated GTDB recoded orders (matching data/spire_lineages.tsv), used ONLY in
# `select` so candidate recoded lineages stay at species resolution until
# `train` (`startle -g 11,4`) and `codetta` verify them from sequence evidence.
RECODED_HINT_ORDERS = frozenset({'Absconditabacterales', 'BD1-5', 'Mycoplasmatales', 'Entomoplasmatales'})

# `startle` stderr warning flags that indicate chimeric, mixed-code, or
# degenerate assemblies unfit for pooling into a reference model bank.
# (`heterogeneous_contigs` is a `note:`, not a warning, and is retained.)
REJECT_STARTLE_FLAGS = frozenset({'not_one_genome', 'mixed_code', 'weak_coding_model', 'no_genes'})
STARTLE_FLAG_RE = re.compile(r'^startle: warning: flag (\w+):', re.M)

DEFAULT_MIN_TGA_USED = 100

# Source ranking within a clade (lower = preferred): isolates before MAGs.
SOURCE_RANK: dict[str, int] = {
    'refseq': 0,
    'progenomes4': 1,
    'genbank': 2,
    'mag': 3,
    'spire': 3,
}

RANK_PREFIX_RE = re.compile(r'^[dpcofgs]__')
GTDB_SUFFIX_RE = re.compile(r'_[A-Z]+$')


def is_benchmark_family(family: str | None) -> bool:
    """True if `family` (ignoring GTDB polyphyletic `_A`/`_B` suffixes) belongs
    to the 22 held-out benchmark families in `bank.BENCHMARK_FAMILIES`."""
    if not family:
        return False
    return GTDB_SUFFIX_RE.sub('', str(family)) in bank.BENCHMARK_FAMILIES

MANIFEST_COLUMNS = [
    'genome_id', 'source', 'fasta_path', 'species_cluster',
    'domain', 'phylum', 'class', 'order', 'family', 'genus', 'species',
    'completeness', 'contamination', 'n_contigs', 'gunc_pass',
    'table_hint', 'clade_key', 'genus_clade_key', 'stratum_hint',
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


def select_union_clades(
    frames: list[pl.DataFrame],
    min_completeness: float = 90.0,
    max_contamination: float = 5.0,
    preferred_max_contamination: float = 2.0,
    recoded_min_completeness: float = 85.0,
    preferred_max_contigs: int = 200,
    max_genera_per_family: int = 0,
    include_no_genus: bool = True,
    holdout_benchmark_families: bool = False,
) -> pl.DataFrame:
    """Select 1 representative per clade from GlobDB r232 and/or SPIRE/proGenomes
    metadata (genus + optional no-genus fallback for table 11; species cluster
    for candidate recoded lineages, later decided by `startle -g 11,4` + Codetta).
    If `max_genera_per_family > 0`, caps Bacterial table-11 (`b11`) clades per
    GTDB family while keeping all Archaeal (`a11`) and recoded candidates."""
    if not frames:
        raise ValueError('at least one metadata source is required')
    df = pl.concat(frames, how='vertical_relaxed')

    # Filter out chimeric/low-quality genomes.
    df = df.filter(pl.col('gunc_pass') == True)  # noqa: E712

    if holdout_benchmark_families:
        base_fam = pl.col('family').str.replace(r'_[A-Z]+$', '')
        df = df.filter(pl.col('family').is_null() | ~base_fam.is_in(bank.BENCHMARK_FAMILIES))

    if not include_no_genus:
        df = df.filter(pl.col('genus').is_not_null())

    # Keep candidate recoded lineages at species resolution (with slightly
    # relaxed completeness) so none are collapsed before `startle -g 11,4` +
    # Codetta verify them from sequence evidence.
    is_recoded = (
        pl.col('table_hint').is_in([4, 25]).fill_null(False)
        | pl.col('order').is_in(RECODED_HINT_ORDERS).fill_null(False)
    ).fill_null(False)
    source_rank_expr = pl.col('source').replace_strict(SOURCE_RANK, default=4, return_dtype=pl.Int64)
    df = df.with_columns(
        _is_recoded=is_recoded,
        _source_rank=source_rank_expr,
        _contig_tier=pl.when(pl.col('n_contigs').fill_null(999999) <= preferred_max_contigs).then(0).otherwise(1),
        _contam_tier=pl.when(pl.col('contamination') < preferred_max_contamination).then(0).otherwise(1),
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

    stratum_expr = (
        pl.when(pl.col('_is_recoded')).then(pl.lit('recoded_cand'))
        .when(pl.col('domain') == 'Archaea').then(pl.lit('a11'))
        .otherwise(pl.lit('b11'))
    )
    genus_clade_expr = pl.coalesce([
        pl.col('genus'), pl.col('family'), pl.col('order'), pl.col('species_cluster'), pl.col('genome_id'),
    ])
    clade_expr = (
        pl.when(pl.col('_is_recoded'))
        .then(pl.coalesce([pl.col('species_cluster'), pl.col('species'), pl.col('genome_id')]))
        .otherwise(genus_clade_expr)
    )
    df = df.with_columns(
        stratum_hint=stratum_expr,
        genus_clade_key=genus_clade_expr,
        clade_key=clade_expr,
    )

    # Deterministic priority within each (stratum_hint, clade_key):
    # RefSeq/proGenomes > GenBank > MAG, then contiguous <= preferred_max_contigs,
    # then low contamination (< 2%), then highest qscore, then fewest contigs, then genome_id.
    selected = (
        df.sort(
            ['_source_rank', '_contig_tier', '_contam_tier', '_qscore', 'n_contigs', 'genome_id'],
            descending=[False, False, False, True, False, False],
        )
        .unique(subset=['stratum_hint', 'clade_key'], keep='first', maintain_order=True)
    )
    if max_genera_per_family > 0:
        b11 = selected.filter(pl.col('stratum_hint') == 'b11')
        rest = selected.filter(pl.col('stratum_hint') != 'b11')
        b11 = (
            b11.with_columns(_fam_key=pl.coalesce([pl.col('family'), pl.col('order'), pl.col('genome_id')]))
            .sort(
                ['_fam_key', '_source_rank', '_contig_tier', '_contam_tier', '_qscore', 'n_contigs', 'genome_id'],
                descending=[False, False, False, False, True, False, False],
            )
            .with_columns(_fam_rank=pl.int_range(pl.len()).over('_fam_key'))
            .filter(pl.col('_fam_rank') < max_genera_per_family)
            .drop(['_fam_key', '_fam_rank'])
        )
        selected = pl.concat([b11, rest], how='vertical_relaxed')

    return selected.sort(['stratum_hint', 'genome_id']).select(MANIFEST_COLUMNS)


def attach_globdb_fasta_paths(selected: pl.DataFrame, globdb_dir: Path) -> pl.DataFrame:
    """Resolve `fasta_path` for any selected rows with empty `fasta_path`
    against `globdb_dir/globdb_r232_genome_fasta/`."""
    need_ids = set(selected.filter(pl.col('fasta_path') == '')['genome_id'].to_list())
    if not need_ids:
        return selected
    path_map = globdb.resolve_fasta_paths(globdb_dir, need_ids)
    missing = sorted(need_ids - set(path_map))
    if missing:
        raise FileNotFoundError(
            f'{len(missing)} selected GlobDB genomes missing FASTA files under {globdb_dir / globdb.FASTA_SUBDIR} '
            f'(e.g. {missing[:5]})'
        )
    filled = [
        path_map[gid] if (fp == '' or fp is None) else fp
        for gid, fp in zip(selected['genome_id'].to_list(), selected['fasta_path'].to_list())
    ]
    return selected.with_columns(pl.Series('fasta_path', filled, dtype=pl.String))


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


def model_path_for(models_dir: Path, genome_id: str, forced_t11: bool = False) -> Path:
    safe_id = genome_id.replace('/', '_')
    suffix = '.t11.model' if forced_t11 else '.model'
    return models_dir / f'{safe_id}{suffix}'


def codetta_path_for(codetta_dir: Path, genome_id: str) -> Path:
    safe_id = genome_id.replace('/', '_')
    return codetta_dir / f'{safe_id}.codetta'


def read_model_table(model_path: Path) -> int:
    """Read the fitted `table <N>` line from a `startle-model v1` file."""
    with open(model_path) as f:
        for line in f:
            s = line.strip()
            if s.startswith('table '):
                return int(s.split()[1])
    raise ValueError(f'{model_path}: missing table header')


def _model_comment(row: dict) -> str:
    return (
        f"genome={row['genome_id']} source={row.get('source') or 'unk'} "
        f"domain={row.get('domain') or 'unk'} phylum={row.get('phylum') or 'unk'} "
        f"family={row.get('family') or 'unk'} genus={row.get('genus') or 'unk'}"
    )


def flags_path_for(models_dir: Path, genome_id: str, forced_t11: bool = False) -> Path:
    safe_id = genome_id.replace('/', '_')
    suffix = '.t11.flags' if forced_t11 else '.flags'
    return models_dir / f'{safe_id}{suffix}'


def read_model_flags(models_dir: Path, genome_id: str, forced_t11: bool = False) -> set[str]:
    fpath = flags_path_for(models_dir, genome_id, forced_t11=forced_t11)
    if not fpath.exists():
        return set()
    return {line.strip() for line in fpath.read_text().splitlines() if line.strip()}


def _run_startle_train(row: dict, binary: str, model_name: str, mpath: Path, table_arg: str) -> bool:
    if mpath.exists() and mpath.stat().st_size > 0:
        return False
    fa = Path(row['fasta_path'])
    if not fa.exists():
        raise FileNotFoundError(f"{row['genome_id']}: FASTA not found at {fa}")
    tmp = mpath.with_suffix('.model.tmp')
    res = subprocess.run(
        [binary, 'predict', '-i', str(fa), '-g', table_arg,
         '--model', model_name, '--save-model', str(tmp),
         '--model-comment', _model_comment(row)],
        check=True, capture_output=True, text=True,
    )
    flags = sorted(set(STARTLE_FLAG_RE.findall(res.stderr or '')))
    fpath = mpath.with_suffix('.flags')
    if flags:
        fpath.write_text('\n'.join(flags) + '\n')
    elif fpath.exists():
        fpath.unlink()
    tmp.replace(mpath)
    return True


def _train_manifest_one(args: tuple[dict, str, str, Path]) -> tuple[str, Path, bool]:
    row, binary, model_name, models_dir = args
    gid = row['genome_id']
    mpath = model_path_for(models_dir, gid, forced_t11=False)
    did = _run_startle_train(row, binary, model_name, mpath, '11,4')
    return gid, mpath, did


def _codetta_verify_one(
    args: tuple[dict, Path, Path, Path, str, str, int],
) -> dict:
    row, models_dir, codetta_dir, resources, binary, model_name, codetta_jobs = args
    gid = row['genome_id']
    out = codetta_path_for(codetta_dir, gid)
    ran = False
    if not (out.exists() and out.stat().st_size > 0):
        fa = Path(row['fasta_path'])
        if not fa.exists():
            raise FileNotFoundError(f'{gid}: FASTA not found at {fa}')
        workdir = codetta_dir / 'work' / gid.replace('/', '_')
        log = out.with_suffix('.log')
        with open(log, 'w') as lf:
            p = subprocess.run(
                codetta_mod._argv(
                    '--resources', str(resources),
                    '--seed', str(codetta_mod.SEED),
                    '--jobs', str(codetta_jobs),
                    str(fa), str(out), str(workdir),
                ),
                stdout=lf, stderr=subprocess.STDOUT,
            )
        if p.returncode != 0:
            raise RuntimeError(f'Codetta failed on {gid} (exit {p.returncode}); see {log}')
        ran = True

    parsed = codetta_mod.parse(out)
    retrained_t11 = False
    if parsed['codetta_table'] == 11:
        t11_path = model_path_for(models_dir, gid, forced_t11=True)
        retrained_t11 = _run_startle_train(row, binary, model_name, t11_path, '11')

    return {
        'genome_id': gid,
        'codetta_table': parsed['codetta_table'],
        'tga': parsed['tga'],
        'tga_n_aligned': parsed['tga_n_aligned'],
        'tga_n_used': parsed['tga_n_used'],
        'other_reassigned': parsed['other_reassigned'],
        'ran': ran,
        'retrained_t11': retrained_t11,
    }


def _rank_key_for_dedup(row: dict, preferred_max_contigs: int = 200, preferred_max_contam: float = 2.0) -> tuple:
    src_rank = SOURCE_RANK.get(str(row.get('source') or ''), 4)
    n_ctgs = row.get('n_contigs')
    n_ctgs_i = int(n_ctgs) if n_ctgs is not None else 999999
    ctg_tier = 0 if n_ctgs_i <= preferred_max_contigs else 1
    comp = float(row.get('completeness') or 0.0)
    cont = float(row.get('contamination') or 0.0)
    contam_tier = 0 if cont < preferred_max_contam else 1
    qscore = comp - 5.0 * cont
    return (src_rank, ctg_tier, contam_tier, -qscore, n_ctgs_i, str(row.get('genome_id') or ''))


def load_codetta_verifications(codetta_dir: Path, genome_ids: list[str]) -> tuple[dict[str, dict], list[str]]:
    """Load Codetta assignments for `genome_ids` from `codetta_dir` (either
    per-genome `.codetta` inference files or `summary.tsv`). Returns
    `(results_by_id, missing_ids)`."""
    summary_path = codetta_dir / 'summary.tsv'
    from_summary: dict[str, dict] = {}
    if summary_path.exists():
        sdf = pl.read_csv(summary_path, separator='\t', infer_schema_length=20000, null_values=[''])
        for r in sdf.to_dicts():
            from_summary[str(r['genome_id'])] = r

    results: dict[str, dict] = {}
    missing: list[str] = []
    for gid in genome_ids:
        cpath = codetta_path_for(codetta_dir, gid)
        if cpath.exists() and cpath.stat().st_size > 0:
            results[gid] = codetta_mod.parse(cpath)
        elif gid in from_summary:
            results[gid] = from_summary[gid]
        else:
            missing.append(gid)
    return results, missing


def group_trained_models(
    rows: list[dict],
    models_dir: Path,
    codetta_dir: Path,
    min_tga_used: int = DEFAULT_MIN_TGA_USED,
    preferred_max_contigs: int = 200,
    allow_missing: bool = False,
    holdout_benchmark_families: bool = False,
) -> tuple[dict[str, list[tuple[str, int, Path, dict]]], dict[str, int]]:
    """Assign each trained model to `(b11, a11, t4, t25)`:

    - If `startle -g 11,4` fitted `table 11`: always routed to `b11`/`a11`.
    - If `startle -g 11,4` fitted `table 4`: requires Codetta verification in
      `codetta_dir`:
      * `codetta_table == 4` and `tga_n_used >= min_tga_used` -> `t4`
      * `codetta_table == 25` and `tga_n_used >= min_tga_used` -> `t25`
      * `codetta_table == 11` -> re-trained `.t11.model` in `b11`/`a11`
      * `codetta_table in (4, 25)` with `tga_n_used < min_tga_used` -> excluded
        (prevents weak contamination false positives)
      * `codetta_table is None` (exotic reassignment) -> excluded

    If `holdout_benchmark_families` is True, excludes all genomes whose GTDB
    family (stripped of `_[A-Z]+$` suffixes) is in `bank.BENCHMARK_FAMILIES`
    before grouping so held-out benchmark banks share trained models and
    Codetta verifications with the full bank without leakage.

    Table-11 models (`b11`/`a11`) are deduplicated to 1 best representative per
    `genus_clade_key`; verified `t4`/`t25` models stay at species resolution.
    """
    raw_t11: dict[tuple[str, str], list[tuple[str, int, Path, dict]]] = {}
    by_grp: dict[str, list[tuple[str, int, Path, dict]]] = {'b11': [], 'a11': [], 't4': [], 't25': []}
    stats = {
        'excluded_holdout': 0,
        'missing_models': 0,
        'excluded_startle_flags': 0,
        'startle_t11': 0,
        'startle_t4': 0,
        'codetta_confirmed_t4': 0,
        'codetta_confirmed_t25': 0,
        'codetta_reverted_t11': 0,
        'excluded_weak_codetta': 0,
        'excluded_other_code': 0,
        'missing_codetta': 0,
        'missing_retrained_t11': 0,
    }

    startle_t4_rows: list[tuple[dict, Path]] = []
    for row in rows:
        if holdout_benchmark_families and is_benchmark_family(row.get('family')):
            stats['excluded_holdout'] += 1
            continue
        gid = row['genome_id']
        mpath = model_path_for(models_dir, gid, forced_t11=False)
        if not mpath.exists():
            stats['missing_models'] += 1
            continue
        if read_model_flags(models_dir, gid, forced_t11=False) & REJECT_STARTLE_FLAGS:
            stats['excluded_startle_flags'] += 1
            continue
        tbl = read_model_table(mpath)
        if tbl == 11:
            stats['startle_t11'] += 1
            grp = 'a11' if row.get('domain') == 'Archaea' else 'b11'
            gkey = str(row.get('genus_clade_key') or row.get('genus') or row.get('family') or gid)
            raw_t11.setdefault((grp, gkey), []).append((gid, 11, mpath, row))
        else:
            stats['startle_t4'] += 1
            startle_t4_rows.append((row, mpath))

    if stats['missing_models'] and not allow_missing:
        raise ValueError(
            f"{stats['missing_models']} trained models missing from {models_dir} "
            "(run `bank_hpc train` first, or pass --allow-missing)"
        )

    cod_results, cod_missing = load_codetta_verifications(
        codetta_dir, [r['genome_id'] for r, _ in startle_t4_rows]
    )
    stats['missing_codetta'] = len(cod_missing)
    if cod_missing and not allow_missing:
        raise ValueError(
            f'{len(cod_missing)} startle-table-4 genomes lack required Codetta verification in '
            f'{codetta_dir} (e.g. {cod_missing[:5]}); run `bank_hpc codetta` first'
        )

    missing_t11_ids: list[str] = []
    for row, mpath in startle_t4_rows:
        gid = row['genome_id']
        cod = cod_results.get(gid)
        if cod is None:
            continue
        ctbl = cod.get('codetta_table')
        tga_n = int(cod.get('tga_n_used') or 0)
        if ctbl == 4:
            if tga_n >= min_tga_used:
                stats['codetta_confirmed_t4'] += 1
                by_grp['t4'].append((gid, 4, mpath, row))
            else:
                stats['excluded_weak_codetta'] += 1
        elif ctbl == 25:
            if tga_n >= min_tga_used:
                stats['codetta_confirmed_t25'] += 1
                by_grp['t25'].append((gid, 4, mpath, row))
            else:
                stats['excluded_weak_codetta'] += 1
        elif ctbl == 11:
            t11_path = model_path_for(models_dir, gid, forced_t11=True)
            if not t11_path.exists():
                missing_t11_ids.append(gid)
                stats['missing_retrained_t11'] += 1
                continue
            if read_model_flags(models_dir, gid, forced_t11=True) & REJECT_STARTLE_FLAGS:
                stats['excluded_startle_flags'] += 1
                continue
            stats['codetta_reverted_t11'] += 1
            grp = 'a11' if row.get('domain') == 'Archaea' else 'b11'
            gkey = str(row.get('genus_clade_key') or row.get('genus') or row.get('family') or gid)
            raw_t11.setdefault((grp, gkey), []).append((gid, 11, t11_path, row))
        else:
            stats['excluded_other_code'] += 1

    if missing_t11_ids and not allow_missing:
        raise ValueError(
            f'{len(missing_t11_ids)} Codetta-reverted table-11 genomes lack re-trained .t11.model '
            f'files in {models_dir} (e.g. {missing_t11_ids[:5]}); re-run `bank_hpc codetta`'
        )

    for (grp, _), cands in sorted(raw_t11.items()):
        best = min(cands, key=lambda e: _rank_key_for_dedup(e[3], preferred_max_contigs))
        by_grp[grp].append(best)
    for grp in by_grp:
        by_grp[grp].sort(key=lambda e: e[0])
    return by_grp, stats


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
    gdb_root: Path | None = None
    if a.globdb or a.globdb_dir:
        gdb_root = globdb.resolve_globdb_dir(a.globdb_dir)
        frames.append(globdb.load_metadata(gdb_root))
    if a.progenomes_meta:
        frames.append(_normalize_metadata(Path(a.progenomes_meta), 'progenomes4', a.progenomes_fasta_template))
    if a.spire_meta:
        frames.append(_normalize_metadata(Path(a.spire_meta), 'spire', a.spire_fasta_template))
    if not frames:
        raise SystemExit('error: specify --globdb / --globdb-dir, --spire-meta, or --progenomes-meta')

    selected = select_union_clades(
        frames,
        min_completeness=a.min_completeness,
        max_contamination=a.max_contamination,
        recoded_min_completeness=a.recoded_min_completeness,
        preferred_max_contigs=a.preferred_max_contigs,
        max_genera_per_family=a.max_genera_per_family,
        include_no_genus=not a.named_genera_only,
        holdout_benchmark_families=a.holdout_benchmark_families,
    )
    if gdb_root is not None:
        selected = attach_globdb_fasta_paths(selected, gdb_root)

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
    jobs = [(r, a.binary, a.model, models_dir) for r in rows]
    newly = 0
    with concurrent.futures.ProcessPoolExecutor(max_workers=a.workers) as ex:
        for _, _, did_train in ex.map(_train_manifest_one, jobs):
            newly += int(did_train)
    print(f'Shard {shard_idx}/{shard_total}: {len(rows):,} models ready '
          f'({newly:,} newly trained, {len(rows) - newly:,} cached) in {time.monotonic() - t0:.1f}s',
          flush=True)
    return 0


def cmd_codetta(a: argparse.Namespace) -> int:
    t0 = time.monotonic()
    df = pl.read_csv(a.manifest, separator='\t', infer_schema_length=20000, null_values=[''])
    models_dir = Path(a.models_dir)
    codetta_dir = Path(a.codetta_dir)
    codetta_dir.mkdir(parents=True, exist_ok=True)

    t4_rows: list[dict] = []
    missing_models = 0
    for row in df.to_dicts():
        gid = row['genome_id']
        mpath = model_path_for(models_dir, gid, forced_t11=False)
        if not mpath.exists():
            missing_models += 1
            continue
        if read_model_flags(models_dir, gid, forced_t11=False) & REJECT_STARTLE_FLAGS:
            continue
        if read_model_table(mpath) == 4:
            t4_rows.append(row)
    if missing_models and not a.allow_missing:
        raise SystemExit(f'error: {missing_models} trained models missing from {models_dir}')

    shard_idx, shard_total = parse_shard(a.shard)
    todo = shard_rows(t4_rows, shard_idx, shard_total)
    print(f'Found {len(t4_rows):,} startle-table-4 genomes (shard {shard_idx}/{shard_total}: {len(todo):,})',
          flush=True)

    resources = codetta_mod.ensure_resources(codetta_mod.version()) if todo else Path()
    jobs = [(r, models_dir, codetta_dir, resources, a.binary, a.model, a.codetta_jobs) for r in todo]
    results: list[dict] = []
    if jobs:
        with concurrent.futures.ProcessPoolExecutor(max_workers=a.workers) as ex:
            results = list(ex.map(_codetta_verify_one, jobs))

    ran_n = sum(r['ran'] for r in results)
    retrained_n = sum(r['retrained_t11'] for r in results)
    print(f'Shard {shard_idx}/{shard_total}: verified {len(results):,} genomes '
          f'({ran_n:,} newly run, {retrained_n:,} re-trained as t11) in {time.monotonic() - t0:.1f}s',
          flush=True)

    # Write combined summary.tsv whenever all startle-table-4 genomes have Codetta files.
    all_res, still_missing = load_codetta_verifications(codetta_dir, [r['genome_id'] for r in t4_rows])
    if not still_missing:
        summary_rows = [
            {
                'genome_id': gid,
                'codetta_table': all_res[gid].get('codetta_table'),
                'tga': all_res[gid].get('tga'),
                'tga_n_aligned': all_res[gid].get('tga_n_aligned'),
                'tga_n_used': all_res[gid].get('tga_n_used'),
                'other_reassigned': all_res[gid].get('other_reassigned'),
            }
            for gid in sorted(all_res)
        ]
        summary_df = pl.DataFrame(summary_rows) if summary_rows else pl.DataFrame(
            schema={'genome_id': pl.String, 'codetta_table': pl.Int64, 'tga': pl.String,
                    'tga_n_aligned': pl.Int64, 'tga_n_used': pl.Int64, 'other_reassigned': pl.String}
        )
        summary_path = codetta_dir / 'summary.tsv'
        summary_df.write_csv(summary_path, separator='\t')
        print(f'Wrote Codetta summary ({summary_df.height:,} genomes) to {summary_path}', flush=True)
    return 0


def cmd_cluster(a: argparse.Namespace) -> int:
    t0 = time.monotonic()
    df = pl.read_csv(a.manifest, separator='\t', infer_schema_length=20000, null_values=[''])
    models_dir = Path(a.models_dir)
    codetta_dir = Path(a.codetta_dir)
    dist_cache = Path(a.dist_cache) if a.dist_cache else None

    try:
        by_grp, stats = group_trained_models(
            df.to_dicts(),
            models_dir=models_dir,
            codetta_dir=codetta_dir,
            min_tga_used=a.min_tga_used,
            allow_missing=a.allow_missing,
            holdout_benchmark_families=a.holdout_benchmark_families,
        )
    except ValueError as err:
        raise SystemExit(f'error: {err}') from err

    print(
        f"Loaded models: b11={len(by_grp['b11']):,} a11={len(by_grp['a11']):,} "
        f"t4={len(by_grp['t4']):,} t25={len(by_grp['t25']):,} | "
        f"flagged_excl={stats['excluded_startle_flags']} | "
        f"startle_t4={stats['startle_t4']} -> codetta(t4={stats['codetta_confirmed_t4']}, "
        f"t25={stats['codetta_confirmed_t25']}, t11={stats['codetta_reverted_t11']}, "
        f"weak<{a.min_tga_used}={stats['excluded_weak_codetta']}, other={stats['excluded_other_code']})",
        flush=True,
    )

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
        f"union-bank weight={a.weighting} codetta_min_tga={a.min_tga_used} "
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
                                description='4-stage HPC model-bank builder for GlobDB r232 (or SPIRE/proGenomes).')
    sub = p.add_subparsers(dest='cmd', required=True)

    ps = sub.add_parser('select', help='Select deduplicated HQ clade representatives from metadata')
    ps.add_argument('--globdb', action='store_true',
                    help='use GlobDB r232 ($GLOBDB_DIR or external/collections/globdb_r232)')
    ps.add_argument('--globdb-dir', help='explicit path to a GlobDB r232 directory (escape hatch for local mirrors)')
    ps.add_argument('--spire-meta', help='path to spire_v1_genome_metadata.tsv.gz')
    ps.add_argument('--spire-fasta-template', help='Python format template, e.g. /data/spire/{genome_id}.fa.gz')
    ps.add_argument('--progenomes-meta', help='path to proGenomes4 metadata TSV(.gz)')
    ps.add_argument('--progenomes-fasta-template', help='Python format template, e.g. /data/pg4/{genome_id}.fna.gz')
    ps.add_argument('--min-completeness', type=float, default=90.0)
    ps.add_argument('--max-contamination', type=float, default=5.0)
    ps.add_argument('--recoded-min-completeness', type=float, default=85.0)
    ps.add_argument('--preferred-max-contigs', type=int, default=200)
    ps.add_argument('--max-genera-per-family', type=int, default=0,
                    help='optional cap on Bacterial table-11 genera per GTDB family (0 = uncapped)')
    ps.add_argument('--named-genera-only', action='store_true', help='drop genomes with genus == null')
    ps.add_argument('--holdout-benchmark-families', action='store_true',
                    help='strictly exclude the 22 benchmark GTDB families (for evaluation banks)')
    ps.add_argument('--out', required=True, help='output manifest TSV')
    ps.set_defaults(func=cmd_select)

    pt = sub.add_parser('train', help='Train startle -g 11,4 .model files for a selected manifest')
    pt.add_argument('--manifest', required=True, help='manifest TSV from `select`')
    pt.add_argument('--models-dir', required=True, help='directory for trained .model files')
    pt.add_argument('--shard', help='optional 0-indexed shard I/N for SLURM array jobs')
    pt.add_argument('--workers', type=int, default=8)
    pt.add_argument('--model', default='coding-start-context-mix-length-beta-seed-overlap-gen-stopfree')
    pt.add_argument('--binary', default=str(paths.STARTLE_BIN))
    pt.set_defaults(func=cmd_train)

    pv = sub.add_parser('codetta', help='Run required Codetta verification on all startle-detected table-4 genomes')
    pv.add_argument('--manifest', required=True, help='manifest TSV from `select`')
    pv.add_argument('--models-dir', required=True, help='directory of trained .model files from `train`')
    pv.add_argument('--codetta-dir', required=True, help='directory for Codetta inference files and summary.tsv')
    pv.add_argument('--shard', help='optional 0-indexed shard I/N for SLURM array jobs')
    pv.add_argument('--workers', type=int, default=4, help='genomes verified concurrently')
    pv.add_argument('--codetta-jobs', type=int, default=2, help='hmmscan batches per genome')
    pv.add_argument('--allow-missing', action='store_true')
    pv.add_argument('--model', default='coding-start-context-mix-length-beta-seed-overlap-gen-stopfree')
    pv.add_argument('--binary', default=str(paths.STARTLE_BIN))
    pv.set_defaults(func=cmd_codetta)

    pc = sub.add_parser('cluster', help='Cluster trained models (with required Codetta verification) into a bank')
    pc.add_argument('--manifest', required=True, help='manifest TSV from `select`')
    pc.add_argument('--models-dir', required=True, help='directory of trained .model files')
    pc.add_argument('--codetta-dir', required=True, help='required directory of Codetta outputs from `codetta`')
    pc.add_argument('--min-tga-used', type=int, default=DEFAULT_MIN_TGA_USED,
                    help='minimum Codetta aligned TGA columns required to accept a table 4 or 25 call (default 100)')
    pc.add_argument('--dist-cache', help='optional directory to cache pairwise distance matrices (.npz)')
    pc.add_argument('--k-bact', type=int, default=68)
    pc.add_argument('--k-arch', type=int, default=20)
    pc.add_argument('--k4', type=int, default=6)
    pc.add_argument('--k25', type=int, default=6)
    pc.add_argument('--weighting', choices=('none', 'inv_sqrt_family', 'inv_family'), default='inv_sqrt_family')
    pc.add_argument('--workers', type=int, default=8)
    pc.add_argument('--allow-missing', action='store_true')
    pc.add_argument('--holdout-benchmark-families', action='store_true',
                    help='strictly exclude the 22 benchmark GTDB families before clustering')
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
