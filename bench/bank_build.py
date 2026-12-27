"""GlobDB r232 metagenomic model-bank builder (local or cluster via Jug).

Four reproducible, resumable stages (sharing clustering primitives with `bench.bank`):

1. ``select``:
   Reads GlobDB r232 metadata (downloaded from public globdb.org via
   `pixi run globdb-fetch`, or an existing mirror via `--globdb-dir` /
   `$GLOBDB_DIR`), filters to high-quality Bacterial/Archaeal species
   representatives (`completeness >= 90`, `contamination < 5`; `>= 85` for
   candidate recoded lineages), and selects one representative per GTDB genus
   (keeping species-level resolution for candidate recoded lineages until
   sequence evidence decides). Within each clade, prefers RefSeq (`GCF_`) >
   GenBank (`GCA_`) > MAGs, then `n_contigs <= 200`, then `contamination < 2%`,
   then highest `completeness - 5 * contamination`, then fewest contigs. Writes
   a portable manifest TSV with `fasta_rel` paths relative to the GlobDB root.

2. ``train``:
   Trains one `startle` `.model` file per manifest genome into `--models-dir`
   using `startle predict -g 11,4` (default full model). Records each genome's
   metadata and decompressed FASTA SHA-256 (`fasta_sha256=<hex>`) in the
   model's `comment` line, and captures `startle` quality warning flags
   (`not_one_genome`, `mixed_code`, `weak_coding_model`, `no_genes`) in
   `<id>.flags` so chimeric or degenerate assemblies are excluded before
   Codetta and clustering.

3. ``codetta`` *(required)*:
   Runs pinned Codetta (`bench.codetta`, `seed=0`) on every unflagged manifest
   genome where `startle -g 11,4` fitted `table 4`. If Codetta calls `table 11`,
   re-trains that genome with `-g 11` into `<models-dir>/<id>.t11.model`.
   Table 4 (`TGA=W`) and Table 25 (`TGA=G`) calls require at least
   `--min-tga-used` (default `100`) aligned TGA columns.

4. ``cluster``:
   Uses `table 11` whenever `startle -g 11,4` chose `table 11`, and requires a
   Codetta verification result for every `startle`-table-4 genome:
   - Codetta `4` with `tga_n_used >= 100`  -> `t4` (species resolution)
   - Codetta `25` with `tga_n_used >= 100` -> `t25` (species resolution)
   - Codetta `11`                          -> re-trained `.t11.model` in `b11`/`a11`
   - Codetta weak (`< 100`) or other code  -> excluded
   Deduplicates `b11`/`a11` to 1 rep per `genus_clade_key`, computes/caches
   pairwise distance matrices, runs deterministic weighted PAM (`k_medoids`),
   writes a portable `.spec.tsv` (relative `model_path`, GlobDB `genome_id`,
   and `fasta_sha256`), and pools clusters via `startle bank build`.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import gzip
import hashlib
import os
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

# `startle` stderr warning flags indicating chimeric, mixed-code, or degenerate
# assemblies unfit for pooling into a reference model bank.
# (`heterogeneous_contigs` is a `note:`, not a warning, and is retained.)
REJECT_STARTLE_FLAGS = frozenset({'not_one_genome', 'mixed_code', 'weak_coding_model', 'no_genes'})
STARTLE_FLAG_RE = re.compile(r'^startle: warning: flag (\w+):', re.M)
FASTA_SHA_RE = re.compile(r'\bfasta_sha256=([0-9a-f]{64})\b')

DEFAULT_MIN_TGA_USED = 100

# Source ranking within a clade (lower = preferred): isolates before MAGs.
SOURCE_RANK: dict[str, int] = {
    'refseq': 0,
    'genbank': 1,
    'mag': 2,
}

GTDB_SUFFIX_RE = re.compile(r'_[A-Z]+$')

MANIFEST_COLUMNS = [
    'genome_id', 'source', 'fasta_rel', 'species_cluster',
    'domain', 'phylum', 'class', 'order', 'family', 'genus', 'species',
    'completeness', 'contamination', 'n_contigs',
    'table_hint', 'clade_key', 'genus_clade_key', 'stratum_hint',
]


def is_benchmark_family(family: str | None) -> bool:
    """True if `family` (ignoring GTDB polyphyletic `_A`/`_B` suffixes) belongs
    to the 22 held-out benchmark families in `bank.BENCHMARK_FAMILIES`."""
    if not family:
        return False
    return GTDB_SUFFIX_RE.sub('', str(family)) in bank.BENCHMARK_FAMILIES


def fasta_sha256(path: Path) -> str:
    """SHA-256 hex digest of the decompressed FASTA bytes (independent of gzip
    compression level or whether the mirror stores `.fa.gz` or `.fa`)."""
    opener = gzip.open if path.name.endswith('.gz') else open
    with opener(path, 'rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def resolve_row_fasta(row: dict, globdb_dir: Path | None = None) -> Path:
    """Resolve the FASTA path for a manifest row against `globdb_dir` (or
    `globdb.resolve_globdb_dir()`)."""
    rel = row['fasta_rel']
    p = Path(rel)
    if p.is_absolute():
        return p
    root = globdb_dir if globdb_dir is not None else globdb.resolve_globdb_dir()
    return root / p


def select_clades(
    df: pl.DataFrame,
    min_completeness: float = 90.0,
    max_contamination: float = 5.0,
    preferred_max_contamination: float = 2.0,
    recoded_min_completeness: float = 85.0,
    preferred_max_contigs: int = 200,
    holdout_benchmark_families: bool = False,
) -> pl.DataFrame:
    """Select 1 representative per GTDB genus (species cluster for candidate
    recoded lineages, later verified by `startle -g 11,4` + Codetta)."""
    if holdout_benchmark_families:
        base_fam = pl.col('family').str.replace(r'_[A-Z]+$', '')
        df = df.filter(pl.col('family').is_null() | ~base_fam.is_in(bank.BENCHMARK_FAMILIES))

    is_recoded = (
        pl.col('table_hint').is_in([4, 25]).fill_null(False)
        | pl.col('order').is_in(RECODED_HINT_ORDERS).fill_null(False)
    ).fill_null(False)
    source_rank_expr = pl.col('source').replace_strict(SOURCE_RANK, default=3, return_dtype=pl.Int64)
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
        & pl.col('domain').is_in(['Bacteria', 'Archaea'])
    )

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

    selected = (
        df.sort(
            ['_source_rank', '_contig_tier', '_contam_tier', '_qscore', 'n_contigs', 'genome_id'],
            descending=[False, False, False, True, False, False],
        )
        .unique(subset=['stratum_hint', 'clade_key'], keep='first', maintain_order=True)
    )
    return selected.sort(['stratum_hint', 'genome_id']).select(MANIFEST_COLUMNS)


def attach_globdb_fasta_relpaths(selected: pl.DataFrame, globdb_dir: Path) -> pl.DataFrame:
    """Resolve `fasta_rel` (relative to `globdb_dir`) for selected genomes."""
    need_ids = set(selected.filter(pl.col('fasta_rel') == '')['genome_id'].to_list())
    if not need_ids:
        return selected
    rel_map = globdb.resolve_fasta_relpaths(globdb_dir, need_ids)
    missing = sorted(need_ids - set(rel_map))
    if missing:
        raise FileNotFoundError(
            f'{len(missing)} selected GlobDB genomes missing FASTA files under {globdb_dir / globdb.FASTA_SUBDIR} '
            f'(e.g. {missing[:5]})'
        )
    filled = [
        rel_map[gid] if (fp == '' or fp is None) else fp
        for gid, fp in zip(selected['genome_id'].to_list(), selected['fasta_rel'].to_list())
    ]
    return selected.with_columns(pl.Series('fasta_rel', filled, dtype=pl.String))


def model_path_for(models_dir: Path, genome_id: str, forced_t11: bool = False) -> Path:
    safe_id = genome_id.replace('/', '_')
    suffix = '.t11.model' if forced_t11 else '.model'
    return models_dir / f'{safe_id}{suffix}'


def codetta_path_for(codetta_dir: Path, genome_id: str) -> Path:
    safe_id = genome_id.replace('/', '_')
    return codetta_dir / f'{safe_id}.codetta'


def flags_path_for(models_dir: Path, genome_id: str, forced_t11: bool = False) -> Path:
    safe_id = genome_id.replace('/', '_')
    suffix = '.t11.flags' if forced_t11 else '.flags'
    return models_dir / f'{safe_id}{suffix}'


def read_model_table(model_path: Path) -> int:
    """Read the fitted `table <N>` line from a `startle-model v1` file."""
    with open(model_path) as f:
        for line in f:
            s = line.strip()
            if s.startswith('table '):
                return int(s.split()[1])
    raise ValueError(f'{model_path}: missing table header')


def read_model_fasta_sha256(model_path: Path) -> str:
    """Extract `fasta_sha256=<hex>` from a `startle-model v1` comment header
    (empty string if absent)."""
    with open(model_path) as f:
        for line in f:
            s = line.strip()
            if s.startswith('comment '):
                m = FASTA_SHA_RE.search(s)
                if m:
                    return m.group(1)
            elif s.startswith('table '):
                break
    return ''


def read_model_flags(models_dir: Path, genome_id: str, forced_t11: bool = False) -> set[str]:
    fpath = flags_path_for(models_dir, genome_id, forced_t11=forced_t11)
    if not fpath.exists():
        return set()
    return {line.strip() for line in fpath.read_text().splitlines() if line.strip()}


def _model_comment(row: dict, sha256_hex: str) -> str:
    return (
        f"genome={row['genome_id']} source={row.get('source') or 'unk'} "
        f"domain={row.get('domain') or 'unk'} phylum={row.get('phylum') or 'unk'} "
        f"family={row.get('family') or 'unk'} genus={row.get('genus') or 'unk'} "
        f"fasta_sha256={sha256_hex}"
    )


def run_startle_train(
    row: dict,
    binary: str | Path,
    mpath: Path,
    table_arg: str,
    globdb_dir: Path | None = None,
    model_name: str | None = None,
) -> bool:
    if mpath.exists() and mpath.stat().st_size > 0:
        return False
    fa = resolve_row_fasta(row, globdb_dir)
    if not fa.exists():
        raise FileNotFoundError(f"{row['genome_id']}: FASTA not found at {fa}")
    sha = fasta_sha256(fa)
    tmp = mpath.with_suffix('.model.tmp')
    cmd = [
        str(binary), 'predict', '-i', str(fa), '-g', table_arg,
        '--save-model', str(tmp),
        '--model-comment', _model_comment(row, sha),
    ]
    if model_name:
        cmd += ['--model', model_name]
    res = subprocess.run(cmd, check=True, capture_output=True, text=True)
    flags = sorted(set(STARTLE_FLAG_RE.findall(res.stderr or '')))
    fpath = mpath.with_suffix('.flags')
    if flags:
        fpath.write_text('\n'.join(flags) + '\n')
    elif fpath.exists():
        fpath.unlink()
    tmp.replace(mpath)
    return True


def _train_manifest_one(args: tuple[dict, str, str | None, Path, Path | None]) -> tuple[str, Path, bool]:
    row, binary, model_name, models_dir, globdb_dir = args
    gid = row['genome_id']
    mpath = model_path_for(models_dir, gid, forced_t11=False)
    did = run_startle_train(row, binary, mpath, '11,4', globdb_dir=globdb_dir, model_name=model_name)
    return gid, mpath, did


def codetta_verify_one(
    args: tuple[dict, Path, Path, Path, str, str | None, int, Path | None],
) -> dict:
    row, models_dir, codetta_dir, resources, binary, model_name, codetta_jobs, globdb_dir = args
    gid = row['genome_id']
    out = codetta_path_for(codetta_dir, gid)
    ran = False
    if not (out.exists() and out.stat().st_size > 0):
        fa = resolve_row_fasta(row, globdb_dir)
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
        retrained_t11 = run_startle_train(
            row, binary, t11_path, '11', globdb_dir=globdb_dir, model_name=model_name
        )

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
    src_rank = SOURCE_RANK.get(str(row.get('source') or ''), 3)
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
    per-genome `.codetta` files or `summary.tsv`)."""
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
    """Assign each trained model to `(b11, a11, t4, t25)` enforcing `startle`
    warning-flag filtering and required Codetta verification (`>= min_tga_used`
    aligned TGA columns) for every `startle`-table-4 genome."""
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
            "(run `bank_build train` first, or pass --allow-missing)"
        )

    cod_results, cod_missing = load_codetta_verifications(
        codetta_dir, [r['genome_id'] for r, _ in startle_t4_rows]
    )
    stats['missing_codetta'] = len(cod_missing)
    if cod_missing and not allow_missing:
        raise ValueError(
            f'{len(cod_missing)} startle-table-4 genomes lack required Codetta verification in '
            f'{codetta_dir} (e.g. {cod_missing[:5]}); run `bank_build codetta` first'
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
            f'files in {models_dir} (e.g. {missing_t11_ids[:5]}); re-run `bank_build codetta`'
        )

    for (grp, _), cands in sorted(raw_t11.items()):
        best = min(cands, key=lambda e: _rank_key_for_dedup(e[3], preferred_max_contigs))
        by_grp[grp].append(best)
    for grp in by_grp:
        by_grp[grp].sort(key=lambda e: e[0])
    return by_grp, stats


def _dist_cache_key(genome_ids: list[str]) -> str:
    return hashlib.sha256('\n'.join(genome_ids).encode()).hexdigest()[:16]


def load_or_compute_dist(
    grp: str,
    entries: list[tuple[str, int, Path, dict]],
    workers: int,
    dist_cache: Path | None,
) -> tuple[np.ndarray, list[float]]:
    if not entries:
        return np.zeros((0, 0), dtype=np.float32), []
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


def write_portable_spec(
    spec_path: Path,
    clusters: list[tuple[str, list[Path]]],
    base_dir: Path,
    genome_by_model: dict[Path, str],
    header_comment: str = '',
) -> None:
    """Write a git-trackable bank spec TSV with relative `model_path` (under
    `base_dir`), GlobDB `genome_id`, and decompressed `fasta_sha256`."""
    spec_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = spec_path.with_suffix('.tsv.tmp')
    base_abs = base_dir.resolve()
    with open(tmp, 'w') as f:
        f.write('# startle-bank-spec v1\n')
        if header_comment:
            f.write(f'# {header_comment}\n')
        f.write('# cluster\tmodel_path\tgenome_id\tfasta_sha256\n')
        for cname, mpaths in clusters:
            for mp in mpaths:
                rel = Path(os.path.relpath(mp.resolve(), base_abs)).as_posix()
                gid = genome_by_model.get(mp, mp.stem.removesuffix('.t11'))
                sha = read_model_fasta_sha256(mp)
                f.write(f'{cname}\t{rel}\t{gid}\t{sha}\n')
    os.replace(tmp, spec_path)


def cmd_select(a: argparse.Namespace) -> int:
    gdb_root = globdb.resolve_globdb_dir(a.globdb_dir)
    df = globdb.load_metadata(gdb_root)
    selected = select_clades(
        df,
        min_completeness=a.min_completeness,
        max_contamination=a.max_contamination,
        recoded_min_completeness=a.recoded_min_completeness,
        preferred_max_contigs=a.preferred_max_contigs,
        holdout_benchmark_families=a.holdout_benchmark_families,
    )
    selected = attach_globdb_fasta_relpaths(selected, gdb_root)

    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    selected.write_csv(out, separator='\t')

    print(f'Wrote {selected.height:,} selected clades to {out}')
    print('By source:', selected.group_by('source').len().sort('source').to_dicts())
    print('By stratum_hint:', selected.group_by('stratum_hint').len().sort('stratum_hint').to_dicts())
    print('Phyla:', selected['phylum'].drop_nulls().n_unique(),
          '| Families:', selected['family'].drop_nulls().n_unique(),
          '| Named genera:', selected['genus'].drop_nulls().n_unique())
    return 0


def cmd_train(a: argparse.Namespace) -> int:
    t0 = time.monotonic()
    df = pl.read_csv(a.manifest, separator='\t', infer_schema_length=20000, null_values=[''])
    rows = df.to_dicts()
    models_dir = Path(a.models_dir)
    models_dir.mkdir(parents=True, exist_ok=True)
    gdb_root = globdb.resolve_globdb_dir(a.globdb_dir)
    jobs = [(r, a.binary, a.model, models_dir, gdb_root) for r in rows]
    newly = 0
    with concurrent.futures.ProcessPoolExecutor(max_workers=a.workers) as ex:
        for _, _, did_train in ex.map(_train_manifest_one, jobs):
            newly += int(did_train)
    print(f'{len(rows):,} models ready ({newly:,} newly trained, {len(rows) - newly:,} cached) '
          f'in {time.monotonic() - t0:.1f}s', flush=True)
    return 0


def cmd_codetta(a: argparse.Namespace) -> int:
    t0 = time.monotonic()
    df = pl.read_csv(a.manifest, separator='\t', infer_schema_length=20000, null_values=[''])
    models_dir = Path(a.models_dir)
    codetta_dir = Path(a.codetta_dir)
    codetta_dir.mkdir(parents=True, exist_ok=True)
    gdb_root = globdb.resolve_globdb_dir(a.globdb_dir)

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

    print(f'Found {len(t4_rows):,} unflagged startle-table-4 genomes', flush=True)
    resources = codetta_mod.ensure_resources(codetta_mod.version()) if t4_rows else Path()
    jobs = [(r, models_dir, codetta_dir, resources, a.binary, a.model, a.codetta_jobs, gdb_root) for r in t4_rows]
    results: list[dict] = []
    if jobs:
        with concurrent.futures.ProcessPoolExecutor(max_workers=a.workers) as ex:
            results = list(ex.map(codetta_verify_one, jobs))

    ran_n = sum(r['ran'] for r in results)
    retrained_n = sum(r['retrained_t11'] for r in results)
    print(f'Verified {len(results):,} genomes ({ran_n:,} newly run, {retrained_n:,} re-trained as t11) '
          f'in {time.monotonic() - t0:.1f}s', flush=True)

    summary_rows = [
        {
            'genome_id': r['genome_id'],
            'codetta_table': r.get('codetta_table'),
            'tga': r.get('tga'),
            'tga_n_aligned': r.get('tga_n_aligned'),
            'tga_n_used': r.get('tga_n_used'),
            'other_reassigned': r.get('other_reassigned'),
        }
        for r in sorted(results, key=lambda x: x['genome_id'])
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

    genome_by_model: dict[Path, str] = {}
    clusters: list[tuple[str, list[Path]]] = []
    for grp, k, wt in (
        ('b11', a.k_bact, a.weighting),
        ('a11', a.k_arch, a.weighting),
        ('t4', a.k4, 'none'),
        ('t25', a.k25, 'none'),
    ):
        ge = by_grp[grp]
        for gid, _, mp, _ in ge:
            genome_by_model[mp] = gid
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
    split_tag = 'holdout' if a.holdout_benchmark_families else 'full'
    comment = (
        f"globdb-r232 split={split_tag} weight={a.weighting} codetta_min_tga={a.min_tga_used} "
        f"b11={len(by_grp['b11'])}->{a.k_bact} a11={len(by_grp['a11'])}->{a.k_arch} "
        f"t4={len(by_grp['t4'])}->{a.k4} t25={len(by_grp['t25'])}->{a.k25}"
    )
    if a.comment:
        comment = f'{a.comment} {comment}'

    base_dir = models_dir.parent
    write_portable_spec(spec_path, clusters, base_dir=base_dir, genome_by_model=genome_by_model, header_comment=comment)
    subprocess.run([a.binary, 'bank', 'build', '-o', str(out_path),
                    '--spec', str(spec_path), '--base-dir', str(base_dir), '--comment', comment], check=True)
    print(f'Built {out_path} ({len(clusters)} models, {out_path.stat().st_size / 1e6:.2f} MB) '
          f'in {time.monotonic() - t0:.1f}s', flush=True)
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog='python -m bench.bank_build',
                                description='4-stage GlobDB r232 metagenomic model-bank builder.')
    sub = p.add_subparsers(dest='cmd', required=True)

    ps = sub.add_parser('select', help='Select deduplicated HQ GlobDB r232 clade representatives')
    ps.add_argument('--globdb-dir', help='GlobDB r232 directory (default: $GLOBDB_DIR or external/collections/globdb_r232)')
    ps.add_argument('--min-completeness', type=float, default=90.0)
    ps.add_argument('--max-contamination', type=float, default=5.0)
    ps.add_argument('--recoded-min-completeness', type=float, default=85.0)
    ps.add_argument('--preferred-max-contigs', type=int, default=200)
    ps.add_argument('--holdout-benchmark-families', action='store_true',
                    help='strictly exclude the 22 benchmark GTDB families')
    ps.add_argument('--out', required=True, help='output manifest TSV')
    ps.set_defaults(func=cmd_select)

    pt = sub.add_parser('train', help='Train startle -g 11,4 .model files for a selected manifest')
    pt.add_argument('--manifest', required=True, help='manifest TSV from `select`')
    pt.add_argument('--models-dir', required=True, help='directory for trained .model files')
    pt.add_argument('--globdb-dir', help='GlobDB r232 directory (default: $GLOBDB_DIR or external/collections/globdb_r232)')
    pt.add_argument('--workers', type=int, default=8)
    pt.add_argument('--model', default=None, help='optional startle --model override (default: startle default)')
    pt.add_argument('--binary', default=str(paths.STARTLE_BIN))
    pt.set_defaults(func=cmd_train)

    pv = sub.add_parser('codetta', help='Run required Codetta verification on all unflagged startle-table-4 genomes')
    pv.add_argument('--manifest', required=True, help='manifest TSV from `select`')
    pv.add_argument('--models-dir', required=True, help='directory of trained .model files from `train`')
    pv.add_argument('--codetta-dir', required=True, help='directory for Codetta inference files and summary.tsv')
    pv.add_argument('--globdb-dir', help='GlobDB r232 directory (default: $GLOBDB_DIR or external/collections/globdb_r232)')
    pv.add_argument('--workers', type=int, default=4, help='genomes verified concurrently')
    pv.add_argument('--codetta-jobs', type=int, default=2, help='hmmscan batches per genome')
    pv.add_argument('--allow-missing', action='store_true')
    pv.add_argument('--model', default=None, help='optional startle --model override (default: startle default)')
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
