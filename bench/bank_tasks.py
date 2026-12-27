"""Jug `@TaskGenerator` tasks for the GlobDB r232 metagenomic model-bank pipeline.

Used by `bench/bank_graph.py` / `bench/jug_bank.py`, wrapping the core logic in
`bench/bank_build.py`, `bench/bank.py`, and `bench/fragments.py`.

All path arguments are repo-relative (resolved via `paths.resolve` at runtime)
and the GlobDB root (`$GLOBDB_DIR` or `external/collections/globdb_r232`) is
resolved at runtime rather than hashed into task arguments, so the Jug store is
portable across machines and mirrors.

Resource profiles (selectable with `jug execute --name ...`):
- `bench.bank_tasks.select_clades`        1 thread, ~2 min, ~2 GB RAM
- `bench.bank_tasks.train_batch`          1 thread, ~30-60 s per 50 genomes
- `bench.bank_tasks.verify_codetta`       $CODETTA_JOBS (default 2) threads, ~5-15 min/genome
- `bench.bank_tasks.compute_stratum_dist` $CLUSTER_THREADS (default 8) threads, ~16 GB RAM for b11
- `bench.bank_tasks.build_bank`           1 thread, ~1-2 min, ~16 GB RAM per bank
- `bench.bank_tasks.eval_holdout_bank`    1 thread, ~1-2 min per eval
"""

from __future__ import annotations

import hashlib
import os
import subprocess
from pathlib import Path

import numpy as np
import polars as pl
from jug import TaskGenerator

from . import bank, bank_build, codetta as codetta_mod, fragments, globdb, paths


def file_sha256(path: str | Path) -> str:
    with open(path, 'rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def cluster_threads() -> int:
    """Thread count for parallel JSD distance matrix computation:
    `$CLUSTER_THREADS` (default 8). Read at runtime so changing workers does not
    invalidate Jug task hashes (output is bit-for-bit identical)."""
    return max(1, int(os.environ.get('CLUSTER_THREADS', '8')))


def _resolve_binary(binary_rel: str | None) -> Path:
    return paths.STARTLE_BIN if binary_rel is None else paths.resolve(binary_rel)


@TaskGenerator
def select_clades(
    globdb_meta_hash: str,
    min_completeness: float,
    max_contamination: float,
    recoded_min_completeness: float,
    preferred_max_contigs: int,
    holdout_benchmark_families: bool,
    out_manifest: str,
) -> dict:
    """Stage 1: deduplicate GlobDB r232 HQ metadata and write portable manifest TSV."""
    _ = globdb_meta_hash
    gdb_root = globdb.resolve_globdb_dir()
    df = globdb.load_metadata(gdb_root)
    selected = bank_build.select_clades(
        df,
        min_completeness=min_completeness,
        max_contamination=max_contamination,
        recoded_min_completeness=recoded_min_completeness,
        preferred_max_contigs=preferred_max_contigs,
        holdout_benchmark_families=holdout_benchmark_families,
    )
    selected = bank_build.attach_globdb_fasta_relpaths(selected, gdb_root)
    out = paths.resolve(out_manifest)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix('.tsv.tmp')
    selected.write_csv(tmp, separator='\t')
    os.replace(tmp, out)
    return {
        'manifest': out_manifest,
        'n_selected': selected.height,
        'by_source': selected.group_by('source').len().sort('source').to_dicts(),
        'by_stratum_hint': selected.group_by('stratum_hint').len().sort('stratum_hint').to_dicts(),
    }


@TaskGenerator
def train_batch(
    startle_hash: str,
    binary_rel: str | None,
    model_name: str | None,
    models_dir: str,
    batch_rows: list[dict],
) -> list[tuple[str, int, bool]]:
    """Stage 2: train a batch of genomes with `startle predict -g 11,4`,
    returning `[(genome_id, fitted_table, rejected_by_flag), ...]`."""
    _ = startle_hash
    binary = _resolve_binary(binary_rel)
    mdir = paths.resolve(models_dir)
    mdir.mkdir(parents=True, exist_ok=True)
    gdb_root = globdb.resolve_globdb_dir()
    out: list[tuple[str, int, bool]] = []
    for row in batch_rows:
        gid = row['genome_id']
        mpath = bank_build.model_path_for(mdir, gid, forced_t11=False)
        bank_build.run_startle_train(row, binary, mpath, '11,4', globdb_dir=gdb_root, model_name=model_name)
        tbl = bank_build.read_model_table(mpath)
        rejected = bool(bank_build.read_model_flags(mdir, gid, forced_t11=False) & bank_build.REJECT_STARTLE_FLAGS)
        out.append((gid, tbl, rejected))
    return out


@TaskGenerator
def prepare_codetta(codetta_ver: str) -> str:
    """Prepare Codetta's pressed Pfam resources and emissions cache once."""
    return paths.relative(codetta_mod.ensure_resources(codetta_ver))


@TaskGenerator
def verify_codetta(
    codetta_ver: str,
    resources_rel: str,
    startle_hash: str,
    binary_rel: str | None,
    model_name: str | None,
    models_dir: str,
    codetta_dir: str,
    row: dict,
) -> dict:
    """Stage 3 (required): run pinned Codetta on one unflagged `startle`-table-4
    genome, and re-train `.t11.model` with `-g 11` if Codetta calls table 11."""
    _ = (codetta_ver, startle_hash)
    binary = _resolve_binary(binary_rel)
    cdir = paths.resolve(codetta_dir)
    cdir.mkdir(parents=True, exist_ok=True)
    res = paths.resolve(resources_rel) if resources_rel else codetta_mod.ensure_resources(codetta_ver)
    return bank_build.codetta_verify_one((
        row,
        paths.resolve(models_dir),
        cdir,
        res,
        str(binary),
        model_name,
        codetta_mod.jobs(),
        globdb.resolve_globdb_dir(),
    ))


@TaskGenerator
def write_codetta_summary(codetta_dir: str, codetta_results: list[dict]) -> str:
    """Write combined `summary.tsv` for all verified `startle`-table-4 genomes."""
    cdir = paths.resolve(codetta_dir)
    cdir.mkdir(parents=True, exist_ok=True)
    rows = [
        {
            'genome_id': r['genome_id'],
            'codetta_table': r.get('codetta_table'),
            'tga': r.get('tga'),
            'tga_n_aligned': r.get('tga_n_aligned'),
            'tga_n_used': r.get('tga_n_used'),
            'other_reassigned': r.get('other_reassigned'),
        }
        for r in sorted(codetta_results, key=lambda x: x['genome_id'])
    ]
    df = pl.DataFrame(rows) if rows else pl.DataFrame(
        schema={'genome_id': pl.String, 'codetta_table': pl.Int64, 'tga': pl.String,
                'tga_n_aligned': pl.Int64, 'tga_n_used': pl.Int64, 'other_reassigned': pl.String}
    )
    out = cdir / 'summary.tsv'
    tmp = out.with_suffix('.tsv.tmp')
    df.write_csv(tmp, separator='\t')
    os.replace(tmp, out)
    return f'{codetta_dir}/summary.tsv'


@TaskGenerator
def compute_stratum_dist(
    grp: str,
    manifest_info: dict,
    codetta_summary: str,
    models_dir: str,
    codetta_dir: str,
    dist_cache: str,
    min_tga_used: int,
    preferred_max_contigs: int,
    startle_hash: str,
) -> dict:
    """Stage 4a: group models (enforcing Codetta >= min_tga_used) and compute
    & cache the pairwise distance matrix `.npz` for one stratum (`b11`, `a11`,
    `t4`, `t25`)."""
    _ = (codetta_summary, startle_hash)
    df = pl.read_csv(paths.resolve(manifest_info['manifest']), separator='\t', infer_schema_length=20000, null_values=[''])
    by_grp, stats = bank_build.group_trained_models(
        df.to_dicts(),
        models_dir=paths.resolve(models_dir),
        codetta_dir=paths.resolve(codetta_dir),
        min_tga_used=min_tga_used,
        preferred_max_contigs=preferred_max_contigs,
        allow_missing=False,
    )
    ge = by_grp[grp]
    dcache = paths.resolve(dist_cache)
    dist, _ = bank_build.load_or_compute_dist(grp, ge, workers=cluster_threads(), dist_cache=dcache)
    return {
        'grp': grp,
        'n': len(ge),
        'shape': list(dist.shape),
        'stats': stats,
    }


@TaskGenerator
def build_bank(
    bank_spec: dict,
    manifest_info: dict,
    codetta_summary: str,
    dist_infos: list[dict],
    models_dir: str,
    codetta_dir: str,
    dist_cache: str,
    out_dir: str,
    min_tga_used: int,
    preferred_max_contigs: int,
    binary_rel: str | None,
    startle_hash: str,
) -> dict:
    """Stage 4b: cluster all four strata from cached distance matrices, write a
    portable `.spec.tsv` (relative paths + GlobDB ID + FASTA SHA-256), and build
    a single `.bank.gz` file via `startle bank build`.

    When `bank_spec['holdout']` is True, slices the cached full-stratum
    distance matrix down to the non-benchmark-family models (bit-for-bit
    identical to recomputing JSD on the held-out subset)."""
    _ = (codetta_summary, dist_infos, startle_hash)
    binary = _resolve_binary(binary_rel)
    mdir = paths.resolve(models_dir)
    cdir = paths.resolve(codetta_dir)
    dcache = paths.resolve(dist_cache)
    odir = paths.resolve(out_dir)

    df = pl.read_csv(paths.resolve(manifest_info['manifest']), separator='\t', infer_schema_length=20000, null_values=[''])
    rows = df.to_dicts()
    holdout = bool(bank_spec.get('holdout', False))
    by_grp_full, stats_full = bank_build.group_trained_models(
        rows,
        models_dir=mdir,
        codetta_dir=cdir,
        min_tga_used=min_tga_used,
        preferred_max_contigs=preferred_max_contigs,
        allow_missing=False,
        holdout_benchmark_families=False,
    )
    if holdout:
        by_grp, stats = bank_build.group_trained_models(
            rows,
            models_dir=mdir,
            codetta_dir=cdir,
            min_tga_used=min_tga_used,
            preferred_max_contigs=preferred_max_contigs,
            allow_missing=False,
            holdout_benchmark_families=True,
        )
    else:
        by_grp, stats = by_grp_full, stats_full

    weighting = bank_spec.get('weighting', 'inv_sqrt_family')
    medoids_only = bool(bank_spec.get('medoids_only', False))
    strip_member_comments = bool(bank_spec.get('strip_member_comments', False))
    kb = int(bank_spec.get('k_bact', 68))
    ka = int(bank_spec.get('k_arch', 20))
    k4 = int(bank_spec.get('k4', 6))
    k25 = int(bank_spec.get('k25', 6))

    genome_by_model: dict[Path, str] = {}
    clusters: list[tuple[str, list[Path]]] = []
    for grp, k, wt in (('b11', kb, weighting), ('a11', ka, weighting), ('t4', k4, 'none'), ('t25', k25, 'none')):
        ge = by_grp[grp]
        for gid, _, mp, _ in ge:
            genome_by_model[mp] = gid
        if not ge or k <= 0:
            continue
        if holdout and len(ge) < len(by_grp_full[grp]):
            full_ge = by_grp_full[grp]
            full_idx = {e[0]: i for i, e in enumerate(full_ge)}
            if all(e[0] in full_idx for e in ge):
                dist_full, gcs_full = bank_build.load_or_compute_dist(grp, full_ge, workers=1, dist_cache=dcache)
                keep = [full_idx[e[0]] for e in ge]
                dist = dist_full[np.ix_(keep, keep)]
                gcs = [gcs_full[i] for i in keep]
                del dist_full
            else:
                dist, gcs = bank_build.load_or_compute_dist(grp, ge, workers=1, dist_cache=dcache)
        else:
            dist, gcs = bank_build.load_or_compute_dist(grp, ge, workers=1, dist_cache=dcache)
        clusters.extend(bank.cluster_table(
            ge, k, grp, weighting=wt, workers=1, dist_and_gcs=(dist, gcs), medoids_only=medoids_only
        ))
        del dist

    name = bank_spec['name']
    fname = name if name.endswith(('.bank', '.bank.gz')) else f'{name}.bank.gz'
    out_path = odir / fname
    out_path.parent.mkdir(parents=True, exist_ok=True)
    plain_path = out_path.with_suffix('') if out_path.name.endswith('.gz') else out_path
    spec_path = plain_path.with_suffix('.spec.tsv')

    split_tag = 'holdout' if holdout else 'full'
    mode_tag = ' medoids_only=true' if medoids_only else ''
    comment = (
        f"globdb-r232 split={split_tag}{mode_tag} weight={weighting} codetta_min_tga={min_tga_used} "
        f"b11={len(by_grp['b11'])}->{kb} a11={len(by_grp['a11'])}->{ka} "
        f"t4={len(by_grp['t4'])}->{k4} t25={len(by_grp['t25'])}->{k25}"
    )
    if bank_spec.get('comment'):
        comment = f"{bank_spec['comment']} {comment}"

    base_dir = mdir.parent
    bank_build.write_portable_spec(
        spec_path, clusters, base_dir=base_dir, genome_by_model=genome_by_model, header_comment=comment
    )
    cmd = [
        str(binary), 'bank', 'build', '-o', str(out_path),
        '--spec', str(spec_path), '--base-dir', str(base_dir), '--comment', comment,
    ]
    if strip_member_comments:
        cmd.append('--strip-member-comments')
    subprocess.run(cmd, check=True)
    return {
        'name': name,
        'bank': f'{out_dir}/{fname}',
        'spec': f'{out_dir}/{spec_path.name}',
        'holdout': holdout,
        'k': kb + ka + k4 + k25,
        'k_bact': kb,
        'k_arch': ka,
        'k4': k4,
        'k25': k25,
        'weighting': weighting,
        'n_models': len(clusters),
        'bytes': out_path.stat().st_size,
        'stats': stats,
    }


@TaskGenerator
def eval_holdout_bank(
    bank_info: dict,
    lengths: tuple[int, ...],
    binary_rel: str | None,
    startle_hash: str,
    gc_window: float | None = None,
    adapt_prior: float | None = None,
) -> dict:
    """Stage 5a: evaluate one held-out bank via `startle --meta --bank` across
    all 23 benchmark genomes and fragment lengths (single-threaded)."""
    _ = startle_hash
    metrics = fragments.evaluate_meta_on_fragments(
        lengths=lengths,
        bank_path=paths.resolve(bank_info['bank']),
        binary=_resolve_binary(binary_rel),
        mode='startle-meta',
        gc_window=gc_window,
        adapt_prior=adapt_prior,
    )
    return {
        'bank': bank_info['name'],
        'k': bank_info['k'],
        'k_bact': bank_info['k_bact'],
        'k_arch': bank_info['k_arch'],
        'k4': bank_info['k4'],
        'k25': bank_info['k25'],
        'weighting': bank_info['weighting'],
        'gc_window': 'default' if gc_window is None else str(gc_window),
        'adapt_prior': 'eb' if adapt_prior is None else str(adapt_prior),
        'bytes': bank_info['bytes'],
        'rows': metrics,
    }


@TaskGenerator
def eval_pyrodigal_baseline(lengths: tuple[int, ...]) -> dict:
    """Stage 5a baseline: evaluate `pyrodigal -p meta` on the exact same
    23-genome fragment buckets."""
    metrics = fragments.evaluate_meta_on_fragments(lengths=lengths, mode='pyrodigal-meta')
    return {
        'bank': 'pyrodigal-meta',
        'k': 50,
        'k_bact': 38,
        'k_arch': 0,
        'k4': 12,
        'k25': 0,
        'weighting': 'fixed',
        'gc_window': 'n/a',
        'adapt_prior': 'n/a',
        'bytes': 0,
        'rows': metrics,
    }


@TaskGenerator
def write_eval_report(eval_dir: str, eval_results: list[dict]) -> str:
    """Stage 5b: combine all held-out bank evaluations + pyrodigal baseline into
    `holdout_sweep.tsv`."""
    edir = paths.resolve(eval_dir)
    edir.mkdir(parents=True, exist_ok=True)
    flat: list[dict] = []
    meta_keys = ('bank', 'k', 'k_bact', 'k_arch', 'k4', 'k25', 'weighting', 'gc_window', 'adapt_prior', 'bytes')
    for res in eval_results:
        meta = {k: res[k] for k in meta_keys}
        for row in res['rows']:
            flat.append({**meta, **row})
    df = pl.DataFrame(flat).sort(['len_bp', 'weighting', 'k', 'gc_window', 'adapt_prior', 'bank']) if flat else pl.DataFrame()
    out = edir / 'holdout_sweep.tsv'
    tmp = out.with_suffix('.tsv.tmp')
    df.write_csv(tmp, separator='\t')
    os.replace(tmp, out)
    return f'{eval_dir}/holdout_sweep.tsv'
