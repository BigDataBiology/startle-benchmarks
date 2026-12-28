"""Task graph for building full and held-out GlobDB r232 metagenomic model banks.

Loaded by the thin Jugfile `bench/jug_bank.py` (following the same pattern as
`bench/graph.py` + `bench/jug_tools.py` / `bench/jug_startle.py`).

Uses `jug.bvalue()` for the two data-dependent fan-outs (selected clades ->
training batches -> unflagged table-4 genomes for Codetta), keeps all task
arguments machine-independent (repo-relative paths and content hashes; the
GlobDB root `$GLOBDB_DIR` or `external/collections/globdb_r232` is resolved at
runtime), and writes portable `.spec.tsv` files with relative paths and FASTA
SHA-256 hashes.
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

import jug
import polars as pl

from . import bank_build, bank_tasks, codetta as codetta_mod, globdb, paths

DEFAULT_EVAL_LENGTHS = (500, 1000, 2000, 5000, 10000, 20000, 50000, 100000, 200000)

DEFAULT_GC_WINDOW_SWEEP_BANKS = (
    'globdb_r232_holdout_k50_wsqrt',
    'globdb_r232_holdout_k55_wsqrt',
    'globdb_r232_holdout_k60_wsqrt',
    'globdb_r232_holdout_k65_wsqrt',
    'globdb_r232_holdout_k70_wsqrt',
    'globdb_r232_holdout_k75_wsqrt',
    'globdb_r232_holdout_k80_wsqrt',
    'globdb_r232_holdout_k85_wsqrt',
    'globdb_r232_holdout_k90_wsqrt',
    'globdb_r232_holdout_k95_wsqrt',
    'globdb_r232_holdout_k100_wsqrt',
    'globdb_r232_holdout_k150_wsqrt',
    'globdb_r232_holdout_k200_wsqrt',
    'globdb_r232_holdout_k300_wsqrt',
)
DEFAULT_GC_WINDOWS = (0.04, 0.06, 0.08, 0.10, 0.15)  # 0.12 is covered by default run
DEFAULT_ADAPT_PRIOR_SWEEP_BANK = 'globdb_r232_holdout_k100_wsqrt'
DEFAULT_ADAPT_PRIORS = (0.0, 50.0, 100.0, 200.0)     # EB default is covered by default run

# Paired full + held-out bank specifications:
# - 18-point k sweep (25..400, step 5 across 50..100) with inv_sqrt_family
# - weighting sweep (none, inv_family) at k=50, 100, 200
# - stratum allocation variants (bact-heavy, arch-heavy) at k=100
_BANK_TEMPLATES = [
    ('k25_wsqrt',           17,  4,  2,  2, 'inv_sqrt_family'),
    ('k35_wsqrt',           24,  7,  2,  2, 'inv_sqrt_family'),
    ('k50_wsqrt',           34, 10,  3,  3, 'inv_sqrt_family'),
    ('k55_wsqrt',           37, 11,  4,  3, 'inv_sqrt_family'),
    ('k60_wsqrt',           41, 12,  4,  3, 'inv_sqrt_family'),
    ('k65_wsqrt',           44, 13,  4,  4, 'inv_sqrt_family'),
    ('k70_wsqrt',           48, 14,  4,  4, 'inv_sqrt_family'),
    ('k75_wsqrt',           51, 15,  5,  4, 'inv_sqrt_family'),
    ('k80_wsqrt',           54, 16,  5,  5, 'inv_sqrt_family'),
    ('k85_wsqrt',           58, 17,  5,  5, 'inv_sqrt_family'),
    ('k90_wsqrt',           62, 18,  5,  5, 'inv_sqrt_family'),
    ('k95_wsqrt',           65, 19,  6,  5, 'inv_sqrt_family'),
    ('k100_wsqrt',          68, 20,  6,  6, 'inv_sqrt_family'),
    ('k125_wsqrt',          85, 25,  8,  7, 'inv_sqrt_family'),
    ('k150_wsqrt',         102, 30, 10,  8, 'inv_sqrt_family'),
    ('k200_wsqrt',         136, 40, 14, 10, 'inv_sqrt_family'),
    ('k300_wsqrt',         208, 56, 22, 14, 'inv_sqrt_family'),
    ('k400_wsqrt',         280, 72, 30, 18, 'inv_sqrt_family'),
    ('k50_none',            34, 10,  3,  3, 'none'),
    ('k50_winv',            34, 10,  3,  3, 'inv_family'),
    ('k100_none',           68, 20,  6,  6, 'none'),
    ('k100_winv',           68, 20,  6,  6, 'inv_family'),
    ('k200_none',          136, 40, 14, 10, 'none'),
    ('k200_winv',          136, 40, 14, 10, 'inv_family'),
    ('k100_wsqrt_bacthi',   76, 14,  6,  4, 'inv_sqrt_family'),
    ('k100_wsqrt_archhi',   60, 28,  6,  6, 'inv_sqrt_family'),
]

DEFAULT_BANKS = [
    {
        'name': f'globdb_r232_{split}_{tag}',
        'holdout': split == 'holdout',
        'k_bact': kb, 'k_arch': ka, 'k4': k4, 'k25': k25, 'weighting': wt,
    }
    for split in ('full', 'holdout')
    for tag, kb, ka, k4, k25, wt in _BANK_TEMPLATES
] + [
    # Compact k=5 medoid-only test bank (3 b11 + 1 a11 + 1 t4, ~90 KB) suitable
    # for committing to startle's git repo as a CI/smoke-test bank.
    {
        'name': 'globdb_r232_test_k5_medoids',
        'holdout': False,
        'k_bact': 3, 'k_arch': 1, 'k4': 1, 'k25': 0,
        'weighting': 'inv_sqrt_family',
        'medoids_only': True,
    },
]


def _portable_path(p: str | Path) -> str:
    """Convert a path under `paths.ROOT` to a repo-relative POSIX string so
    Jug task hashes are identical across machines; leave external paths intact."""
    path = Path(p)
    if not path.is_absolute():
        return path.as_posix()
    try:
        return paths.relative(path)
    except ValueError:
        return str(path)


def load_config(config_path: str | Path | None = None) -> dict:
    """Load optional `$BANK_CONFIG` JSON overrides (defaulting to
    `generated/bank_globdb_r232`)."""
    env_cfg = os.environ.get('BANK_CONFIG')
    if config_path is None and not env_cfg:
        return {'work_dir': paths.relative(paths.BANK_DIR)}
    p = Path(config_path) if config_path is not None else Path(env_cfg)
    cfg = json.loads(p.read_text())
    cfg.setdefault('work_dir', paths.relative(paths.BANK_DIR))
    return cfg


def _globdb_meta_hash(gdb_root: Path) -> str:
    c2 = globdb.find_table(gdb_root, f'globdb_{globdb.RELEASE}_checkm2')
    tax = globdb.find_table(gdb_root, f'globdb_{globdb.RELEASE}_taxonomy')
    h = hashlib.sha256()
    h.update(bank_tasks.file_sha256(c2).encode())
    h.update(bank_tasks.file_sha256(tax).encode())
    return h.hexdigest()


def build_graph(cfg: dict) -> dict:
    work = _portable_path(cfg['work_dir'])
    manifest_path = f'{work}/selected.tsv'
    models_dir = f'{work}/models'
    codetta_dir = f'{work}/codetta'
    dist_cache = f'{work}/dist'
    banks_dir = f'{work}/banks'
    eval_dir = f'{work}/eval'

    binary_override = cfg.get('binary')
    binary_rel = _portable_path(binary_override) if binary_override is not None else None
    binary_abs = paths.STARTLE_BIN if binary_rel is None else paths.resolve(binary_rel)
    startle_hash = bank_tasks.file_sha256(binary_abs)
    model_name = cfg.get('model')  # None -> startle default model
    min_completeness = float(cfg.get('min_completeness', 90.0))
    max_contamination = float(cfg.get('max_contamination', 5.0))
    recoded_min_completeness = float(cfg.get('recoded_min_completeness', 85.0))
    preferred_max_contigs = int(cfg.get('preferred_max_contigs', 200))
    holdout = bool(cfg.get('holdout_benchmark_families', False))
    min_tga_used = int(cfg.get('min_tga_used', bank_build.DEFAULT_MIN_TGA_USED))
    batch_size = max(1, int(cfg.get('train_batch_size', 50)))
    bank_specs = cfg.get('banks', DEFAULT_BANKS)

    gdb_root = globdb.resolve_globdb_dir()
    gdb_hash = _globdb_meta_hash(gdb_root)

    # Stage 1: select deduplicated GlobDB r232 clades (bvalue stops until ready).
    manifest_task = bank_tasks.select_clades(
        gdb_hash, min_completeness, max_contamination, recoded_min_completeness,
        preferred_max_contigs, holdout, manifest_path,
    )
    manifest_info = jug.bvalue(manifest_task)
    rows = pl.read_csv(
        paths.resolve(manifest_info['manifest']), separator='\t', infer_schema_length=20000, null_values=['']
    ).to_dicts()
    rows_by_id = {r['genome_id']: r for r in rows}

    # Stage 2: train startle -g 11,4 in batches (bvalue stops until all batches finish).
    train_tasks = [
        bank_tasks.train_batch(startle_hash, binary_rel, model_name, models_dir, rows[i:i + batch_size])
        for i in range(0, len(rows), batch_size)
    ]
    trained_batches = jug.bvalue(train_tasks)

    # Stage 3 (required): run pinned Codetta on every unflagged startle-table-4 genome.
    t4_ids = sorted(
        gid
        for batch_res in trained_batches
        for gid, tbl, rejected in batch_res
        if tbl == 4 and not rejected
    )
    cod_results = []
    if t4_ids:
        cod_ver = codetta_mod.version()
        resources = bank_tasks.prepare_codetta(cod_ver)
        cod_results = [
            bank_tasks.verify_codetta(
                cod_ver, resources, startle_hash, binary_rel, model_name,
                models_dir, codetta_dir, rows_by_id[gid],
            )
            for gid in t4_ids
        ]
    cod_summary = bank_tasks.write_codetta_summary(codetta_dir, cod_results)

    # Stage 4: compute per-stratum distance matrices once, then build all banks.
    dist_tasks = [
        bank_tasks.compute_stratum_dist(
            grp, manifest_task, cod_summary, models_dir, codetta_dir,
            dist_cache, min_tga_used, preferred_max_contigs, startle_hash,
        )
        for grp in ('b11', 'a11', 't4', 't25')
    ]
    effective_specs = [{'holdout': holdout, **spec} for spec in bank_specs]
    built_banks = [
        bank_tasks.build_bank(
            spec, manifest_task, cod_summary, dist_tasks,
            models_dir, codetta_dir, dist_cache, banks_dir,
            min_tga_used, preferred_max_contigs, binary_rel, startle_hash,
        )
        for spec in effective_specs
    ]

    # Stage 5: benchmark held-out banks (+ gc_window/adapt_prior sweeps + pyrodigal-meta).
    eval_holdout = bool(cfg.get('eval_holdout', True))
    eval_lengths = tuple(int(x) for x in cfg.get('eval_lengths', DEFAULT_EVAL_LENGTHS))
    eval_tasks = []
    eval_report = None
    if eval_holdout:
        holdout_by_name = {
            spec['name']: bt
            for spec, bt in zip(effective_specs, built_banks)
            if spec.get('holdout')
        }
        if holdout_by_name:
            for bt in holdout_by_name.values():
                eval_tasks.append(bank_tasks.eval_holdout_bank(bt, eval_lengths, binary_rel, startle_hash))
            gc_sweep_banks = cfg.get('gc_window_sweep_banks', DEFAULT_GC_WINDOW_SWEEP_BANKS)
            gc_windows = [float(x) for x in cfg.get('gc_windows', DEFAULT_GC_WINDOWS)]
            for bname in gc_sweep_banks:
                if bname in holdout_by_name:
                    for gw in gc_windows:
                        eval_tasks.append(bank_tasks.eval_holdout_bank(
                            holdout_by_name[bname], eval_lengths, binary_rel, startle_hash, gc_window=gw,
                        ))
            adapt_bank = cfg.get('adapt_prior_sweep_bank', DEFAULT_ADAPT_PRIOR_SWEEP_BANK)
            adapt_priors = [float(x) for x in cfg.get('adapt_priors', DEFAULT_ADAPT_PRIORS)]
            if adapt_bank in holdout_by_name:
                for ap in adapt_priors:
                    eval_tasks.append(bank_tasks.eval_holdout_bank(
                        holdout_by_name[adapt_bank], eval_lengths, binary_rel, startle_hash, adapt_prior=ap,
                    ))
            eval_tasks.append(bank_tasks.eval_pyrodigal_baseline(eval_lengths))
            eval_report = bank_tasks.write_eval_report(eval_dir, eval_tasks)

    return {
        'manifest': manifest_task,
        'train': train_tasks,
        'codetta': cod_results,
        'codetta_summary': cod_summary,
        'dists': dist_tasks,
        'banks': built_banks,
        'eval': eval_tasks,
        'eval_report': eval_report,
    }
