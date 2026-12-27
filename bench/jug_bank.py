"""Jugfile for building BOTH full (production) and held-out (benchmark)
GlobDB r232 metagenomic model banks on HPC in one shared pass.

Reads GlobDB r232 from `$GLOBDB_DIR` (mirror escape hatch) or
`external/collections/globdb_r232` (populated by `pixi run globdb-fetch`), and
writes all outputs to `generated/bank_globdb_r232/` using the Jug store at
`generated/bank.jugdata`. Trained models, Codetta verifications, and cached
distance matrices are computed ONCE and reused across all 12 banks (5 full +
7 held-out excluding the 22 benchmark GTDB families, zero data leakage):

    # Standard full + held-out GlobDB r232 build (no config file needed):
    pixi run bank
    pixi run bank-status

    # Using an existing local/institutional GlobDB r232 mirror:
    GLOBDB_DIR=/path/to/globdb_r232 pixi run bank

Because the stages have different CPU/memory profiles, you can route cluster
workers by task name (`--name`):

    bench.bank_tasks.select_clades         1 thread, ~2 min, ~2 GB RAM
    bench.bank_tasks.train_batch           1 thread, ~30-60 s per 50 genomes (~924 tasks)
    bench.bank_tasks.verify_codetta        $CODETTA_JOBS (default 2) threads, ~5-15 min/genome (~1k tasks)
    bench.bank_tasks.compute_stratum_dist  $CLUSTER_THREADS (default 8; use 16-32), ~1.5-2.5 h, ~16 GB RAM for b11
    bench.bank_tasks.build_bank            1 thread, ~1-2 min, ~16 GB RAM per bank (22 banks: full + held-out)
    bench.bank_tasks.eval_holdout_bank     1 thread, ~30-90 s per held-out bank (23-genome fragment benchmark)

Optional `$BANK_CONFIG` JSON file overrides defaults (e.g. custom `k` /
weightings or an alternative output directory under `generated/`).
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

import jug
import polars as pl

from bench import bank_hpc, bank_tasks, codetta as codetta_mod, globdb, paths

DEFAULT_EVAL_LENGTHS = (500, 2000, 10000, 20000, 50000, 200000)

# Build BOTH full production banks and held-out benchmark banks (excluding the
# 22 benchmark families) across the meaningful `k` curve (25..400) and family
# weightings (`none`, `inv_sqrt_family`, `inv_family`) from one shared pass.
DEFAULT_BANKS = [
    # Full (production) banks — ready to ship once the held-out sweep picks (k, weighting):
    {'name': 'globdb_r232_full_k25_wsqrt',  'holdout': False, 'k_bact': 17,  'k_arch': 4,  'k4': 2,  'k25': 2,  'weighting': 'inv_sqrt_family'},
    {'name': 'globdb_r232_full_k50_wsqrt',  'holdout': False, 'k_bact': 34,  'k_arch': 10, 'k4': 3,  'k25': 3,  'weighting': 'inv_sqrt_family'},
    {'name': 'globdb_r232_full_k75_wsqrt',  'holdout': False, 'k_bact': 51,  'k_arch': 15, 'k4': 5,  'k25': 4,  'weighting': 'inv_sqrt_family'},
    {'name': 'globdb_r232_full_k100_wsqrt', 'holdout': False, 'k_bact': 68,  'k_arch': 20, 'k4': 6,  'k25': 6,  'weighting': 'inv_sqrt_family'},
    {'name': 'globdb_r232_full_k150_wsqrt', 'holdout': False, 'k_bact': 102, 'k_arch': 30, 'k4': 10, 'k25': 8,  'weighting': 'inv_sqrt_family'},
    {'name': 'globdb_r232_full_k200_wsqrt', 'holdout': False, 'k_bact': 136, 'k_arch': 40, 'k4': 14, 'k25': 10, 'weighting': 'inv_sqrt_family'},
    {'name': 'globdb_r232_full_k300_wsqrt', 'holdout': False, 'k_bact': 208, 'k_arch': 56, 'k4': 22, 'k25': 14, 'weighting': 'inv_sqrt_family'},
    {'name': 'globdb_r232_full_k400_wsqrt', 'holdout': False, 'k_bact': 280, 'k_arch': 72, 'k4': 30, 'k25': 18, 'weighting': 'inv_sqrt_family'},
    {'name': 'globdb_r232_full_k100_none',  'holdout': False, 'k_bact': 68,  'k_arch': 20, 'k4': 6,  'k25': 6,  'weighting': 'none'},
    {'name': 'globdb_r232_full_k100_winv',  'holdout': False, 'k_bact': 68,  'k_arch': 20, 'k4': 6,  'k25': 6,  'weighting': 'inv_family'},
    # Held-out (benchmark) banks — strictly exclude all 22 benchmark GTDB families:
    {'name': 'globdb_r232_holdout_k25_wsqrt',  'holdout': True, 'k_bact': 17,  'k_arch': 4,  'k4': 2,  'k25': 2,  'weighting': 'inv_sqrt_family'},
    {'name': 'globdb_r232_holdout_k50_wsqrt',  'holdout': True, 'k_bact': 34,  'k_arch': 10, 'k4': 3,  'k25': 3,  'weighting': 'inv_sqrt_family'},
    {'name': 'globdb_r232_holdout_k75_wsqrt',  'holdout': True, 'k_bact': 51,  'k_arch': 15, 'k4': 5,  'k25': 4,  'weighting': 'inv_sqrt_family'},
    {'name': 'globdb_r232_holdout_k100_wsqrt', 'holdout': True, 'k_bact': 68,  'k_arch': 20, 'k4': 6,  'k25': 6,  'weighting': 'inv_sqrt_family'},
    {'name': 'globdb_r232_holdout_k150_wsqrt', 'holdout': True, 'k_bact': 102, 'k_arch': 30, 'k4': 10, 'k25': 8,  'weighting': 'inv_sqrt_family'},
    {'name': 'globdb_r232_holdout_k200_wsqrt', 'holdout': True, 'k_bact': 136, 'k_arch': 40, 'k4': 14, 'k25': 10, 'weighting': 'inv_sqrt_family'},
    {'name': 'globdb_r232_holdout_k300_wsqrt', 'holdout': True, 'k_bact': 208, 'k_arch': 56, 'k4': 22, 'k25': 14, 'weighting': 'inv_sqrt_family'},
    {'name': 'globdb_r232_holdout_k400_wsqrt', 'holdout': True, 'k_bact': 280, 'k_arch': 72, 'k4': 30, 'k25': 18, 'weighting': 'inv_sqrt_family'},
    {'name': 'globdb_r232_holdout_k50_none',   'holdout': True, 'k_bact': 34,  'k_arch': 10, 'k4': 3,  'k25': 3,  'weighting': 'none'},
    {'name': 'globdb_r232_holdout_k50_winv',   'holdout': True, 'k_bact': 34,  'k_arch': 10, 'k4': 3,  'k25': 3,  'weighting': 'inv_family'},
    {'name': 'globdb_r232_holdout_k100_none',  'holdout': True, 'k_bact': 68,  'k_arch': 20, 'k4': 6,  'k25': 6,  'weighting': 'none'},
    {'name': 'globdb_r232_holdout_k100_winv',  'holdout': True, 'k_bact': 68,  'k_arch': 20, 'k4': 6,  'k25': 6,  'weighting': 'inv_family'},
]


def load_config(config_path: str | Path | None = None) -> dict:
    env_cfg = os.environ.get('BANK_CONFIG')
    if config_path is None and not env_cfg:
        return {'work_dir': str(paths.BANK_DIR), 'globdb': True}
    p = Path(config_path) if config_path is not None else Path(env_cfg)
    cfg = json.loads(p.read_text())
    cfg.setdefault('work_dir', str(paths.BANK_DIR))
    if not (cfg.get('globdb') or cfg.get('globdb_dir') or cfg.get('spire_meta') or cfg.get('progenomes_meta')):
        cfg['globdb'] = True
    return cfg


def _globdb_meta_hash(gdb_root: Path) -> str:
    c2 = globdb.find_table(gdb_root, f'globdb_{globdb.RELEASE}_checkm2')
    tax = globdb.find_table(gdb_root, f'globdb_{globdb.RELEASE}_taxonomy')
    h = hashlib.sha256()
    h.update(bank_tasks.file_sha256(c2).encode())
    h.update(bank_tasks.file_sha256(tax).encode())
    return h.hexdigest()


def build_graph(cfg: dict) -> dict:
    work = Path(cfg['work_dir'])
    manifest_path = str(work / 'selected.tsv')
    models_dir = str(work / 'models')
    codetta_dir = str(work / 'codetta')
    dist_cache = str(work / 'dist')
    banks_dir = str(work / 'banks')

    binary = str(cfg.get('binary', paths.STARTLE_BIN))
    startle_hash = bank_tasks.file_sha256(binary)
    model_name = cfg.get('model', 'coding-start-context-mix-length-beta-seed-overlap-gen-stopfree')
    min_completeness = float(cfg.get('min_completeness', 90.0))
    max_contamination = float(cfg.get('max_contamination', 5.0))
    recoded_min_completeness = float(cfg.get('recoded_min_completeness', 85.0))
    preferred_max_contigs = int(cfg.get('preferred_max_contigs', 200))
    max_genera_per_family = int(cfg.get('max_genera_per_family', 0))
    include_no_genus = bool(cfg.get('include_no_genus', True))
    holdout = bool(cfg.get('holdout_benchmark_families', False))
    min_tga_used = int(cfg.get('min_tga_used', bank_hpc.DEFAULT_MIN_TGA_USED))
    batch_size = max(1, int(cfg.get('train_batch_size', 50)))
    bank_specs = cfg.get('banks', DEFAULT_BANKS)

    gdb_dir: str | None = None
    gdb_hash: str | None = None
    if cfg.get('globdb') or cfg.get('globdb_dir'):
        gdb_root = globdb.resolve_globdb_dir(cfg.get('globdb_dir'))
        gdb_dir = str(gdb_root)
        gdb_hash = _globdb_meta_hash(gdb_root)

    spire_meta = cfg.get('spire_meta')
    pg_meta = cfg.get('progenomes_meta')
    spire_hash = bank_tasks.file_sha256(spire_meta) if spire_meta else None
    pg_hash = bank_tasks.file_sha256(pg_meta) if pg_meta else None

    # Stage 1: select deduplicated clades from GlobDB r232 (or SPIRE/proGenomes).
    manifest_task = bank_tasks.select_clades(
        gdb_dir, gdb_hash,
        spire_meta, spire_hash, cfg.get('spire_fasta_template'),
        pg_meta, pg_hash, cfg.get('progenomes_fasta_template'),
        min_completeness, max_contamination, recoded_min_completeness,
        preferred_max_contigs, max_genera_per_family, include_no_genus, holdout, manifest_path,
    )
    jug.barrier()

    manifest_info = jug.value(manifest_task)
    rows = pl.read_csv(manifest_info['manifest'], separator='\t', infer_schema_length=20000, null_values=['']).to_dicts()
    rows_by_id = {r['genome_id']: r for r in rows}

    # Stage 2: train startle -g 11,4 in batches across cluster workers.
    train_tasks = [
        bank_tasks.train_batch(startle_hash, binary, model_name, models_dir, rows[i:i + batch_size])
        for i in range(0, len(rows), batch_size)
    ]
    jug.barrier()

    # Stage 3 (required): run pinned Codetta on every unflagged startle-detected table-4 genome.
    t4_ids = sorted(
        gid
        for batch_res in jug.value(train_tasks)
        for gid, tbl, rejected in batch_res
        if tbl == 4 and not rejected
    )
    cod_results = []
    if t4_ids:
        cod_ver = codetta_mod.version()
        resources = bank_tasks.prepare_codetta(cod_ver)
        cod_results = [
            bank_tasks.verify_codetta(
                cod_ver, resources, startle_hash, binary, model_name,
                models_dir, codetta_dir, rows_by_id[gid],
            )
            for gid in t4_ids
        ]
    cod_summary = bank_tasks.write_codetta_summary(codetta_dir, cod_results)

    # Stage 4: compute per-stratum distance matrices once, then build all requested banks.
    dist_tasks = [
        bank_tasks.compute_stratum_dist(
            grp, manifest_task, cod_summary, models_dir, codetta_dir,
            dist_cache, min_tga_used, preferred_max_contigs, startle_hash,
        )
        for grp in ('b11', 'a11', 't4', 't25')
    ]
    eval_dir = str(work / 'eval')
    eval_holdout = bool(cfg.get('eval_holdout', True))
    eval_lengths = tuple(int(x) for x in cfg.get('eval_lengths', DEFAULT_EVAL_LENGTHS))
    effective_specs = [{'holdout': holdout, **spec} for spec in bank_specs]
    built_banks = [
        bank_tasks.build_bank(
            spec, manifest_task, cod_summary, dist_tasks,
            models_dir, codetta_dir, dist_cache, banks_dir,
            min_tga_used, preferred_max_contigs, binary, startle_hash,
        )
        for spec in effective_specs
    ]

    # Stage 5: automatically benchmark every held-out bank (+ pyrodigal-meta
    # baseline) on the 23-genome fragment suite into `eval/holdout_sweep.tsv`.
    eval_tasks = []
    eval_report = None
    if eval_holdout:
        holdout_bank_tasks = [
            bt for spec, bt in zip(effective_specs, built_banks) if spec.get('holdout')
        ]
        if holdout_bank_tasks:
            eval_tasks = [
                bank_tasks.eval_holdout_bank(bt, eval_lengths, binary, startle_hash)
                for bt in holdout_bank_tasks
            ]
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


if __name__ == 'jug_bank':
    results = build_graph(load_config())
