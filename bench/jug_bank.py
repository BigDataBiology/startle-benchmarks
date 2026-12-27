"""Jugfile for building the GlobDB r232 metagenomic model bank on HPC.

Point `$BANK_CONFIG` at a JSON config file describing the working directory and
desired bank(s), then launch Jug workers across cluster nodes:

    # Public default (after `python -m bench.globdb fetch`, or set $GLOBDB_DIR to an existing mirror):
    BANK_CONFIG=work/bank.json jug execute --jugdir work/bank.jugdata bench/jug_bank.py
    BANK_CONFIG=work/bank.json jug status  --jugdir work/bank.jugdata bench/jug_bank.py

Because the stages have different CPU/memory profiles, you can optionally route
cluster jobs by task name (`--name`):

    bench.bank_tasks.select_clades         1 thread, ~10 s
    bench.bank_tasks.train_batch           1 thread, ~30-60 s per 50 genomes
    bench.bank_tasks.verify_codetta        $CODETTA_JOBS (default 2) threads, ~5-15 min/genome
    bench.bank_tasks.compute_stratum_dist  $CLUSTER_THREADS (default 8) threads, ~2-16 GB RAM
    bench.bank_tasks.build_bank            1 thread, ~30 s per bank

Example `work/bank.json` (uses `$GLOBDB_DIR` or `external/collections/globdb_r232`
when `globdb: true`, or set `globdb_dir` explicitly as an escape hatch)::

    {
      "work_dir": "work/bank_globdb_r232",
      "globdb": true,
      "holdout_benchmark_families": false,
      "preferred_max_contigs": 200,
      "max_genera_per_family": 0,
      "min_tga_used": 100,
      "train_batch_size": 50,
      "banks": [
        {"name": "startle_r232_k50",  "k_bact": 34, "k_arch": 10, "k4": 3, "k25": 3, "weighting": "inv_sqrt_family"},
        {"name": "startle_r232_k100", "k_bact": 68, "k_arch": 20, "k4": 6, "k25": 6, "weighting": "inv_sqrt_family"}
      ]
    }
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

import jug
import polars as pl

from bench import bank_hpc, bank_tasks, codetta as codetta_mod, globdb, paths

DEFAULT_BANKS = [
    {'name': 'globdb_k50_wsqrt', 'k_bact': 34, 'k_arch': 10, 'k4': 3, 'k25': 3, 'weighting': 'inv_sqrt_family'},
    {'name': 'globdb_k100_wsqrt', 'k_bact': 68, 'k_arch': 20, 'k4': 6, 'k25': 6, 'weighting': 'inv_sqrt_family'},
]


def load_config(config_path: str | Path | None = None) -> dict:
    p = Path(config_path) if config_path is not None else Path(os.environ['BANK_CONFIG'])
    cfg = json.loads(p.read_text())
    if not (cfg.get('globdb') or cfg.get('globdb_dir') or cfg.get('spire_meta') or cfg.get('progenomes_meta')):
        raise ValueError(f'{p}: must set globdb/globdb_dir, spire_meta, or progenomes_meta')
    if not cfg.get('work_dir'):
        raise ValueError(f'{p}: must set work_dir')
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
    built_banks = [
        bank_tasks.build_bank(
            spec, manifest_task, cod_summary, dist_tasks,
            models_dir, codetta_dir, dist_cache, banks_dir,
            min_tga_used, preferred_max_contigs, binary, startle_hash,
        )
        for spec in bank_specs
    ]
    return {
        'manifest': manifest_task,
        'train': train_tasks,
        'codetta': cod_results,
        'codetta_summary': cod_summary,
        'dists': dist_tasks,
        'banks': built_banks,
    }


if __name__ != '__main__' and os.environ.get('BANK_CONFIG'):
    results = build_graph(load_config())
