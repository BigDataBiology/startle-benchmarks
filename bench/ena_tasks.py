"""Jug tasks of bench/jug_ena.py: CheckM2 on the MAGs of an ENA collection
(bench/ena_mags.py), from its own Prodigal calls and from startle's.

The work is that of bench/spire_tasks.py (same CheckM2 runs, same startle
builds); only the MAGs and output paths differ. Genomes are named by their
MAG name (the table's `mag` column, e.g. SHD1_0000), not by ENA's file ID.
"""

from pathlib import Path

import polars as pl
from jug import TaskGenerator

from . import ena_mags, paths, spire_tasks


def downloaded_mags(collection: str) -> dict[str, Path]:
    """MAG name -> gzipped FASTA, for the collection's MAGs that are pinned
    and present, sorted by name."""
    pins = ena_mags.load_pins(paths.ena_mag_checksums(collection))
    mags = {}
    for mag, file_id in ena_mags.load_mags(collection).select('mag', 'file_id').iter_rows():
        f = paths.ena_mag(collection, file_id)
        if file_id in pins and f.exists():
            mags[mag] = f
    if not mags:
        raise SystemExit(f'No {collection} MAGs downloaded: run `pixi run ena-fetch {collection}`')
    return dict(sorted(mags.items()))


def _mags(collection: str, genome_ids) -> dict[str, Path]:
    have = downloaded_mags(collection)
    return {g: have[g] for g in genome_ids}


@TaskGenerator
def checkm2_prodigal(collection: str, version: str, batch: str, genome_ids: list[str]) -> list[dict]:
    """CheckM2 as everyone runs it: its own Prodigal calls, table chosen by its rule."""
    spire_tasks._check_checkm2(version)
    d = paths.ena_batch_dir(collection, 'checkm2-prodigal', version, batch)
    return spire_tasks.run_checkm2_prodigal(_mags(collection, genome_ids), d)


@TaskGenerator
def checkm2_startle(collection: str, model: str, startle_version: str, version: str, batch: str,
                    baseline: list[dict]) -> list[dict]:
    """CheckM2 on startle's proteins, each MAG under the table CheckM2 chose
    for it in its Prodigal run (`baseline`), so only the gene calls differ."""
    spire_tasks._check_startle(startle_version)
    spire_tasks._check_checkm2(version)
    d = paths.ena_batch_dir(collection, f'checkm2-startle-{model}', f'{version}+startle.{startle_version}', batch)
    mags = _mags(collection, [r['genome_id'] for r in baseline])
    return spire_tasks.run_checkm2_startle(mags, model, startle_version, d, baseline)


@TaskGenerator
def checkm2_startle_auto(collection: str, model: str, startle_version: str, version: str, batch: str,
                         genome_ids: list[str]) -> list[dict]:
    """CheckM2 on startle's proteins, startle choosing the table (`-g auto`)."""
    spire_tasks._check_startle(startle_version)
    spire_tasks._check_checkm2(version)
    d = paths.ena_batch_dir(collection, f'checkm2-startle-auto-{model}', f'{version}+startle.{startle_version}',
                            batch)
    return spire_tasks.run_checkm2_startle_auto(_mags(collection, genome_ids), model, startle_version, d)


@TaskGenerator
def write_table(collection: str, rows: list[list[dict]], name: str) -> str:
    """Concatenate batch results into generated/ena/<collection>/<name>.tsv; return its path."""
    out = paths.ena_output_dir(collection) / f'{name}.tsv'
    out.parent.mkdir(parents=True, exist_ok=True)
    pl.DataFrame([r for batch in rows for r in batch], infer_schema_length=None).write_csv(out, separator='\t')
    return str(out)
