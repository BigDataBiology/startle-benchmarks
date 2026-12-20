"""Where things live on disk.

Three kinds of data, kept in three separate top-level directories:

- ``data/``      curated, small, version-controlled: genome manifest, pinned
                 download sources (URL + checksum), hand-made tables.
- ``external/``  everything downloaded from outside (genomes, reference
                 annotations, verified starts). Never edited by hand and never
                 written by the benchmark. Deleting it is safe: ``pixi run
                 fetch`` re-downloads it and checks every file against
                 ``data/sources.tsv``.
- ``generated/`` everything the benchmark produces (Jug stores, gene-caller
                 outputs, reports). Deleting it is safe: ``pixi run bench``
                 regenerates it.

Code must only ever *read* from ``external/`` and only *write* to
``generated/``. To put either on another disk, make it a symlink.
"""

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

DATA_DIR = ROOT / 'data'
EXTERNAL_DIR = ROOT / 'external'
GENERATED_DIR = ROOT / 'generated'

MANIFEST = DATA_DIR / 'manifest.tsv'
SOURCES = DATA_DIR / 'sources.tsv'
TOOL_SOURCES = DATA_DIR / 'tool_sources.tsv'
# Genome collections (MAG catalogues): pinned metadata tables, the lineages
# that the SPIRE selection treats specially, and the selection itself (made
# by `python -m bench.spire select`, deterministic, kept in git).
COLLECTION_SOURCES = DATA_DIR / 'collection_sources.tsv'
SPIRE_LINEAGES = DATA_DIR / 'spire_lineages.tsv'
SPIRE_SELECTION = DATA_DIR / 'spire_selection.tsv'
# SHA-256 and size of each SPIRE MAG, recorded on its first download (SPIRE
# publishes no checksums); written by `python -m bench.spire fetch`.
SPIRE_MAG_CHECKSUMS = DATA_DIR / 'spire_mag_checksums.tsv'

# The startle repository, as a git submodule.
STARTLE_DIR = ROOT / 'startle'
STARTLE_BIN = STARTLE_DIR / 'target' / 'release' / 'startle'


def external_genome_dir(genome_id: str) -> Path:
    return EXTERNAL_DIR / 'genomes' / genome_id


def external_tool_dir(tool: str) -> Path:
    """Downloaded data a gene caller needs (e.g. model weights); see TOOL_SOURCES."""
    return EXTERNAL_DIR / 'tools' / tool


def external_collection_dir(collection: str) -> Path:
    """Downloaded metadata of a genome collection; see COLLECTION_SOURCES."""
    return EXTERNAL_DIR / 'collections' / collection


def spire_mag(genome_id: str) -> Path:
    """One SPIRE MAG, gzipped FASTA as downloaded."""
    return external_collection_dir('spire') / 'mags' / f'{genome_id}.fa.gz'


# MAG collections deposited at ENA (bench/ena_mags.py): the MAG table, from
# ENA's metadata (`list`), and the checksums pinned on first download
# (`fetch`), both in git.
def ena_mag_table(collection: str) -> Path:
    return DATA_DIR / f'{collection}_mags.tsv'


def ena_mag_checksums(collection: str) -> Path:
    return DATA_DIR / f'{collection}_mag_checksums.tsv'


def ena_mag(collection: str, file_id: str) -> Path:
    """One MAG of an ENA collection, gzipped FASTA, named by its WGS set or
    sequence accession."""
    return external_collection_dir(collection) / 'mags' / f'{file_id}.fasta.gz'


def _safe(s: str) -> str:
    return re.sub(r'[^A-Za-z0-9._+-]', '_', s)


def run_output(impl: str, version: str, genome_id: str, mode: str = 'full') -> Path:
    """GFF output of one gene-caller run.

    The name is built from every task argument that affects the output, so
    parallel workers never write to the same file.
    """
    return GENERATED_DIR / 'runs' / mode / _safe(impl) / _safe(version) / f'{_safe(genome_id)}.gff'


def stop_list(genome_id: str, ref_version) -> Path:
    """Stop list given to gene callers in oracle-stop mode (see reference.stop_list)."""
    return GENERATED_DIR / 'stops' / f'{_safe(genome_id)}.ref{ref_version}.tsv'


def timing_output(impl: str, version: str, genome_id: str) -> Path:
    return GENERATED_DIR / 'timing' / _safe(impl) / _safe(version) / f'{_safe(genome_id)}.gff'


def quickscore_output(label: str, genome_id: str, mode: str) -> Path:
    """GFF output of a `bench.quickscore` run (outside Jug); `label` names the
    binary and its arguments."""
    return GENERATED_DIR / 'quickscore' / _safe(label) / f'{_safe(genome_id)}.{_safe(mode)}.gff'


def quickscore_stop_list(genome_id: str, ref_version) -> Path:
    """`bench.quickscore`'s own copy of the oracle-stop list, apart from the
    Jug one so that it never races a running benchmark."""
    return GENERATED_DIR / 'quickscore' / 'stops' / f'{_safe(genome_id)}.ref{ref_version}.tsv'


REPORTS_DIR = GENERATED_DIR / 'reports'
BENCH_JUGDIR = GENERATED_DIR / 'bench.jugdata'
TIMING_JUGDIR = GENERATED_DIR / 'timing.jugdata'
SPIRE_JUGDIR = GENERATED_DIR / 'spire.jugdata'
# Copies of startle release builds, named by version (the binary's hash), so
# that one graph can use several builds and keep results of older ones
# (bench/jug_spire.py); kept beside the Jug stores whose results they key.
STARTLE_BUILDS_DIR = GENERATED_DIR / 'startle-builds'


def startle_build(version: str) -> Path:
    return STARTLE_BUILDS_DIR / f'startle-{version}'


# Codetta (bench/codetta.py): a resource directory per version (exclusion
# lists and Pfam profiles linked from external/, plus Codetta's cache), and
# one inference file per genome.
# Codetta refuses paths with characters outside [A-Za-z0-9_./~-] (no '+').
CODETTA_DIR = GENERATED_DIR / 'codetta'


def _codetta_safe(s: str) -> str:
    return re.sub(r'[^A-Za-z0-9_.-]', '_', s)


def codetta_resources(version: str) -> Path:
    return CODETTA_DIR / _codetta_safe(version) / 'resources'


def codetta_output(version: str, genome_id: str) -> Path:
    return CODETTA_DIR / _codetta_safe(version) / 'genomes' / f'{_codetta_safe(genome_id)}.genetic_code.out'


def codetta_workdir(version: str, genome_id: str) -> Path:
    return CODETTA_DIR / _codetta_safe(version) / 'work' / _codetta_safe(genome_id)
# kaci (bench/kaci.py): per version, the library built from the pinned
# source, and one JSON of decoding probabilities per genome, by run settings.
KACI_DIR = GENERATED_DIR / 'kaci'


def kaci_library(version: str) -> Path:
    return KACI_DIR / _safe(version) / 'libkaci.so'


def kaci_reference(version: str, exclusion: str) -> Path:
    """kaci's reference without the families of an exclusion (bench/kaci.py)."""
    return KACI_DIR / _safe(version) / f'ref-{_safe(exclusion)}.bin'


def kaci_output(version: str, settings: str, genome_id: str) -> Path:
    return KACI_DIR / _safe(version) / _safe(settings) / f'{_safe(genome_id)}.json'


SPIRE_OUTPUT_DIR = GENERATED_DIR / 'spire'   # bench/jug_spire.py: table detection and CheckM2 on SPIRE MAGs
ENA_JUGDIR = GENERATED_DIR / 'ena.jugdata'   # bench/jug_ena.py: CheckM2 on ENA MAG collections


def ena_output_dir(collection: str) -> Path:
    """Results of bench/jug_ena.py for one ENA MAG collection."""
    return GENERATED_DIR / 'ena' / _safe(collection)


def ena_batch_dir(collection: str, step: str, version: str, batch: str) -> Path:
    """Working directory of one batch of an ENA collection's MAGs in one step
    of bench/jug_ena.py, named from every task argument."""
    return ena_output_dir(collection) / _safe(step) / _safe(version) / _safe(batch)


def spire_batch_dir(step: str, version: str, batch: str) -> Path:
    """Working directory of one batch of SPIRE MAGs in one step of
    bench/jug_spire.py, named from every task argument."""
    return SPIRE_OUTPUT_DIR / _safe(step) / _safe(version) / _safe(batch)
