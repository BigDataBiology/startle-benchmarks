"""Genomes by source: the benchmark's reference genomes and the MAGs of the
collections (SPIRE, bench/spire.py; ENA studies, bench/ena_mags.py).

Tasks take a genome's ID and source, never its path, and resolve the path
when they run (`fasta`), so that task hashes hold no machine-specific paths.
"""

from pathlib import Path

from . import datasets, ena_mags, paths


def collections() -> list[str]:
    """MAG collections: `spire`, then the ENA studies."""
    return ['spire', *sorted(ena_mags.STUDIES)]


def downloaded(collection: str) -> dict[str, Path]:
    """Genome ID -> gzipped FASTA, for the collection's MAGs that are pinned
    and present, sorted by ID (none if not downloaded: `pixi run spire-fetch`,
    `pixi run ena-fetch <collection>`). SPIRE MAGs are named by SPIRE's ID; ENA MAGs
    by their MAG name (the table's `mag` column, e.g. SHD1_0000), not by
    ENA's file ID."""
    if collection == 'spire':
        from . import spire
        mags = {g: paths.spire_mag(g) for g in spire.load_pins()}
        mags = {g: p for g, p in mags.items() if p.exists()}
    elif collection in ena_mags.STUDIES:
        pins = ena_mags.load_pins(paths.ena_mag_checksums(collection))
        mags = {}
        for mag, file_id in ena_mags.load_mags(collection).select('mag', 'file_id').iter_rows():
            f = paths.ena_mag(collection, file_id)
            if file_id in pins and f.exists():
                mags[mag] = f
    else:
        raise ValueError(f'Unknown MAG collection {collection!r}; known: {", ".join(collections())}')
    return dict(sorted(mags.items()))


def fasta(genome_id: str, source: str) -> Path:
    """A genome's FASTA (possibly gzipped): source `reference` (a benchmark
    genome) or a MAG collection (`spire`, or an ENA study such as `shdogs`)."""
    if source == 'reference':
        return datasets.genome_files(genome_id).genome
    if source == 'spire':
        return paths.spire_mag(genome_id)
    return downloaded(source)[genome_id]


def batches(ids: list[str], size: int):
    """(name, ids) per batch of ``size``; the name spans the batch's first and last IDs."""
    for i in range(0, len(ids), size):
        yield f'{ids[i]}..{ids[min(i + size, len(ids)) - 1]}', ids[i:i + size]
