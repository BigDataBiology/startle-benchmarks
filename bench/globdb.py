"""GlobDB r232 public downloader and metadata/FASTA loader.

Downloads official GlobDB release 232 files from the public repository
(`https://fileshare.lisc.univie.ac.at/globdb/globdb_r232/`) into
`external/collections/globdb_r232/`, verifying the published MD5 checksums.

Escape hatch for pre-existing local or institutional mirrors (zero downloads):
pass `--globdb-dir PATH` or set `$GLOBDB_DIR` to a directory containing the
official GlobDB r232 files (`globdb_r232_checkm2.tsv[.gz]`,
`globdb_r232_taxonomy.tsv[.gz]`, and extracted `globdb_r232_genome_fasta/`).

Usage::

    python -m bench.globdb fetch [--dest DIR] [--metadata-only] [--no-extract]
    python -m bench.globdb check [--globdb-dir DIR]
"""

from __future__ import annotations

import argparse
import hashlib
import os
import sys
import tarfile
import urllib.request
from pathlib import Path

import polars as pl

from . import paths

RELEASE = 'r232'
BASE_URL = f'https://fileshare.lisc.univie.ac.at/globdb/globdb_{RELEASE}'

# Official MD5 checksums from globdb_r232_md5sum.txt.
FILES: dict[str, str] = {
    'globdb_r232_checkm2.tsv.gz': '61da09cb728e7fe4c5116de54e2f173f',
    'globdb_r232_taxonomy.tsv.gz': '7dd4a6b2c3bc3c7727118b3f772f7a4e',
    'globdb_r232_genome_fasta.tar.gz': 'c95ef3b3278b9f035e2089bd729b0b48',
}
METADATA_FILES = ('globdb_r232_checkm2.tsv.gz', 'globdb_r232_taxonomy.tsv.gz')
FASTA_ARCHIVE = 'globdb_r232_genome_fasta.tar.gz'
FASTA_SUBDIR = 'globdb_r232_genome_fasta'


def resolve_globdb_dir(globdb_dir: str | Path | None = None) -> Path:
    """Resolve the GlobDB r232 directory: explicit argument > `$GLOBDB_DIR`
    environment variable > default `external/collections/globdb_r232`."""
    if globdb_dir is not None and str(globdb_dir) != '':
        return Path(globdb_dir)
    env = os.environ.get('GLOBDB_DIR')
    if env:
        return Path(env)
    return paths.external_collection_dir(f'globdb_{RELEASE}')


def find_table(globdb_dir: Path, stem: str) -> Path:
    """Locate `<stem>.tsv` or `<stem>.tsv.gz` inside `globdb_dir`."""
    for suffix in ('.tsv', '.tsv.gz'):
        p = globdb_dir / f'{stem}{suffix}'
        if p.exists():
            return p
    raise FileNotFoundError(
        f'missing {stem}.tsv(.gz) in {globdb_dir} '
        f'(run `python -m bench.globdb fetch` or set --globdb-dir / $GLOBDB_DIR)'
    )


def md5_file(path: Path) -> str:
    with open(path, 'rb') as f:
        return hashlib.file_digest(f, 'md5').hexdigest()


def _download_one(url: str, dest: Path, expected_md5: str) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists():
        got = md5_file(dest)
        if got == expected_md5:
            print(f'cached {dest} (md5 ok)', flush=True)
            return
        raise ValueError(f'{dest}: md5 mismatch (got {got}, expected {expected_md5})')

    tmp = dest.with_name(dest.name + '.part')
    print(f'downloading {url} -> {dest}', flush=True)
    h = hashlib.md5()
    with urllib.request.urlopen(url) as resp, open(tmp, 'wb') as out:
        while True:
            chunk = resp.read(1 << 20)
            if not chunk:
                break
            out.write(chunk)
            h.update(chunk)
    got = h.hexdigest()
    if got != expected_md5:
        tmp.unlink(missing_ok=True)
        raise ValueError(f'{url}: md5 mismatch (got {got}, expected {expected_md5})')
    os.replace(tmp, dest)
    print(f'verified {dest} (md5={got})', flush=True)


def fetch(dest: Path | None = None, metadata_only: bool = False, extract: bool = True) -> Path:
    """Download public GlobDB r232 files from `BASE_URL` with MD5 verification."""
    root = resolve_globdb_dir(dest)
    root.mkdir(parents=True, exist_ok=True)
    wanted = list(METADATA_FILES) if metadata_only else [*METADATA_FILES, FASTA_ARCHIVE]
    for fname in wanted:
        _download_one(f'{BASE_URL}/{fname}', root / fname, FILES[fname])

    if not metadata_only and extract:
        fasta_dir = root / FASTA_SUBDIR
        if not fasta_dir.exists() or not any(fasta_dir.iterdir()):
            archive = root / FASTA_ARCHIVE
            print(f'extracting {archive} -> {root}', flush=True)
            with tarfile.open(archive, 'r:gz') as tf:
                tf.extractall(root, filter='data')
    return root


def _strip_fasta_ext(name: str) -> str | None:
    for ext in ('.fa.gz', '.fna.gz', '.fasta.gz', '.fa', '.fna', '.fasta'):
        if name.endswith(ext):
            return name[:-len(ext)]
    return None


def resolve_fasta_relpaths(globdb_dir: Path, genome_ids: set[str]) -> dict[str, str]:
    """Map each requested GlobDB `genome_id` to its POSIX path *relative to
    `globdb_dir`* under `globdb_r232_genome_fasta/` (supports both chunked
    `R232CHUNK*` subdirectories and flat layouts)."""
    fasta_root = globdb_dir / FASTA_SUBDIR
    if not fasta_root.exists():
        raise FileNotFoundError(
            f'missing {fasta_root} (extract {FASTA_ARCHIVE} or point --globdb-dir / $GLOBDB_DIR to an unpacked mirror)'
        )
    found: dict[str, str] = {}
    need = set(genome_ids)
    if not need:
        return found

    subdirs: list[Path] = []
    with os.scandir(fasta_root) as it:
        for entry in it:
            if entry.is_dir():
                subdirs.append(Path(entry.path))
            elif entry.is_file():
                gid = _strip_fasta_ext(entry.name)
                if gid in need:
                    found[gid] = Path(entry.path).relative_to(globdb_dir).as_posix()
                    need.remove(gid)
    for sub in sorted(subdirs):
        if not need:
            break
        with os.scandir(sub) as it:
            for entry in it:
                gid = _strip_fasta_ext(entry.name)
                if gid in need:
                    found[gid] = Path(entry.path).relative_to(globdb_dir).as_posix()
                    need.remove(gid)
    return found


def resolve_fasta_paths(globdb_dir: Path, genome_ids: set[str]) -> dict[str, str]:
    """Map each requested GlobDB `genome_id` to its full FASTA path under
    `globdb_dir/globdb_r232_genome_fasta/`."""
    return {gid: str(globdb_dir / rel) for gid, rel in resolve_fasta_relpaths(globdb_dir, genome_ids).items()}


def load_metadata(globdb_dir: Path) -> pl.DataFrame:
    """Load GlobDB r232 CheckM2 + taxonomy tables into `bank_build`'s schema
    (with empty `fasta_rel` filled after clade selection so we only scan FASTA
    directories for selected genomes)."""
    c2_path = find_table(globdb_dir, f'globdb_{RELEASE}_checkm2')
    tax_path = find_table(globdb_dir, f'globdb_{RELEASE}_taxonomy')

    c2 = pl.read_csv(
        c2_path,
        separator='\t',
        columns=['Name', 'Completeness', 'Contamination', 'Translation_Table_Used', 'Total_Contigs'],
        infer_schema_length=20000,
        null_values=['', 'NA', 'NaN', 'null', 'None'],
    )
    tax = pl.read_csv(
        tax_path,
        separator='\t',
        has_header=False,
        new_columns=['Name', 'gtdb_taxonomy'],
        infer_schema_length=20000,
    )
    df = c2.join(tax, on='Name', how='inner')

    source_expr = (
        pl.when(pl.col('Name').str.starts_with('GCF_')).then(pl.lit('refseq'))
        .when(pl.col('Name').str.starts_with('GCA_')).then(pl.lit('genbank'))
        .otherwise(pl.lit('mag'))
    )
    out = df.with_columns([
        pl.col('Name').cast(pl.String).alias('genome_id'),
        source_expr.alias('source'),
        pl.lit('').alias('fasta_rel'),
        pl.col('Name').cast(pl.String).alias('species_cluster'),
        pl.col('gtdb_taxonomy').str.extract(r'd__([^;]+)').replace({'': None}).alias('domain'),
        pl.col('gtdb_taxonomy').str.extract(r'p__([^;]+)').replace({'': None}).alias('phylum'),
        pl.col('gtdb_taxonomy').str.extract(r'c__([^;]+)').replace({'': None}).alias('class'),
        pl.col('gtdb_taxonomy').str.extract(r'o__([^;]+)').replace({'': None}).alias('order'),
        pl.col('gtdb_taxonomy').str.extract(r'f__([^;]+)').replace({'': None}).alias('family'),
        pl.col('gtdb_taxonomy').str.extract(r'g__([^;]+)').replace({'': None}).alias('genus'),
        pl.col('gtdb_taxonomy').str.extract(r's__([^;]+)').replace({'': None}).alias('species'),
        pl.col('Completeness').cast(pl.Float64).alias('completeness'),
        pl.col('Contamination').cast(pl.Float64).alias('contamination'),
        pl.col('Total_Contigs').cast(pl.Int64).alias('n_contigs'),
        pl.col('Translation_Table_Used').cast(pl.Int64).alias('table_hint'),
    ]).select([
        'genome_id', 'source', 'fasta_rel', 'species_cluster',
        'domain', 'phylum', 'class', 'order', 'family', 'genus', 'species',
        'completeness', 'contamination', 'n_contigs', 'table_hint',
    ])
    return out.filter(pl.col('completeness').is_not_null() & pl.col('contamination').is_not_null())


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog='python -m bench.globdb',
                                description='Download and verify public GlobDB r232 files.')
    sub = p.add_subparsers(dest='cmd', required=True)

    pf = sub.add_parser('fetch', help='Download official GlobDB r232 archives from globdb.org')
    pf.add_argument('--dest', help='destination directory (default: $GLOBDB_DIR or external/collections/globdb_r232)')
    pf.add_argument('--metadata-only', action='store_true', help='download CheckM2 + taxonomy TSVs only')
    pf.add_argument('--no-extract', action='store_true', help='do not extract globdb_r232_genome_fasta.tar.gz')

    pc = sub.add_parser('check', help='Verify GlobDB r232 metadata/FASTA availability in a directory')
    pc.add_argument('--globdb-dir', help='directory to check (default: $GLOBDB_DIR or external/collections/globdb_r232)')

    a = p.parse_args(argv)
    if a.cmd == 'fetch':
        root = fetch(a.dest, metadata_only=a.metadata_only, extract=not a.no_extract)
        print(f'GlobDB {RELEASE} ready at {root}')
        return 0
    root = resolve_globdb_dir(a.globdb_dir)
    c2 = find_table(root, f'globdb_{RELEASE}_checkm2')
    tax = find_table(root, f'globdb_{RELEASE}_taxonomy')
    fa = root / FASTA_SUBDIR
    print(f'GlobDB {RELEASE} dir: {root}')
    print(f'  checkm2 : {c2}')
    print(f'  taxonomy: {tax}')
    print(f'  fastas  : {fa} (exists={fa.exists()})')
    return 0


if __name__ == '__main__':
    sys.exit(main())
