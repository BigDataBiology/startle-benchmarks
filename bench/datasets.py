"""Genome manifest and downloads.

``data/manifest.tsv`` lists the genomes; ``data/sources.tsv`` pins, for each
genome, the URL and SHA-256 of every file to download. ``fetch`` downloads
them into ``external/genomes/<genome_id>/`` and verifies the checksums.

Downloading is deliberately *not* a Jug task: ``external/`` is a cache of
outside data, filled by an explicit step (``pixi run fetch``), and the Jug
graph only reads it (through ``timed_path``, so a re-download invalidates
the downstream tasks).

Usage::

    python -m bench.datasets fetch [GENOME_ID ...] [--force]
    python -m bench.datasets check
    python -m bench.datasets list
"""

import argparse
import csv
import datetime
import gzip
import hashlib
import os
import shutil
import sys
import urllib.request
from dataclasses import dataclass
from pathlib import Path

from . import paths

# File name in external/genomes/<id>/ for each role in sources.tsv.
ROLE_FILES = {
    'genome': 'genome.fna',        # FASTA, all replicons/contigs
    'reference': 'reference.gff',  # RefSeq-like annotation: used for 3' ends only
    'verified': 'verified.gff',    # experimentally verified starts
}

USER_AGENT = 'orf-bench/0.1 (gene-caller benchmark)'


@dataclass(frozen=True)
class Genome:
    genome_id: str
    organism: str
    domain: str
    translation_table: int
    initiation_class: str
    verified_starts: bool
    notes: str


@dataclass(frozen=True)
class Source:
    genome_id: str
    role: str
    url: str
    sha256: str
    provenance: str


@dataclass(frozen=True)
class GenomeFiles:
    genome: Path
    reference: Path | None
    verified: Path | None


def _read_tsv(path: Path) -> list[dict]:
    with open(path, newline='') as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    return [r for r in rows if not r[next(iter(r))].startswith('#')]


def load_manifest(path: Path = paths.MANIFEST) -> list[Genome]:
    out = []
    for r in _read_tsv(path):
        out.append(Genome(
            genome_id=r['genome_id'],
            organism=r['organism'],
            domain=r['domain'],
            translation_table=int(r['translation_table']),
            initiation_class=r['initiation_class'],
            verified_starts=r['verified_starts'].strip().lower() == 'yes',
            notes=r.get('notes', ''),
        ))
    ids = [g.genome_id for g in out]
    if len(set(ids)) != len(ids):
        raise ValueError(f'Duplicate genome_id in {path}')
    return out


def load_sources(path: Path = paths.SOURCES) -> list[Source]:
    out = []
    for r in _read_tsv(path):
        if r['role'] not in ROLE_FILES:
            raise ValueError(f'Unknown role {r["role"]!r} in {path}')
        out.append(Source(r['genome_id'], r['role'], r['url'], r['sha256'].strip(), r.get('provenance', '')))
    return out


def genome_files(genome_id: str, sources: list[Source] | None = None) -> GenomeFiles:
    """Paths (in external/) of a genome's files; reference/verified are None if not in sources."""
    if sources is None:
        sources = load_sources()
    roles = {s.role for s in sources if s.genome_id == genome_id}
    if 'genome' not in roles:
        raise KeyError(f'No genome source for {genome_id!r} in {paths.SOURCES}')
    d = paths.external_genome_dir(genome_id)
    return GenomeFiles(
        genome=d / ROLE_FILES['genome'],
        reference=d / ROLE_FILES['reference'] if 'reference' in roles else None,
        verified=d / ROLE_FILES['verified'] if 'verified' in roles else None,
    )


def missing_files(genomes: list[Genome]) -> list[Path]:
    sources = load_sources()
    missing = []
    for g in genomes:
        files = genome_files(g.genome_id, sources)
        for p in (files.genome, files.reference, files.verified):
            if p is not None and not p.exists():
                missing.append(p)
    return missing


def require_downloaded(genomes: list[Genome]) -> None:
    missing = missing_files(genomes)
    if missing:
        listing = '\n  '.join(str(p.relative_to(paths.ROOT)) for p in missing[:10])
        sys.exit(f'Missing downloaded inputs (run `pixi run fetch` first):\n  {listing}')


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def _download(url: str, dest: Path) -> None:
    req = urllib.request.Request(url, headers={'User-Agent': USER_AGENT})
    with urllib.request.urlopen(req, timeout=120) as r, open(dest, 'wb') as out:
        shutil.copyfileobj(r, out)


def fetch_source(src: Source, force: bool = False) -> Path:
    """Download one file into external/, verify its checksum, return its path.

    The checksum is of the bytes as downloaded. ``.gz`` downloads are
    decompressed after verification.
    """
    d = paths.external_genome_dir(src.genome_id)
    d.mkdir(parents=True, exist_ok=True)
    dest = d / ROLE_FILES[src.role]
    stamp = dest.with_name(dest.name + '.sha256')
    if dest.exists() and not force and stamp.exists() and stamp.read_text().split()[0] == src.sha256:
        return dest
    raw = d / (dest.name + '.download')
    print(f'Downloading {src.genome_id}/{src.role} from {src.url}', file=sys.stderr)
    _download(src.url, raw)
    digest = _sha256(raw)
    if not src.sha256:
        print(f'  WARNING: no checksum in {paths.SOURCES.name}; got sha256 {digest} (add it to pin the file)',
              file=sys.stderr)
    elif digest != src.sha256:
        raw.unlink()
        raise RuntimeError(f'Checksum mismatch for {src.url}: expected {src.sha256}, got {digest}')
    if src.url.endswith('.gz'):
        tmp = d / (dest.name + '.tmp')
        with gzip.open(raw, 'rb') as fin, open(tmp, 'wb') as fout:
            shutil.copyfileobj(fin, fout)
        raw.unlink()
        os.replace(tmp, dest)
    else:
        os.replace(raw, dest)
    today = datetime.date.today().isoformat()
    stamp.write_text(f'{digest}\t{src.url}\tretrieved {today}\n')
    return dest


def fetch(genome_ids: list[str] | None = None, force: bool = False) -> None:
    sources = load_sources()
    known = {g.genome_id for g in load_manifest()}
    for s in sources:
        if s.genome_id not in known:
            raise ValueError(f'{s.genome_id!r} is in {paths.SOURCES.name} but not in {paths.MANIFEST.name}')
    if genome_ids:
        unknown = set(genome_ids) - known
        if unknown:
            raise SystemExit(f'Unknown genome ids: {", ".join(sorted(unknown))}')
        sources = [s for s in sources if s.genome_id in genome_ids]
    for s in sources:
        fetch_source(s, force=force)
    print(f'{len(sources)} files present and verified in {paths.EXTERNAL_DIR}', file=sys.stderr)


def check() -> bool:
    """Verify every downloaded file still matches its recorded checksum."""
    ok = True
    for s in load_sources():
        p = paths.external_genome_dir(s.genome_id) / ROLE_FILES[s.role]
        stamp = p.with_name(p.name + '.sha256')
        if not p.exists():
            print(f'MISSING   {p.relative_to(paths.ROOT)}')
            ok = False
        elif not stamp.exists() or stamp.read_text().split()[0] != s.sha256:
            print(f'STALE     {p.relative_to(paths.ROOT)} (source changed; re-fetch)')
            ok = False
        elif not s.url.endswith('.gz') and _sha256(p) != s.sha256:
            print(f'MODIFIED  {p.relative_to(paths.ROOT)}')
            ok = False
        else:
            print(f'ok        {p.relative_to(paths.ROOT)}')
    return ok


def main(argv=None):
    parser = argparse.ArgumentParser(prog='python -m bench.datasets', description=__doc__.split('\n\n')[0])
    sub = parser.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('fetch', help='download missing files into external/')
    p.add_argument('genome_ids', nargs='*')
    p.add_argument('--force', action='store_true', help='re-download even if present')
    sub.add_parser('check', help='verify downloaded files against their checksums')
    sub.add_parser('list', help='list genomes in the manifest')
    args = parser.parse_args(argv)
    if args.cmd == 'fetch':
        fetch(args.genome_ids, force=args.force)
    elif args.cmd == 'check':
        sys.exit(0 if check() else 1)
    elif args.cmd == 'list':
        for g in load_manifest():
            print(f'{g.genome_id}\t{g.translation_table}\t{g.initiation_class}\t{g.organism}')


if __name__ == '__main__':
    main()
