"""Genome manifest and downloads.

``data/manifest.tsv`` lists the genomes; ``data/sources.tsv`` pins, for each
genome, the URL and SHA-256 of every file to download. ``fetch`` downloads
them into ``external/genomes/<genome_id>/`` and verifies the checksums.

``data/collection_sources.tsv`` pins the metadata tables of genome
collections (MAG catalogues such as SPIRE), kept as downloaded (still
compressed) in ``external/collections/<collection>/<file>``.

``data/tool_sources.tsv`` does the same for data that gene callers need
(e.g. Balrog's model weights): each entry is a ``.zip`` archive, unpacked into
``external/tools/<tool>/`` (its single top-level directory renamed ``repo``).

A URL of the form ``<archive>.zip#<member>`` names one file inside a zip
archive. A URL of the form ``<url>#extract=<name>`` downloads the raw file and
converts it to GFF3 using a registered extractor in ``bench.extractors``. In
both cases the checksum is that of the downloaded file, which is cached once in
``external/archives/``.

Downloading is deliberately *not* a Jug task: ``external/`` is a cache of
outside data, filled by an explicit step (``pixi run fetch``), and the Jug
graph only reads it (hashed by content, ``graph._input``, so a re-download
that changes a file invalidates the downstream tasks).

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
import tarfile
import urllib.request
import zipfile
from dataclasses import dataclass
from pathlib import Path

from . import extractors, paths

# File name in external/genomes/<id>/ for each role in sources.tsv.
ROLE_FILES = {
    'genome': 'genome.fna',        # FASTA, all replicons/contigs
    'reference': 'reference.gff',  # RefSeq-like annotation: used for 3' ends only
    'verified': 'verified.gff',    # experimentally verified starts
    'silver': 'silver.gff',        # computationally inferred starts (StartLink+); reported separately
}

USER_AGENT = 'startle-benchmarks/0.1 (gene-caller benchmark)'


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
    silver: Path | None = None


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
    """Paths (in external/) of a genome's files; optional roles are None if not in sources."""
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
        silver=d / ROLE_FILES['silver'] if 'silver' in roles else None,
    )


def missing_files(genomes: list[Genome]) -> list[Path]:
    sources = load_sources()
    missing = []
    for g in genomes:
        files = genome_files(g.genome_id, sources)
        for p in (files.genome, files.reference, files.verified, files.silver):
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


def split_extractor_url(url: str) -> tuple[str, str | None]:
    """``'a.xlsx#extract=foo'`` -> ``('a.xlsx', 'foo')``; other URLs -> ``(url, None)``."""
    base, sep, frag = url.partition('#extract=')
    if not sep:
        return url, None
    if not frag or frag not in extractors.EXTRACTORS:
        raise ValueError(f'Unknown or empty extractor in URL: {url!r}')
    return base, frag


def split_archive_url(url: str) -> tuple[str, str | None]:
    """``'a.zip#dir/f.gff'`` -> ``('a.zip', 'dir/f.gff')``; plain URLs -> ``(url, None)``."""
    base, sep, member = url.partition('#')
    if not sep:
        return url, None
    if not base.endswith('.zip') or not member:
        raise ValueError(f'Archive URLs must look like <archive>.zip#<member>: {url!r}')
    return base, member


def _fetch_archive(url: str, sha256: str, force: bool) -> Path:
    """Download a zip archive into external/archives/ (once), verify it, return its path."""
    dest = paths.EXTERNAL_DIR / 'archives' / f'{sha256[:16]}-{url.rsplit("/", 1)[-1]}'
    if dest.exists() and not force and _sha256(dest) == sha256:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    raw = dest.with_name(dest.name + '.download')
    print(f'Downloading archive {url}', file=sys.stderr)
    _download(url, raw)
    digest = _sha256(raw)
    if digest != sha256:
        raw.unlink()
        raise RuntimeError(f'Checksum mismatch for {url}: expected {sha256}, got {digest}')
    os.replace(raw, dest)
    return dest


def fetch_source(src: Source, force: bool = False) -> Path:
    """Download one file into external/, verify its checksum, return its path.

    The checksum is of the bytes as downloaded (for an archive member, of the
    whole archive). ``.gz`` downloads are decompressed after verification.
    """
    d = paths.external_genome_dir(src.genome_id)
    d.mkdir(parents=True, exist_ok=True)
    dest = d / ROLE_FILES[src.role]
    stamp = dest.with_name(dest.name + '.sha256')
    if dest.exists() and not force and stamp.exists() and stamp.read_text().split()[0] == src.sha256:
        return dest
    ext_base, extractor = split_extractor_url(src.url)
    if extractor is not None:
        if not src.sha256:
            raise RuntimeError(f'Extractor source {src.url} must be pinned by checksum')
        raw_cached = _fetch_archive(ext_base, src.sha256, force)
        tmp = d / (dest.name + '.tmp')
        extractors.run(extractor, raw_cached, tmp)
        os.replace(tmp, dest)
        digest = src.sha256
    else:
        base, member = split_archive_url(src.url)
        if member is not None:
            if not src.sha256:
                raise RuntimeError(f'Archive source {src.url} must be pinned by checksum')
            archive = _fetch_archive(base, src.sha256, force)
            tmp = d / (dest.name + '.tmp')
            with zipfile.ZipFile(archive) as z, z.open(member) as fin, open(tmp, 'wb') as fout:
                shutil.copyfileobj(fin, fout)
            os.replace(tmp, dest)
            digest = src.sha256
        else:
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


TOOL_ARCHIVES = ('.zip', '.tar.gz')


@dataclass(frozen=True)
class ToolSource:
    tool: str
    url: str
    sha256: str
    provenance: str


def load_tool_sources(path: Path = paths.TOOL_SOURCES) -> list[ToolSource]:
    out = [ToolSource(r['tool'], r['url'], r['sha256'].strip(), r.get('provenance', ''))
           for r in _read_tsv(path)]
    for s in out:
        if not s.url.endswith(TOOL_ARCHIVES):
            raise ValueError(f'{s.tool}: only .zip and .tar.gz tool sources are supported ({s.url})')
    return out


def tool_source(tool: str) -> ToolSource:
    for s in load_tool_sources():
        if s.tool == tool:
            return s
    raise KeyError(f'No tool source {tool!r} in {paths.TOOL_SOURCES}')


def tool_repo(tool: str) -> Path:
    """Unpacked archive of a tool source, in external/; exits if not fetched."""
    src = tool_source(tool)
    repo = paths.external_tool_dir(tool) / 'repo'
    stamp = paths.external_tool_dir(tool) / 'repo.sha256'
    if not repo.is_dir() or not stamp.exists() or stamp.read_text().split()[0] != src.sha256:
        sys.exit(f'{repo.relative_to(paths.ROOT)} missing or stale: run `pixi run fetch`')
    return repo


def _unpack_tool_archive(raw: Path, dest: Path, url: str) -> Path:
    """Unpack a .zip or .tar.gz into ``dest``; return the tool's directory:
    the archive's top-level directory if it holds only that, else ``dest``."""
    def check(names):
        for n in names:   # refuse absolute paths and '..'
            if n.startswith('/') or '..' in Path(n).parts:
                raise RuntimeError(f'{url}: unsafe path in archive: {n!r}')
        return {n.split('/', 1)[0] for n in names}
    if raw.name.endswith('.zip'):
        with zipfile.ZipFile(raw) as z:
            tops = check(z.namelist())
            z.extractall(dest)
    else:
        with tarfile.open(raw, 'r:gz') as t:
            tops = check([m.name.removeprefix('./') for m in t.getmembers() if m.name not in ('.', './')])
            t.extractall(dest, filter='data')
    if len(tops) == 1 and (dest / next(iter(tops))).is_dir():
        return dest / tops.pop()
    return dest


def fetch_tool(src: ToolSource, force: bool = False) -> Path:
    d = paths.external_tool_dir(src.tool)
    repo = d / 'repo'
    stamp = d / 'repo.sha256'
    if repo.is_dir() and not force and stamp.exists() and stamp.read_text().split()[0] == src.sha256:
        return repo
    d.mkdir(parents=True, exist_ok=True)
    raw = d / ('download.zip' if src.url.endswith('.zip') else 'download.tar.gz')
    # A complete earlier download (e.g. one whose unpacking failed) is reused.
    if not (src.sha256 and raw.exists() and _sha256(raw) == src.sha256):
        print(f'Downloading tool data {src.tool} from {src.url}', file=sys.stderr)
        _download(src.url, raw)
    digest = _sha256(raw)
    if not src.sha256:
        print(f'  WARNING: no checksum in {paths.TOOL_SOURCES.name}; got sha256 {digest} (add it to pin the file)',
              file=sys.stderr)
    elif digest != src.sha256:
        raw.unlink()
        raise RuntimeError(f'Checksum mismatch for {src.url}: expected {src.sha256}, got {digest}')
    tmp = d / 'unpack.tmp'
    shutil.rmtree(tmp, ignore_errors=True)
    root = _unpack_tool_archive(raw, tmp, src.url)
    shutil.rmtree(repo, ignore_errors=True)
    os.replace(root, repo)
    shutil.rmtree(tmp, ignore_errors=True)
    raw.unlink()
    stamp.write_text(f'{digest}\t{src.url}\tretrieved {datetime.date.today().isoformat()}\n')
    return repo


@dataclass(frozen=True)
class CollectionSource:
    collection: str
    file: str
    url: str
    sha256: str
    provenance: str


def load_collection_sources(path: Path = paths.COLLECTION_SOURCES) -> list[CollectionSource]:
    out = [CollectionSource(r['collection'], r['file'], r['url'], r['sha256'].strip(), r.get('provenance', ''))
           for r in _read_tsv(path)]
    for s in out:
        if '/' in s.file or s.file.startswith('.'):
            raise ValueError(f'{s.collection}: file must be a plain name, not {s.file!r}')
    return out


def _collection_path(src: CollectionSource) -> Path:
    return paths.external_collection_dir(src.collection) / src.file


def collection_file(collection: str, file: str) -> Path:
    """Path of a fetched collection file, in external/; exits if not fetched."""
    for s in load_collection_sources():
        if (s.collection, s.file) == (collection, file):
            p = _collection_path(s)
            stamp = p.with_name(p.name + '.sha256')
            if not p.exists() or not stamp.exists() or stamp.read_text().split()[0] != s.sha256:
                sys.exit(f'{p.relative_to(paths.ROOT)} missing or stale: run `pixi run fetch`')
            return p
    raise KeyError(f'No collection source {collection}/{file} in {paths.COLLECTION_SOURCES}')


def fetch_collection_file(src: CollectionSource, force: bool = False) -> Path:
    """Download one collection file as is (no decompression) and verify it. A
    file already present without a stamp is hashed and kept if it matches."""
    dest = _collection_path(src)
    stamp = dest.with_name(dest.name + '.sha256')
    if dest.exists() and not force:
        if stamp.exists() and stamp.read_text().split()[0] == src.sha256:
            return dest
        if not stamp.exists() and _sha256(dest) == src.sha256:
            stamp.write_text(f'{src.sha256}\t{src.url}\tverified {datetime.date.today().isoformat()}\n')
            return dest
    if not src.sha256:
        raise RuntimeError(f'Collection source {src.url} must be pinned by checksum')
    dest.parent.mkdir(parents=True, exist_ok=True)
    raw = dest.with_name(dest.name + '.download')
    print(f'Downloading {src.collection}/{src.file} from {src.url}', file=sys.stderr)
    _download(src.url, raw)
    digest = _sha256(raw)
    if digest != src.sha256:
        raw.unlink()
        raise RuntimeError(f'Checksum mismatch for {src.url}: expected {src.sha256}, got {digest}')
    os.replace(raw, dest)
    stamp.write_text(f'{digest}\t{src.url}\tretrieved {datetime.date.today().isoformat()}\n')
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
    if not genome_ids:
        tools = load_tool_sources()
        for t in tools:
            fetch_tool(t, force=force)
        print(f'{len(tools)} tool archives present and verified in {paths.EXTERNAL_DIR / "tools"}',
              file=sys.stderr)
        colls = load_collection_sources()
        for c in colls:
            fetch_collection_file(c, force=force)
        print(f'{len(colls)} collection files present and verified in {paths.EXTERNAL_DIR / "collections"}',
              file=sys.stderr)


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
        elif not s.url.endswith('.gz') and '#' not in s.url and _sha256(p) != s.sha256:
            print(f'MODIFIED  {p.relative_to(paths.ROOT)}')
            ok = False
        else:
            print(f'ok        {p.relative_to(paths.ROOT)}')
    for t in load_tool_sources():
        repo = paths.external_tool_dir(t.tool) / 'repo'
        stamp = repo.with_name('repo.sha256')
        if not repo.is_dir():
            print(f'MISSING   {repo.relative_to(paths.ROOT)}')
            ok = False
        elif not stamp.exists() or stamp.read_text().split()[0] != t.sha256:
            print(f'STALE     {repo.relative_to(paths.ROOT)} (source changed; re-fetch)')
            ok = False
        else:   # unpacked archives are not re-hashed
            print(f'ok        {repo.relative_to(paths.ROOT)}')
    for c in load_collection_sources():
        p = _collection_path(c)
        stamp = p.with_name(p.name + '.sha256')
        if not p.exists():
            print(f'MISSING   {p.relative_to(paths.ROOT)}')
            ok = False
        elif not stamp.exists() or stamp.read_text().split()[0] != c.sha256:
            print(f'STALE     {p.relative_to(paths.ROOT)} (source changed; re-fetch)')
            ok = False
        elif _sha256(p) != c.sha256:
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
