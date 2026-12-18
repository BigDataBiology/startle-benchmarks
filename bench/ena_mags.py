"""MAG collections deposited at ENA, downloaded by study accession.

``STUDIES`` names each collection and its ENA study. For now there is one,
``shdogs``: the Shanghai dog gut MAGs (PRJEB85799, 2,676 MAGs, 7.2 Gbp).

``list`` asks the ENA Portal API for the study's assemblies and writes
``data/<collection>_mags.tsv`` (commit it): one row per MAG, with its own
name (``mag``, ENA's ``assembly_name``), its accessions, and ENA's
completeness, contamination and taxonomy. ENA stores a MAG in one of two
ways, and ``file_id`` names the file accordingly:

- contig-level MAGs as a WGS set (e.g. ``CGBOCL01``), downloaded as gzipped
  FASTA from ENA's FTP server;
- single-contig MAGs as one sequence (e.g. ``OZ562263.1``), downloaded as
  FASTA from the ENA Browser API and gzipped here.

``fetch`` downloads them into ``external/collections/<collection>/mags/
<file_id>.fasta.gz``, one request at a time. With ``--from DIR``, it first
takes ``DIR/<file_id>.fasta.gz`` when that file exists (a copy downloaded
earlier, under the same names), and downloads only the rest. Either way,
each file must be FASTA whose headers name the MAG and whose total length is
ENA's ``base_count`` (unless that is 0, as ENA has it for one dog MAG,
SHD1_1760). ENA publishes no checksums, and the gzip of a
single-sequence MAG is made here, so the first fetch of a MAG pins the
SHA-256 of its *uncompressed* FASTA (and its length in bases) in
``data/<collection>_mag_checksums.tsv`` (commit it); later fetches must
match. Files present that match their pin are skipped, so it can be stopped
and restarted at any time. ``check`` re-hashes every MAG present.

Usage::

    python -m bench.ena_mags list COLLECTION
    python -m bench.ena_mags fetch COLLECTION [--from DIR] [--limit N] [--interval SECONDS] [--dry-run]
    python -m bench.ena_mags check COLLECTION
"""

import argparse
import fcntl
import gzip
import hashlib
import io
import os
import sys
import time
import urllib.parse
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import polars as pl

from . import paths
from .spire import DownloadError, http_get

STUDIES = {
    'shdogs': 'PRJEB85799',   # Shanghai dog gut MAGs
}

PORTAL_URL = 'https://www.ebi.ac.uk/ena/portal/api/search'
WGS_URL = 'https://ftp.ebi.ac.uk/pub/databases/ena/wgs/public/{prefix}/{wgs_set}.fasta.gz'
SEQUENCE_URL = 'https://www.ebi.ac.uk/ena/browser/api/fasta/{accession}'

# Portal API field -> column of data/<collection>_mags.tsv
FIELDS = {
    'assembly_name': 'mag',
    'accession': 'accession',
    'version': 'version',
    'sample_accession': 'sample_accession',
    'assembly_level': 'assembly_level',
    'wgs_set': 'wgs_set',
    'sequence_accession': 'sequence_accession',
    'base_count': 'base_count',
    'completeness_score': 'completeness',
    'contamination_score': 'contamination',
    'scientific_name': 'scientific_name',
    'tax_id': 'tax_id',
}


def _study(collection: str) -> str:
    if collection not in STUDIES:
        sys.exit(f'Unknown collection {collection!r} (known: {", ".join(sorted(STUDIES))})')
    return STUDIES[collection]


def parse_portal(tsv: str) -> pl.DataFrame:
    """The Portal API's assembly table, as the rows of data/<collection>_mags.tsv."""
    df = pl.read_csv(io.StringIO(tsv), separator='\t', infer_schema_length=0)
    missing = set(FIELDS) - set(df.columns)
    if missing:
        raise ValueError(f'ENA answer lacks fields: {", ".join(sorted(missing))}')
    df = df.select(pl.col(f).alias(c) for f, c in FIELDS.items())
    both = df.filter(pl.col('wgs_set').is_not_null() == pl.col('sequence_accession').is_not_null())
    if len(both):
        raise ValueError(f'MAGs with both or neither of WGS set and sequence: {", ".join(both["mag"])}')
    if df['mag'].is_duplicated().any():
        raise ValueError('a MAG name occurs twice')
    return (df.with_columns(pl.coalesce('wgs_set', 'sequence_accession').alias('file_id'),
                            pl.col('base_count').cast(pl.Int64))
              .sort('mag'))


def list_mags(collection: str) -> pl.DataFrame:
    query = urllib.parse.urlencode({
        'result': 'assembly',
        'query': f'study_accession={_study(collection)}',
        'fields': ','.join(FIELDS),
        'format': 'tsv',
        'limit': 0,
    })
    return parse_portal(http_get(f'{PORTAL_URL}?{query}').decode())


def load_mags(collection: str) -> pl.DataFrame:
    return pl.read_csv(paths.ena_mag_table(collection), separator='\t', infer_schema_length=0,
                       schema_overrides={'base_count': pl.Int64})


def url(row: dict) -> str:
    if row['wgs_set']:
        return WGS_URL.format(prefix=row['wgs_set'][:3].lower(), wgs_set=row['wgs_set'])
    return SEQUENCE_URL.format(accession=row['sequence_accession'])


@dataclass(frozen=True)
class Pin:
    sha256: str   # of the uncompressed FASTA
    bp: int


PIN_HEADER = 'file_id\tsha256\tbp\n'


def load_pins(path: Path) -> dict[str, Pin]:
    if not path.exists():
        return {}
    df = pl.read_csv(path, separator='\t', schema={'file_id': pl.String, 'sha256': pl.String, 'bp': pl.Int64})
    if df['file_id'].is_duplicated().any():
        raise ValueError(f'{path}: a MAG is pinned twice')
    return {f: Pin(h, n) for f, h, n in df.iter_rows()}


def write_pins(pins: dict[str, Pin], path: Path) -> None:
    tmp = path.with_name(path.name + '.tmp')
    with open(tmp, 'w') as f:
        f.write(PIN_HEADER)
        for k in sorted(pins):
            f.write(f'{k}\t{pins[k].sha256}\t{pins[k].bp}\n')
    os.replace(tmp, path)


def verify(fasta: bytes, row: dict) -> Pin:
    """Check one MAG's uncompressed FASTA against its row of the MAG table
    (every header is ENA's and names the MAG; total length is base_count,
    when that is not 0);
    ValueError if it does not match."""
    lines = fasta.splitlines()
    if not lines or not lines[0].startswith(b'>ENA|'):
        raise ValueError('does not start with an ENA FASTA header')
    tag = f'isolate {row["mag"]} '.encode()
    bp = 0
    for line in lines:
        if line.startswith(b'>'):
            if tag not in line:
                raise ValueError(f'header does not name {row["mag"]}: {line[:120]!r}')
        else:
            seq = line.strip()
            if seq and not seq.isalpha():
                raise ValueError('non-letter characters in a sequence line')
            bp += len(seq)
    if row['base_count'] and bp != row['base_count']:   # ENA gives 0 for some MAGs (SHD1_1760)
        raise ValueError(f'{bp} bp of sequence, but ENA gives base_count {row["base_count"]}')
    return Pin(hashlib.sha256(fasta).hexdigest(), bp)


def _gunzip(data: bytes) -> bytes:
    try:
        return gzip.decompress(data)
    except (OSError, EOFError) as e:
        raise ValueError(f'not gzip: {e}') from None


def fetch_mags(rows: list[dict], pins: dict[str, Pin], dest: Callable[[str], Path],
               local: Path | None = None, get: Callable[[str], bytes] = http_get,
               interval: float = 0.5, save_pins: Callable[[dict[str, Pin]], None] = lambda p: None,
               save_every: int = 100) -> tuple[int, int, dict[str, str]]:
    """Fetch the MAGs in `rows` whose file is missing or unpinned, from
    `local` when it holds the file, otherwise from ENA. Adds a pin for each
    new MAG, calling `save_pins` every `save_every` MAGs and at the end.
    Returns the numbers copied and downloaded, and the failures (file ID ->
    reason); a failed MAG leaves no file and no pin."""
    todo = [r for r in rows if not (r['file_id'] in pins and dest(r['file_id']).exists())]
    failed: dict[str, str] = {}
    copied = downloaded = 0
    last = None
    for i, r in enumerate(todo):
        f = r['file_id']
        source = local / f'{f}.fasta.gz' if local is not None else None
        try:
            if source is not None and source.exists():
                gz = source.read_bytes()
                fasta = _gunzip(gz)
            else:
                if last is not None:
                    time.sleep(max(0.0, interval - (time.monotonic() - last)))
                last = time.monotonic()
                data = get(url(r))
                if r['wgs_set']:
                    gz, fasta = data, _gunzip(data)
                else:
                    gz, fasta = gzip.compress(data, mtime=0), data
                source = None
            pin = verify(fasta, r)
        except (DownloadError, ValueError) as e:
            failed[f] = f'{source or url(r)}: {e}'
            continue
        if f in pins and pins[f] != pin:
            failed[f] = f'checksum mismatch: pinned {pins[f].sha256}, got {pin.sha256}'
            continue
        out = dest(f)
        out.parent.mkdir(parents=True, exist_ok=True)
        tmp = out.with_name(out.name + '.download')
        tmp.write_bytes(gz)
        os.replace(tmp, out)
        pins[f] = pin
        if source is None:
            downloaded += 1
        else:
            copied += 1
        if (copied + downloaded) % save_every == 0:
            save_pins(pins)
            print(f'  {i + 1}/{len(todo)} ({copied} copied, {downloaded} downloaded, {len(failed)} failed)',
                  file=sys.stderr)
    save_pins(pins)
    return copied, downloaded, failed


def fetch(collection: str, local: Path | None = None, limit: int | None = None,
          interval: float = 0.5, dry_run: bool = False) -> bool:
    _study(collection)
    rows = load_mags(collection).to_dicts()
    if limit is not None:
        rows = rows[:limit]
    dest = lambda f: paths.ena_mag(collection, f)   # noqa: E731
    pins_path = paths.ena_mag_checksums(collection)
    lock_path = paths.external_collection_dir(collection) / 'mags.lock'
    lock_path.parent.mkdir(parents=True, exist_ok=True)
    with open(lock_path, 'w') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            sys.exit(f'Another `fetch` is running ({lock_path} is locked)')
        pins = load_pins(pins_path)
        missing = [r['file_id'] for r in rows if not (r['file_id'] in pins and dest(r['file_id']).exists())]
        n_local = sum((local / f'{f}.fasta.gz').exists() for f in missing) if local is not None else 0
        print(f'{len(rows)} MAGs listed, {len(missing)} to fetch: {n_local} from {local}, '
              f'{len(missing) - n_local} from ENA', file=sys.stderr)
        if dry_run or not missing:
            return True
        copied, downloaded, failed = fetch_mags(rows, pins, dest, local=local, interval=interval,
                                                save_pins=lambda p: write_pins(p, pins_path))
    print(f'{copied} MAGs copied and {downloaded} downloaded into {dest("x").parent}', file=sys.stderr)
    for f, why in sorted(failed.items()):
        print(f'FAILED    {f}: {why}', file=sys.stderr)
    return not failed


def check(collection: str) -> bool:
    """Re-hash every MAG present against its pin."""
    pins = load_pins(paths.ena_mag_checksums(collection))
    ok, counts = True, {'ok': 0, 'missing': 0}
    for f in load_mags(collection)['file_id']:
        p = paths.ena_mag(collection, f)
        if not p.exists():
            counts['missing'] += 1
            continue
        try:
            digest = hashlib.sha256(_gunzip(p.read_bytes())).hexdigest()
        except ValueError:
            digest = None
        if f not in pins:
            print(f'UNPINNED  {p.relative_to(paths.ROOT)}')
            ok = False
        elif digest != pins[f].sha256:
            print(f'MODIFIED  {p.relative_to(paths.ROOT)}')
            ok = False
        else:
            counts['ok'] += 1
    print(f'{counts["ok"]} MAGs verified, {counts["missing"]} not downloaded', file=sys.stderr)
    return ok


def main(argv=None):
    parser = argparse.ArgumentParser(prog='python -m bench.ena_mags', description=__doc__.split('\n\n')[0])
    sub = parser.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('list', help="write data/<collection>_mags.tsv from ENA's metadata (downloads no MAG)")
    p.add_argument('collection', choices=sorted(STUDIES))
    p = sub.add_parser('fetch', help='download the MAGs into external/ and pin their checksums')
    p.add_argument('collection', choices=sorted(STUDIES))
    p.add_argument('--from', dest='local', type=Path, help='take <file_id>.fasta.gz from this directory when there')
    p.add_argument('--limit', type=int, help='only the first N MAGs (by name)')
    p.add_argument('--interval', type=float, default=0.5, help='minimum seconds between requests')
    p.add_argument('--dry-run', action='store_true', help='only count what would be fetched')
    p = sub.add_parser('check', help='verify the MAGs present against their pinned checksums')
    p.add_argument('collection', choices=sorted(STUDIES))
    args = parser.parse_args(argv)
    if args.cmd == 'fetch':
        sys.exit(0 if fetch(args.collection, args.local, args.limit, args.interval, args.dry_run) else 1)
    if args.cmd == 'check':
        sys.exit(0 if check(args.collection) else 1)
    df = list_mags(args.collection)
    out = paths.ena_mag_table(args.collection)
    df.write_csv(out, separator='\t', null_value='')
    print(f'Wrote {len(df)} MAGs ({df["base_count"].sum() / 1e9:.2f} Gbp) to {out}', file=sys.stderr)


if __name__ == '__main__':
    main()
