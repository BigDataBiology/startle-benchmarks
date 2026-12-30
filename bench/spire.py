"""Selection of SPIRE MAGs for the scale panels and the test of translation
table detection (``DATASETS.md``, "SPIRE MAGs").

SPIRE (Schmidt et al., *Nucleic Acids Res.* 2024) lists 1,158,553 medium or
better quality MAGs with CheckM2 quality, CheckM2's translation table (11 or
4, by the coding-density rule) and GTDB-Tk taxonomy. The selection is the
union of these sets; a MAG can be in several:

- ``C``: ``--n-random`` MAGs drawn uniformly (panel C: what users see);
- ``D``: ``--n-species`` species clusters drawn uniformly, one random member
  of each (panel D: across the tree, at the quality there is);
- ``D_HQ``: as many species clusters, drawn in the same order but only among
  those with a high-quality member (CheckM2 completeness ≥ 90% and
  contamination < 5%, as in the report's quality tiers), and the best member
  of each: the highest completeness − 5 × contamination (the usual quality
  score), then the fewest contigs (panel D-HQ: across the tree, on the best
  genome of each species; the clusters of D that have a high-quality member
  are in it too);
- ``alt_code``: every MAG in a lineage that ``data/spire_lineages.tsv``
  marks ``alt_code`` (a code other than 11 in the literature);
- ``checkm2_4_elsewhere``: every other MAG for which CheckM2 chose table 4
  (likely mistakes of the rule);
- ``near``: up to ``--near-per-taxon`` MAGs from each lineage marked ``near``
  (related lineages, or small reduced genomes, that use table 11: the hard
  negatives).

The 85 MAGs whose metadata row is empty (no size, quality or table) are
never selected. Draws are by a hash of the seed and the genome ID, not a random-number
generator, so the selection depends only on the metadata and the seed.
``select`` writes ``data/spire_selection.tsv`` and prints a summary; it does
not download any MAG.

``fetch`` downloads the selected MAGs (gzipped FASTA, kept as downloaded) into
``external/collections/spire/mags/``, one request at a time and at most one
every ``--interval`` seconds. Each file must decompress to FASTA whose total
length is SPIRE's ``genome_size``. SPIRE publishes no checksums, so the first
download of a MAG records its SHA-256 and size in
``data/spire_mag_checksums.tsv`` (commit it), and later downloads must match.
It can be stopped and restarted at any time; files present with the recorded
size are skipped. ``check`` re-hashes every downloaded MAG.

Usage::

    python -m bench.spire select [--n-random N] [--n-species N] [--near-per-taxon N] [--seed S]
    python -m bench.spire fetch [--panel P ...] [--limit N] [--interval SECONDS] [--dry-run]
    python -m bench.spire check
"""

import argparse
import fcntl
import gzip
import hashlib
import os
import sys
import time
import urllib.error
import urllib.request
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import polars as pl

from . import datasets, paths

GENOME_METADATA = 'spire_v1_genome_metadata.tsv.gz'
# One MAG as gzipped FASTA (`<genome_id>.fa.gz`), as linked from SPIRE's sample
# pages. SPIRE publishes no checksums for these.
MAG_URL = 'https://spire.embl.de/download_file/{genome_id}'
RANKS = ('domain', 'phylum', 'class', 'order', 'family', 'genus', 'species')
ROLES = ('alt_code', 'near')
PANELS = ('C', 'D', 'D_HQ', 'alt_code', 'checkm2_4_elsewhere', 'near')
# High quality (MIMAG's thresholds, on CheckM2's estimates alone).
HQ_COMPLETENESS = 90
HQ_CONTAMINATION = 5
DEFAULT_SEED = 'spire-v1'
N_RANDOM = 10_000
N_SPECIES = 10_000
NEAR_PER_TAXON = 300

COLUMNS = ['genome_id', 'spire_cluster', 'genome_size', 'n_contigs', 'translation_table', 'completeness',
           'contamination', *RANKS]


def load_genomes(path: Path | None = None) -> pl.DataFrame:
    if path is None:
        path = datasets.collection_file('spire', GENOME_METADATA)
    df = pl.read_csv(path, separator='\t', columns=COLUMNS, infer_schema_length=None, null_values=[''])
    return df.with_columns(pl.col('translation_table').cast(pl.Int64))


def load_lineages(path: Path = paths.SPIRE_LINEAGES) -> pl.DataFrame:
    df = pl.read_csv(path, separator='\t', comment_prefix='#')
    bad = df.filter(~pl.col('rank').is_in(RANKS) | ~pl.col('role').is_in(ROLES))
    if bad.height:
        raise ValueError(f'{path}: unknown rank or role in\n{bad}')
    if df.select('rank', 'taxon').is_duplicated().any():
        raise ValueError(f'{path}: a lineage is listed twice')
    return df


def draw_order(ids: pl.Series, seed: str) -> pl.Series:
    """A key per ID: sorting by it gives a uniformly random order fixed by `seed`."""
    return ids.map_elements(lambda i: hashlib.sha256(f'{seed}\t{i}'.encode()).hexdigest(), return_dtype=pl.String)


def select(genomes: pl.DataFrame, lineages: pl.DataFrame, n_random: int, n_species: int,
           near_per_taxon: int, seed: str) -> pl.DataFrame:
    """One row per selected MAG: ``genome_id``, ``spire_cluster``, ``panels``
    (comma-separated, in the order above), ``expected_table`` (from an
    ``alt_code`` lineage; null otherwise) and ``checkm2_table``."""
    genomes = genomes.filter(pl.col('genome_size').is_not_null())
    g = genomes.with_columns(draw_order(genomes['genome_id'], seed).alias('_key'))
    clusters = g.select('spire_cluster').unique()
    clusters = clusters.with_columns(draw_order(clusters['spire_cluster'], seed + '/clusters').alias('_ckey'))
    members = {}

    members['C'] = g.sort('_key').head(n_random)['genome_id']
    chosen = clusters.sort('_ckey').head(n_species).select('spire_cluster')
    members['D'] = (g.join(chosen, on='spire_cluster').sort('_key')
                    .group_by('spire_cluster', maintain_order=True).first()['genome_id'])
    hq = g.filter((pl.col('completeness') >= HQ_COMPLETENESS) & (pl.col('contamination') < HQ_CONTAMINATION))
    chosen_hq = clusters.join(hq.select('spire_cluster').unique(), on='spire_cluster').sort('_ckey').head(n_species)
    members['D_HQ'] = (hq.join(chosen_hq.select('spire_cluster'), on='spire_cluster')
                       .with_columns((pl.col('completeness') - 5 * pl.col('contamination')).alias('_score'))
                       .sort(['_score', 'n_contigs', '_key'], descending=[True, False, False])
                       .group_by('spire_cluster', maintain_order=True).first()['genome_id'])

    expected = pl.lit(None, dtype=pl.Int64)
    in_alt = pl.lit(False)
    for row in lineages.filter(pl.col('role') == 'alt_code').iter_rows(named=True):
        m = pl.col(row['rank']).fill_null('') == row['taxon']
        in_alt = in_alt | m
        expected = pl.when(m).then(pl.lit(row['expected_table'])).otherwise(expected)
    g = g.with_columns(in_alt.alias('_alt'), expected.alias('expected_table'))
    members['alt_code'] = g.filter('_alt')['genome_id']
    members['checkm2_4_elsewhere'] = g.filter(~pl.col('_alt') & (pl.col('translation_table') == 4))['genome_id']
    near = []
    for row in lineages.filter(pl.col('role') == 'near').iter_rows(named=True):
        m = (pl.col(row['rank']).fill_null('') == row['taxon']) & ~pl.col('_alt')
        near.append(g.filter(m).sort('_key').head(near_per_taxon)['genome_id'])
    members['near'] = pl.concat(near) if near else pl.Series('genome_id', [], dtype=pl.String)

    tags = pl.concat([pl.DataFrame({'genome_id': ids.cast(pl.String)}).with_columns(pl.lit(name).alias('panel'))
                      for name, ids in members.items()])
    assert tuple(members) == PANELS
    order = {name: i for i, name in enumerate(PANELS)}
    tags = (tags.unique().with_columns(pl.col('panel').replace_strict(order).alias('_o'))
            .sort('genome_id', '_o').group_by('genome_id', maintain_order=True)
            .agg(pl.col('panel').str.join(',').alias('panels')))
    return (tags.join(g, on='genome_id', how='left')
            .select('genome_id', 'spire_cluster', 'panels', 'expected_table',
                    pl.col('translation_table').alias('checkm2_table'))
            .sort('genome_id'))


def summary(sel: pl.DataFrame, genomes: pl.DataFrame) -> pl.DataFrame:
    """Per panel: MAGs, species clusters, CheckM2's table calls and the
    download size; plus a row for the union."""
    s = sel.join(genomes.select('genome_id', 'genome_size'), on='genome_id', how='left')
    per = s.with_columns(pl.col('panels').str.split(',')).explode('panels').rename({'panels': 'panel'})
    union = s.with_columns(pl.lit('all (union)').alias('panel')).drop('panels')
    rows = pl.concat([per, union.select(per.columns)])
    order = {name: i for i, name in enumerate([*PANELS, 'all (union)'])}
    return (rows.sort(pl.col('panel').replace_strict(order), maintain_order=True)
            .group_by('panel', maintain_order=True)
            .agg(pl.len().alias('mags'), pl.col('spire_cluster').n_unique().alias('clusters'),
                 (pl.col('checkm2_table') == 4).sum().alias('checkm2_4'),
                 pl.col('expected_table').is_not_null().sum().alias('with_expected'),
                 (pl.col('genome_size').sum() / 1e9).round(2).alias('Gbp')))


@dataclass(frozen=True)
class Pin:
    sha256: str
    size: int   # bytes of the .fa.gz


PIN_HEADER = 'genome_id\tsha256\tbytes\n'


def load_pins(path: Path = paths.SPIRE_MAG_CHECKSUMS) -> dict[str, Pin]:
    if not path.exists():
        return {}
    df = pl.read_csv(path, separator='\t', schema={'genome_id': pl.String, 'sha256': pl.String, 'bytes': pl.Int64})
    if df['genome_id'].is_duplicated().any():
        raise ValueError(f'{path}: a genome is pinned twice')
    return {g: Pin(h, n) for g, h, n in df.iter_rows()}


def write_pins(pins: dict[str, Pin], path: Path = paths.SPIRE_MAG_CHECKSUMS) -> None:
    tmp = path.with_name(path.name + '.tmp')
    with open(tmp, 'w') as f:
        f.write(PIN_HEADER)
        for g in sorted(pins):
            f.write(f'{g}\t{pins[g].sha256}\t{pins[g].size}\n')
    os.replace(tmp, path)


def fasta_length(gz: bytes) -> int:
    """Total sequence length of gzipped FASTA; ValueError if it is not FASTA."""
    try:
        text = gzip.decompress(gz)
    except (OSError, EOFError) as e:
        raise ValueError(f'not gzip: {e}') from None
    lines = text.splitlines()
    if not lines or not lines[0].startswith(b'>'):
        raise ValueError('does not start with a FASTA header')
    n = 0
    for line in lines:
        if not line.startswith(b'>'):
            seq = line.strip()
            if seq and not seq.isalpha():
                raise ValueError('non-letter characters in a sequence line')
            n += len(seq)
    return n


class DownloadError(Exception):
    pass


def http_get(url: str, retries: int = 4, backoff: float = 30.0) -> bytes:
    """GET with retries on 429, 5xx and network errors (honouring Retry-After)."""
    req = urllib.request.Request(url, headers={'User-Agent': datasets.USER_AGENT})
    for attempt in range(retries + 1):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code != 429 and e.code < 500:
                raise DownloadError(f'HTTP {e.code}') from None
            wait = float(e.headers.get('Retry-After') or backoff * 2 ** attempt)
            err = f'HTTP {e.code}'
        except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
            wait, err = backoff * 2 ** attempt, str(e)
        if attempt < retries:
            print(f'  {url}: {err}; retrying in {wait:.0f} s', file=sys.stderr)
            time.sleep(wait)
    raise DownloadError(f'{err} after {retries + 1} attempts')


def fetch_mags(wanted: dict[str, int], pins: dict[str, Pin], dest: Callable[[str], Path],
               get: Callable[[str], bytes] = http_get, interval: float = 0.5,
               save_pins: Callable[[dict[str, Pin]], None] = lambda p: None,
               save_every: int = 100) -> tuple[int, dict[str, str]]:
    """Download the MAGs in `wanted` (genome ID -> expected sequence length)
    that are missing, or present but not of their pinned size. Adds a pin for
    each new MAG to `pins`, calling `save_pins` every `save_every` downloads
    and at the end. Returns the number downloaded and the failures (ID ->
    reason); a failed MAG leaves no file and no pin."""
    todo = [g for g in sorted(wanted) if not (g in pins and dest(g).exists() and dest(g).stat().st_size == pins[g].size)]
    failed: dict[str, str] = {}
    done = 0
    t0 = last = time.monotonic()
    for i, g in enumerate(todo):
        if i:
            time.sleep(max(0.0, interval - (time.monotonic() - last)))
        last = time.monotonic()
        try:
            data = get(MAG_URL.format(genome_id=g))
        except DownloadError as e:
            failed[g] = str(e)
            continue
        digest = hashlib.sha256(data).hexdigest()
        if g in pins and (pins[g].sha256 != digest or pins[g].size != len(data)):
            failed[g] = f'checksum mismatch: pinned {pins[g].sha256}, got {digest}'
            continue
        try:
            n = fasta_length(data)
        except ValueError as e:
            failed[g] = str(e)
            continue
        if n != wanted[g]:
            failed[g] = f'{n} bp of sequence, but SPIRE gives genome_size {wanted[g]}'
            continue
        out = dest(g)
        out.parent.mkdir(parents=True, exist_ok=True)
        tmp = out.with_name(out.name + '.download')
        tmp.write_bytes(data)
        os.replace(tmp, out)
        pins[g] = Pin(digest, len(data))
        done += 1
        if done % save_every == 0:
            save_pins(pins)
            rate = (i + 1) / (time.monotonic() - t0)
            print(f'  {i + 1}/{len(todo)} ({len(failed)} failed); {rate:.2f} files/s, '
                  f'about {(len(todo) - i - 1) / rate / 3600:.1f} h left', file=sys.stderr)
    save_pins(pins)
    return done, failed


def _wanted(panels: list[str] | None, limit: int | None) -> dict[str, int]:
    sel = pl.read_csv(paths.SPIRE_SELECTION, separator='\t', columns=['genome_id', 'panels'])
    if panels:
        unknown = set(panels) - set(PANELS)
        if unknown:
            sys.exit(f'Unknown panels: {", ".join(sorted(unknown))} (known: {", ".join(PANELS)})')
        sel = sel.filter(pl.col('panels').str.split(',').list.eval(pl.element().is_in(panels)).list.any())
    if limit is not None:
        sel = sel.head(limit)
    sizes = load_genomes().select('genome_id', pl.col('genome_size').cast(pl.Int64))
    sel = sel.join(sizes, on='genome_id', how='left')
    if sel['genome_size'].null_count():
        raise ValueError('selected MAGs missing from the SPIRE metadata: re-run `select`')
    return dict(zip(sel['genome_id'], sel['genome_size']))


def fetch(panels: list[str] | None = None, limit: int | None = None, interval: float = 0.5,
          dry_run: bool = False) -> bool:
    wanted = _wanted(panels, limit)
    lock_path = paths.external_collection_dir('spire') / 'mags.lock'
    lock_path.parent.mkdir(parents=True, exist_ok=True)
    with open(lock_path, 'w') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            sys.exit(f'Another `fetch` is running ({lock_path} is locked)')
        pins = load_pins()
        missing = [g for g in wanted
                   if not (g in pins and paths.spire_mag(g).exists()
                           and paths.spire_mag(g).stat().st_size == pins[g].size)]
        print(f'{len(wanted)} MAGs selected, {len(missing)} to download '
              f'(at most one request every {interval} s: at least {len(missing) * interval / 3600:.1f} h)',
              file=sys.stderr)
        if dry_run or not missing:
            return True
        done, failed = fetch_mags(wanted, pins, paths.spire_mag, interval=interval, save_pins=write_pins)
    print(f'Downloaded {done} MAGs into {paths.spire_mag("x").parent}', file=sys.stderr)
    for g, why in sorted(failed.items()):
        print(f'FAILED    {g}: {why}', file=sys.stderr)
    return not failed


def check() -> bool:
    """Re-hash every selected MAG that is downloaded, against its pin."""
    sel = pl.read_csv(paths.SPIRE_SELECTION, separator='\t', columns=['genome_id'])['genome_id']
    pins = load_pins()
    ok, counts = True, {'ok': 0, 'missing': 0}
    for g in sel:
        p = paths.spire_mag(g)
        if not p.exists():
            counts['missing'] += 1
        elif g not in pins:
            print(f'UNPINNED  {p.relative_to(paths.ROOT)}')
            ok = False
        elif datasets._sha256(p) != pins[g].sha256:
            print(f'MODIFIED  {p.relative_to(paths.ROOT)}')
            ok = False
        else:
            counts['ok'] += 1
    print(f'{counts["ok"]} MAGs verified, {counts["missing"]} not downloaded', file=sys.stderr)
    return ok


def main(argv=None):
    parser = argparse.ArgumentParser(prog='python -m bench.spire', description=__doc__.split('\n\n')[0])
    sub = parser.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('select', help=f'write {paths.SPIRE_SELECTION.relative_to(paths.ROOT)} (downloads nothing)')
    p.add_argument('--n-random', type=int, default=N_RANDOM)
    p.add_argument('--n-species', type=int, default=N_SPECIES)
    p.add_argument('--near-per-taxon', type=int, default=NEAR_PER_TAXON)
    p.add_argument('--seed', default=DEFAULT_SEED)
    p.add_argument('--output', type=Path, default=paths.SPIRE_SELECTION)
    p = sub.add_parser('fetch', help='download the selected MAGs into external/ and pin their checksums')
    p.add_argument('--panel', action='append', choices=PANELS, help='only MAGs in this panel (repeatable)')
    p.add_argument('--limit', type=int, help='only the first N selected MAGs (by genome ID)')
    p.add_argument('--interval', type=float, default=0.5, help='minimum seconds between requests')
    p.add_argument('--dry-run', action='store_true', help='only count what would be downloaded')
    sub.add_parser('check', help='verify downloaded MAGs against their pinned checksums')
    args = parser.parse_args(argv)
    if args.cmd == 'fetch':
        sys.exit(0 if fetch(args.panel, args.limit, args.interval, args.dry_run) else 1)
    if args.cmd == 'check':
        sys.exit(0 if check() else 1)
    genomes = load_genomes()
    sel = select(genomes, load_lineages(), args.n_random, args.n_species, args.near_per_taxon, args.seed)
    sel.write_csv(args.output, separator='\t', null_value='')
    with pl.Config(tbl_rows=20, tbl_hide_dataframe_shape=True, tbl_hide_column_data_types=True):
        print(summary(sel, genomes), file=sys.stderr)
    print(f'Wrote {len(sel)} MAGs to {args.output}', file=sys.stderr)


if __name__ == '__main__':
    main()
