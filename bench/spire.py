"""Selection of SPIRE MAGs for the scale panels and the test of translation
table detection (``PLAN.md``, "Scale panels").

SPIRE (Schmidt et al., *Nucleic Acids Res.* 2024) lists 1,158,553 medium or
better quality MAGs with CheckM2 quality, CheckM2's translation table (11 or
4, by the coding-density rule) and GTDB-Tk taxonomy. The selection is the
union of these sets; a MAG can be in several:

- ``C``: ``--n-random`` MAGs drawn uniformly (panel C: what users see);
- ``D``: ``--n-species`` species clusters drawn uniformly, one random member
  of each (panel D: across the tree);
- ``alt_code``: every MAG in a lineage that ``data/spire_lineages.tsv``
  marks ``alt_code`` (a code other than 11 in the literature);
- ``checkm2_4_elsewhere``: every other MAG for which CheckM2 chose table 4
  (likely mistakes of the rule);
- ``near``: up to ``--near-per-taxon`` MAGs from each lineage marked ``near``
  (related lineages, or small reduced genomes, that use table 11: the hard
  negatives).

Draws are by a hash of the seed and the genome ID, not a random-number
generator, so the selection depends only on the metadata and the seed.
``select`` writes ``data/spire_selection.tsv`` and prints a summary; it does
not download any MAG.

Usage::

    python -m bench.spire select [--n-random N] [--n-species N] [--near-per-taxon N] [--seed S]
"""

import argparse
import hashlib
import sys
from pathlib import Path

import polars as pl

from . import datasets, paths

GENOME_METADATA = 'spire_v1_genome_metadata.tsv.gz'
# One MAG as gzipped FASTA (`<genome_id>.fa.gz`), as linked from SPIRE's sample
# pages. SPIRE publishes no checksums for these.
MAG_URL = 'https://spire.embl.de/download_file/{genome_id}'
RANKS = ('domain', 'phylum', 'class', 'order', 'family', 'genus', 'species')
ROLES = ('alt_code', 'near')
PANELS = ('C', 'D', 'alt_code', 'checkm2_4_elsewhere', 'near')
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
    g = genomes.with_columns(draw_order(genomes['genome_id'], seed).alias('_key'))
    clusters = g.select('spire_cluster').unique()
    clusters = clusters.with_columns(draw_order(clusters['spire_cluster'], seed + '/clusters').alias('_ckey'))
    members = {}

    members['C'] = g.sort('_key').head(n_random)['genome_id']
    chosen = clusters.sort('_ckey').head(n_species).select('spire_cluster')
    members['D'] = (g.join(chosen, on='spire_cluster').sort('_key')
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

    tags = pl.concat([pl.DataFrame({'genome_id': ids, 'panel': name}) for name, ids in members.items()])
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


def main(argv=None):
    parser = argparse.ArgumentParser(prog='python -m bench.spire', description=__doc__.split('\n\n')[0])
    sub = parser.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('select', help=f'write {paths.SPIRE_SELECTION.relative_to(paths.ROOT)} (downloads nothing)')
    p.add_argument('--n-random', type=int, default=N_RANDOM)
    p.add_argument('--n-species', type=int, default=N_SPECIES)
    p.add_argument('--near-per-taxon', type=int, default=NEAR_PER_TAXON)
    p.add_argument('--seed', default=DEFAULT_SEED)
    p.add_argument('--output', type=Path, default=paths.SPIRE_SELECTION)
    args = parser.parse_args(argv)
    genomes = load_genomes()
    sel = select(genomes, load_lineages(), args.n_random, args.n_species, args.near_per_taxon, args.seed)
    sel.write_csv(args.output, separator='\t', null_value='')
    with pl.Config(tbl_rows=20, tbl_hide_dataframe_shape=True, tbl_hide_column_data_types=True):
        print(summary(sel, genomes), file=sys.stderr)
    print(f'Wrote {len(sel)} MAGs to {args.output}', file=sys.stderr)


if __name__ == '__main__':
    main()
