"""Translation-table choice on MAGs: every method against Codetta, the gold
standard. The methods:

- `codetta`: Codetta with its default exclusions (generated/results/genetic_code/codetta.tsv);
- `kaci`: kaci with the full reference (kaci.tsv, exclude none);
- `kaci-xcodetta`: kaci without the families Codetta leaves out (exclude codetta);
- `checkm2`: CheckM2's coding-density heuristic, in our CheckM2 run on its
  own Prodigal calls (results/spire/checkm2_prodigal.tsv);
- `startle`: startle -g 11,4, its choice from the TGA readthrough of its
  table-11 call (startle_auto.tsv; the coding-density rule before startle eb51adb).

A call is the table implied: 11, 4 or 25 (from the TGA reading, for Codetta
and kaci), or `other` (another TGA reading, e.g. C). CheckM2 and startle choose
only between 11 and 4, so most tables look at the MAGs Codetta calls 11 or 4.
MAGs are split by SPIRE panel and by quality tier, from our CheckM2 estimates
on Prodigal calls. Only the SPIRE MAGs: Codetta and kaci run on no other
collection (`graph.TABLE_CHECK_COLLECTIONS`).

    pixi run code-report    # prints; also writes generated/reports/code_*.tsv
"""

import polars as pl

from . import datasets, paths
from .spire_report import _meta, _read, table_calls, tier

METHODS = ['codetta', 'kaci', 'kaci-xcodetta', 'checkm2', 'startle']
GOLD = 'codetta'
CHALLENGERS = [m for m in METHODS if m != GOLD]
QUALITY = ['high', 'medium', 'low']
LABELS = ['11', '4', '25', 'other']
PANELS = ['alt_code', 'near', 'checkm2_4_elsewhere', 'C', 'D', 'D_HQ']


def _show(title: str, df: pl.DataFrame, name: str, note: str | None = None) -> None:
    print(f'\n## {title}\n')
    if note:
        print(note + '\n')
    with pl.Config(tbl_rows=200, tbl_cols=30, tbl_width_chars=250, tbl_hide_dataframe_shape=True,
                   tbl_formatting='MARKDOWN', float_precision=2, fmt_str_lengths=80):
        print(df)
    paths.REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    df.write_csv(paths.REPORTS_DIR / f'code_{name}.tsv', separator='\t')


def _rank(col: str, order: list[str]) -> pl.Expr:
    return pl.col(col).replace_strict({v: i for i, v in enumerate(order)}, default=len(order))


def _sort(df: pl.DataFrame) -> pl.DataFrame:
    """Rows in a fixed order: panel, quality, method, Codetta's call."""
    keys = [(c, o) for c, o in [('panel', PANELS), ('quality', QUALITY), ('method', METHODS),
                                ('codetta', LABELS), ('gold', LABELS)] if c in df.columns]
    return df.sort([_rank(c, o) for c, o in keys])


def _panels() -> pl.DataFrame:
    """genome_id, panel (one row per panel the MAG is in) and taxon (phylum / order)."""
    return (_meta().select('genome_id', panel=pl.col('panels').str.split(','),
                           taxon=pl.concat_str(pl.col('phylum').fill_null('?'), pl.col('order').fill_null('?'),
                                               separator=' / '))
            .explode('panel'))


def spire_calls() -> pl.DataFrame | None:
    """All methods on the SPIRE MAGs, long form: one row per MAG, method and
    panel, with ``label`` (the call), ``gold`` (Codetta's), quality tier and
    taxon. Only MAGs with a call from every method."""
    c = _read('spire', 'checkm2_prodigal')
    a = _read('spire', 'startle_auto')
    if c is None or a is None:
        return None
    parts = [c.select('genome_id', method=pl.lit('checkm2'), call=pl.col('Translation_Table_Used')),
             a.select('genome_id', method=pl.lit('startle'), call=pl.col('table'))]
    checks = table_calls()
    if checks is None:
        return None
    parts.append(checks.filter(pl.col('source') == 'spire').select('genome_id', 'method', 'call'))
    calls = (pl.concat(parts)
             .with_columns(label=pl.when(pl.col('call').is_null()).then(pl.lit('other'))
                           .otherwise(pl.col('call').cast(pl.String))))
    full = (calls.group_by('genome_id').agg(pl.col('method').n_unique().alias('k'))
            .filter(pl.col('k') == len(METHODS)))
    quality = c.select('genome_id', quality=tier(pl.col('Completeness'), pl.col('Contamination')))
    gold = calls.filter(pl.col('method') == GOLD).select('genome_id', gold='label')
    return (calls.join(full.select('genome_id'), on='genome_id')
            .join(gold, on='genome_id', how='left')
            .join(quality, on='genome_id', how='left')
            .join(_panels(), on='genome_id', how='left'))


def _rates(df: pl.DataFrame, by: list[str]) -> pl.DataFrame:
    """Agreement with Codetta on the binary 11/4 question: missed_4, Codetta 4
    and the method not; false_4, Codetta 11 and the method not (4, or for kaci
    another reading); recall_4 and precision_4 of the method's 4 calls."""
    return (df.group_by(by).agg(
        n=pl.len(),
        disagree=(pl.col('label') != pl.col('gold')).sum(),
        codetta_4=(pl.col('gold') == '4').sum(),
        called_4=(pl.col('label') == '4').sum(),
        missed_4=((pl.col('gold') == '4') & (pl.col('label') != '4')).sum(),
        false_4=((pl.col('gold') == '11') & (pl.col('label') != '11')).sum(),
        true_4=((pl.col('gold') == '4') & (pl.col('label') == '4')).sum(),
    ).with_columns(
        agree_pct=100 * (1 - pl.col('disagree') / pl.col('n')),
        recall_4=100 * pl.col('true_4') / pl.col('codetta_4'),
        precision_4=100 * pl.col('true_4') / pl.col('called_4'),
    ).drop('true_4'))


def _wide(df: pl.DataFrame, by: list[str]) -> pl.DataFrame:
    """Per group: n, Codetta's 4s, and each method's disagreements with Codetta
    as missed 4s + false 4s."""
    r = _rates(df, by + ['method'])
    base = (df.filter(pl.col('method') == CHALLENGERS[0]).group_by(by)
            .agg(n=pl.len(), codetta_4=(pl.col('gold') == '4').sum()))
    for m in CHALLENGERS:
        x = r.filter(pl.col('method') == m).select(*by, pl.format('{} + {}', 'missed_4', 'false_4').alias(m))
        base = base.join(x, on=by, how='left')
    return _sort(base)


def reference_report() -> None:
    calls = table_calls()
    if calls is None:
        return
    ref = calls.filter(pl.col('source') == 'reference')
    if not ref.height:
        return
    tables = pl.DataFrame([{'genome_id': g.genome_id, 'table': g.translation_table}
                           for g in datasets.load_manifest()])
    _show('Reference genomes (known table): Codetta and kaci',
          _sort(ref.join(tables, on='genome_id', how='left').group_by('method', 'table', 'call')
                .agg(n=pl.len(), genomes=pl.col('genome_id').sort().str.join(','))),
          'reference',
          'CheckM2 and startle -g 11,4 do not run on the reference genomes (startle there takes the manifest\'s table).')


def gold_report(calls: pl.DataFrame) -> None:
    """Everything against Codetta."""
    one = calls.unique(['genome_id', 'method'])  # a MAG once, whatever its panels
    _show('Calls by method', _sort(one.group_by('method').agg(
        n=pl.len(), **{f'call_{t}': (pl.col('label') == t).sum() for t in LABELS})), 'calls')

    conf = (one.filter(pl.col('method') != GOLD).group_by('method', 'gold', 'label').len()
            .pivot(on='label', index=['method', 'gold'], values='len').fill_null(0))
    conf = conf.select('method', pl.col('gold').alias('codetta'),
                       *[t for t in LABELS if t in conf.columns])
    _show('Confusion against Codetta (rows: Codetta\'s call; columns: the method\'s)', _sort(conf), 'confusion',
          'CheckM2 and startle choose only 11 or 4: Codetta\'s 25 and other calls are out of their reach, so the '
          'tables below keep the MAGs Codetta calls 11 or 4.')

    binary = calls.filter(pl.col('gold').is_in(['11', '4']) & (pl.col('method') != GOLD))
    b1 = binary.unique(['genome_id', 'method'])
    _show('Agreement with Codetta on the MAGs it calls 11 or 4', _sort(_rates(b1, ['method'])),
          'agreement',
          'missed_4: Codetta 4, the method not; false_4: Codetta 11, the method not (kaci: 4 or another reading); '
          'recall_4 / precision_4: of the method\'s table-4 calls.')
    _show('... by quality tier', _sort(_rates(b1, ['quality', 'method'])), 'agreement_quality')

    note = ('Each method: missed 4s + false 4s against Codetta (a MAG in several panels counts in each). '
            'Detail, with rates: generated/reports/code_agreement_panel_quality.tsv.')
    _show('Disagreements with Codetta by panel and quality tier', _wide(binary, ['panel', 'quality']),
          'disagreements_panel_quality', note)
    _show('... by panel', _wide(binary, ['panel']), 'disagreements_panel')
    detail = _sort(_rates(binary, ['panel', 'quality', 'method']))
    paths.REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    detail.write_csv(paths.REPORTS_DIR / 'code_agreement_panel_quality.tsv', separator='\t')

    good = b1.filter(pl.col('quality') != 'low')
    _show('Disagreements with Codetta on medium- and high-quality MAGs, by phylum / order',
          good.filter(pl.col('label') != pl.col('gold'))
          .group_by('method', 'taxon', 'gold', 'label')
          .agg(n=pl.len(), high=(pl.col('quality') == 'high').sum())
          .sort(_rank('method', METHODS), 'n', 'taxon', descending=[False, True, False]),
          'disagreements_taxa')

    wide = one.pivot(on='method', index=['genome_id', 'quality', 'taxon'], values='label')
    _show('Where CheckM2 and startle disagree: Codetta\'s call, by quality tier',
          _sort(wide.filter(pl.col('checkm2') != pl.col('startle'))
                .group_by('quality', 'codetta', 'checkm2', 'startle').len()),
          'checkm2_vs_startle')
    _show('Where kaci and kaci-xcodetta disagree: Codetta\'s call',
          _sort(wide.filter(pl.col('kaci') != pl.col('kaci-xcodetta'))
                .group_by('codetta', 'kaci', 'kaci-xcodetta').len()),
          'kaci_vs_xcodetta')
    _show('Which methods agree with Codetta, per MAG (true: agrees; codetta: its calls)',
          wide.with_columns(**{m: pl.col(m) == pl.col(GOLD) for m in CHALLENGERS})
          .group_by(*CHALLENGERS)
          .agg(n=pl.len(), codetta=pl.col(GOLD).unique().sort().str.join(','))
          .sort('n', descending=True), 'patterns')
    # Codetta's evidence: the TGA columns its call rests on.
    evidence = (_read('genetic_code', 'codetta').filter(pl.col('source') == 'spire')
                .select('genome_id', codetta_tga_n='tga_n_used'))
    strength = (b1.filter(pl.col('gold') == '4').join(evidence, on='genome_id')
                .with_columns(codetta_tga_n=pl.col('codetta_tga_n').cut([9, 29, 99], labels=['<10', '10-29', '30-99', '>=100']))
                .group_by('codetta_tga_n', 'method').agg(n=pl.len(), called_4=(pl.col('label') == '4').sum())
                .pivot(on='method', index=['codetta_tga_n', 'n'], values='called_4')
                .sort('codetta_tga_n'))
    _show('Codetta\'s table-4 calls by the number of TGA columns they rest on, and how many each method calls 4',
          strength, 'codetta_4_evidence',
          'Codetta calls table 4 from a handful of TGA columns as readily as from hundreds.')
    lone = (wide.filter(pl.all_horizontal([pl.col(m) != pl.col(GOLD) for m in CHALLENGERS])
                        & pl.col(GOLD).is_in(['11', '4'])))
    if lone.height:
        _show('MAGs where Codetta\'s 11 or 4 stands alone (every other method disagrees)',
              lone.join(evidence, on='genome_id').sort('codetta_tga_n', 'genome_id'), 'codetta_alone')


def main() -> None:
    reference_report()
    calls = spire_calls()
    if calls is None:
        return
    print(f'\n# SPIRE: {calls["genome_id"].n_unique()} MAGs with a call from every method')
    gold_report(calls)


if __name__ == '__main__':
    main()
