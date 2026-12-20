"""Tables from the ENA collections' results of the benchmark graph
(bench/graph.py; generated/results/<collection>/checkm2_{prodigal,startle}.tsv):
CheckM2's estimates from startle's gene calls against those from its own
Prodigal calls, on each ENA MAG collection.

    pixi run ena-report    # prints; also writes generated/reports/ena_<collection>_*.tsv
"""

import sys

import polars as pl

from . import ena_mags, paths
from .spire_report import tier

KEEP = ['genome_id', 'Completeness', 'Contamination', 'Completeness_Model_Used', 'Total_Coding_Sequences',
        'Translation_Table_Used']


def _show(collection: str, title: str, df: pl.DataFrame, name: str) -> None:
    print(f'\n## {collection}: {title}\n')
    with pl.Config(tbl_rows=60, tbl_cols=20, tbl_width_chars=200, tbl_hide_dataframe_shape=True,
                   tbl_formatting='MARKDOWN', float_precision=3, fmt_str_lengths=60):
        print(df)
    paths.REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    df.write_csv(paths.REPORTS_DIR / f'ena_{collection}_{name}.tsv', separator='\t')


def _summary(df: pl.DataFrame, by: list[str]) -> pl.DataFrame:
    return (df.group_by(by).agg(
        n=pl.len(),
        comp_median=pl.col('d_comp').median(),
        comp_mean=pl.col('d_comp').mean(),
        comp_mean_abs=pl.col('d_comp').abs().mean(),
        comp_abs_gt5=(pl.col('d_comp').abs() > 5).mean(),
        cont_median=pl.col('d_cont').median(),
        cont_mean=pl.col('d_cont').mean(),
        cont_mean_abs=pl.col('d_cont').abs().mean(),
        cont_abs_gt2=(pl.col('d_cont').abs() > 2).mean(),
        cds_ratio_median=(pl.col('Total_Coding_Sequences_alt') / pl.col('Total_Coding_Sequences')).median(),
    ).sort(by))


def checkm2_report(collection: str) -> None:
    fs = [paths.results_table(collection, n) for n in ('checkm2_prodigal', 'checkm2_startle')]
    missing = [str(f) for f in fs if not f.exists()]
    if missing:
        print(f'{" and ".join(missing)} missing: run `pixi run tools` and `pixi run bench`', file=sys.stderr)
        return
    c = pl.concat([pl.read_csv(f, separator='\t', infer_schema_length=None) for f in fs], how='diagonal_relaxed')
    meta = (ena_mags.load_mags(collection)
            .select(genome_id='mag', ena_completeness=pl.col('completeness').cast(pl.Float64),
                    ena_contamination=pl.col('contamination').cast(pl.Float64), taxon='scientific_name'))
    base = c.filter(pl.col('caller') == 'prodigal').select(KEEP)
    vs_ena = (base.join(meta, on='genome_id')
              .with_columns(d_comp=pl.col('Completeness') - pl.col('ena_completeness'),
                            d_cont=pl.col('Contamination') - pl.col('ena_contamination')))
    _show(collection, "Our CheckM2 (Prodigal) minus ENA's completeness and contamination (method scale)",
          vs_ena.select(n=pl.len(), comp_median=pl.col('d_comp').median(),
                        comp_mean_abs=pl.col('d_comp').abs().mean(), cont_median=pl.col('d_cont').median(),
                        cont_mean_abs=pl.col('d_cont').abs().mean()), 'checkm2_vs_ena')
    _show(collection, 'Tables CheckM2 chose (Prodigal run)',
          base.group_by('Translation_Table_Used').agg(n=pl.len()).sort('Translation_Table_Used'), 'tables')

    j = []
    for caller in c['caller'].unique().sort():
        if caller == 'prodigal':
            continue
        alt = c.filter(pl.col('caller') == caller).select(KEEP)
        j.append(base.join(alt, on='genome_id', suffix='_alt').join(meta, on='genome_id', how='left')
                 .with_columns(caller=pl.lit(caller),
                               d_comp=pl.col('Completeness_alt') - pl.col('Completeness'),
                               d_cont=pl.col('Contamination_alt') - pl.col('Contamination'),
                               tier=tier(pl.col('Completeness'), pl.col('Contamination')),
                               tier_alt=tier(pl.col('Completeness_alt'), pl.col('Contamination_alt')),
                               same_table=pl.col('Translation_Table_Used_alt') == pl.col('Translation_Table_Used'),
                               same_model=pl.col('Completeness_Model_Used_alt') == pl.col('Completeness_Model_Used')))
    if not j:
        return
    j = pl.concat(j)
    _show(collection, 'CheckM2 on startle calls minus CheckM2 on its Prodigal calls',
          _summary(j, ['caller']), 'checkm2_startle_vs_prodigal')
    _show(collection, '... by whether startle used the table CheckM2 chose',
          _summary(j, ['caller', 'same_table', 'Translation_Table_Used', 'Translation_Table_Used_alt']),
          'checkm2_by_table')
    _show(collection, "... by CheckM2 model (Prodigal run's choice) and whether the startle run used the same",
          _summary(j, ['caller', 'Completeness_Model_Used', 'same_model']), 'checkm2_by_model')
    _show(collection, '... by quality tier on Prodigal', _summary(j, ['caller', 'tier']), 'checkm2_by_tier')
    _show(collection, 'Quality tier (CheckM2 on Prodigal → on startle)',
          j.group_by('caller', 'tier', 'tier_alt').agg(n=pl.len()).sort('caller', 'tier', 'tier_alt'), 'tiers')
    _show(collection, 'Largest completeness changes',
          j.with_columns(abs_d=pl.col('d_comp').abs()).sort('abs_d', descending=True).head(15)
          .select('caller', 'genome_id', 'taxon', 'Completeness', 'Completeness_alt', 'Contamination',
                  'Contamination_alt', 'Translation_Table_Used', 'Translation_Table_Used_alt',
                  'Completeness_Model_Used', 'Completeness_Model_Used_alt'), 'largest')


def main() -> None:
    for collection in sorted(ena_mags.STUDIES):
        checkm2_report(collection)


if __name__ == '__main__':
    main()
