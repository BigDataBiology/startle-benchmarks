"""Tables from the SPIRE results of the benchmark graph (bench/graph.py;
generated/results/spire/*.tsv and generated/results/genetic_code/*.tsv):
startle's automatic table choice against CheckM2's, CheckM2's estimates from
startle's gene calls against those from its own Prodigal calls, and the
translation-table checks (Codetta; kaci, with and without the families
Codetta leaves out) against both, by panel.

    pixi run spire-report    # prints; also writes generated/reports/spire_*.tsv
"""

import sys

import polars as pl

from . import paths, spire

# MIMAG-style tiers on CheckM2's estimates.
def tier(completeness: pl.Expr, contamination: pl.Expr) -> pl.Expr:
    return (pl.when((completeness >= 90) & (contamination < 5)).then(pl.lit('high'))
            .when((completeness >= 50) & (contamination < 10)).then(pl.lit('medium'))
            .otherwise(pl.lit('low')))


def _meta() -> pl.DataFrame:
    """Selection and SPIRE metadata of the selected MAGs: panel, expected
    table (from the lineage table), SPIRE's CheckM2 table and estimates,
    quality tier from those estimates, order."""
    sel = pl.read_csv(paths.SPIRE_SELECTION, separator='\t')
    g = spire.load_genomes().select('genome_id', 'completeness', 'contamination', 'phylum', 'order')
    return (sel.join(g, on='genome_id', how='left')
            .with_columns(quality=tier(pl.col('completeness'), pl.col('contamination')),
                          group=pl.when(pl.col('expected_table').is_not_null())
                          .then(pl.format('expected {}', pl.col('expected_table')))
                          .when(pl.col('panels').str.contains('checkm2_4_elsewhere')).then(pl.lit('checkm2_4_elsewhere'))
                          .otherwise(pl.lit('other'))))


def _show(title: str, df: pl.DataFrame, name: str) -> None:
    print(f'\n## {title}\n')
    with pl.Config(tbl_rows=60, tbl_cols=20, tbl_width_chars=200, tbl_hide_dataframe_shape=True,
                   tbl_formatting='MARKDOWN', float_precision=3):
        print(df)
    paths.REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    df.write_csv(paths.REPORTS_DIR / f'spire_{name}.tsv', separator='\t')


def _read(group: str, *names: str) -> pl.DataFrame | None:
    """generated/results/<group>/<name>.tsv for each of ``names``, those that
    exist, concatenated."""
    fs = [paths.results_table(group, n) for n in names]
    have = [f for f in fs if f.exists()]
    if not have:
        print(f'{" and ".join(map(str, fs))} missing: run `pixi run tools` / `pixi run bench`', file=sys.stderr)
        return None
    return pl.concat([pl.read_csv(f, separator='\t', infer_schema_length=None) for f in have],
                     how='diagonal_relaxed')


def _scale_panels(df: pl.DataFrame) -> pl.DataFrame:
    """One row per row of ``df`` and scale panel (C, D, D_HQ) its MAG is in, as ``panel``."""
    return (df.with_columns(panel=pl.col('panels').str.split(',')).explode('panel')
            .filter(pl.col('panel').is_in(['C', 'D', 'D_HQ'])))


def auto_report(meta: pl.DataFrame) -> None:
    auto = _read('spire', 'startle_auto')
    if auto is None:
        return
    auto = auto.join(meta, on='genome_id', how='left')
    auto = auto.with_columns(gain=pl.col('density_4') - pl.col('density_11'))
    agree = (auto.group_by('model', 'group')
             .agg(n=pl.len(),
                  checkm2_4=(pl.col('checkm2_table') == 4).sum(),
                  startle_4=(pl.col('table') == 4).sum(),
                  agree=(pl.col('table') == pl.col('checkm2_table')).sum(),
                  median_gain=pl.col('gain').median(),
                  median_d11=pl.col('density_11').median(),
                  median_d4=pl.col('density_4').median(),
                  # since startle eb51adb: density_4 only where table 4 was called
                  **({'mixed_code': pl.col('mixed_code').sum()} if 'mixed_code' in auto.columns else {}))
             .sort('model', 'group'))
    _show('startle -g 11,4 against CheckM2 (SPIRE metadata), by lineage group', agree, 'auto_agreement')
    def counts(df, by):
        return (df.group_by(by)
                .agg(n=pl.len(),
                     checkm2_4=(pl.col('checkm2_table') == 4).sum(),
                     startle_4=(pl.col('table') == 4).sum(),
                     disagree=(pl.col('table') != pl.col('checkm2_table')).sum())
                .sort(by))

    _show('... in the scale panels (C: uniform over MAGs; D: one MAG per species; D_HQ: the best high-quality MAG per species)',
          counts(_scale_panels(auto), ['model', 'panel']), 'auto_agreement_scale')
    # Disagreements on low-quality MAGs matter little: what counts is the
    # medium- and high-quality ones (MIMAG-style tiers on SPIRE's estimates).
    _show('... by quality tier (SPIRE\'s CheckM2 estimates) and lineage group',
          counts(auto, ['model', 'quality', 'group']), 'auto_agreement_quality')
    good = auto.filter(pl.col('quality') != 'low')
    _show('... medium- and high-quality MAGs of the scale panels',
          counts(_scale_panels(good), ['model', 'panel', 'quality']), 'auto_agreement_scale_quality')
    dis = (good.filter(pl.col('table') != pl.col('checkm2_table'))
           .group_by('model', 'group', 'order', 'checkm2_table', 'table')
           .agg(n=pl.len(), high=(pl.col('quality') == 'high').sum(), median_gain=pl.col('gain').median())
           .sort('model', 'n', descending=[False, True]))
    _show('Disagreements on medium- and high-quality MAGs, by order', dis, 'auto_disagreements')


def checkm2_report(meta: pl.DataFrame) -> None:
    c = _read('spire', 'checkm2_prodigal', 'checkm2_startle')
    if c is None:
        return
    base = c.filter(pl.col('caller') == 'prodigal')
    keep = ['genome_id', 'Completeness', 'Contamination', 'Completeness_Model_Used', 'Total_Coding_Sequences',
            'Translation_Table_Used']
    # Our CheckM2 (Prodigal) against SPIRE's published CheckM2 values: the
    # scale of differences between CheckM2 versions and databases.
    vs_spire = (base.join(meta, on='genome_id')
                .with_columns(d_comp=pl.col('Completeness') - pl.col('completeness'),
                              d_cont=pl.col('Contamination') - pl.col('contamination'),
                              same_table=pl.col('Translation_Table_Used') == pl.col('checkm2_table')))
    rows = []
    for caller in c['caller'].unique().sort():
        if caller == 'prodigal':
            continue
        alt = c.filter(pl.col('caller') == caller).select(keep)
        j = (base.select(keep).join(alt, on='genome_id', suffix='_alt').join(meta, on='genome_id')
             .with_columns(d_comp=pl.col('Completeness_alt') - pl.col('Completeness'),
                           d_cont=pl.col('Contamination_alt') - pl.col('Contamination'),
                           tier=tier(pl.col('Completeness'), pl.col('Contamination')),
                           tier_alt=tier(pl.col('Completeness_alt'), pl.col('Contamination_alt')),
                           same_table=pl.col('Translation_Table_Used_alt') == pl.col('Translation_Table_Used'),
                           caller=pl.lit(caller)))
        rows.append(j)
    if not rows:
        return
    j = pl.concat(rows)

    def summary(df, by, d_comp='d_comp', d_cont='d_cont'):
        return (df.group_by(by).agg(
            n=pl.len(),
            comp_median=pl.col(d_comp).median(),
            comp_mean_abs=pl.col(d_comp).abs().mean(),
            comp_abs_gt5=(pl.col(d_comp).abs() > 5).mean(),
            comp_abs_gt10=(pl.col(d_comp).abs() > 10).mean(),
            cont_median=pl.col(d_cont).median(),
            cont_mean_abs=pl.col(d_cont).abs().mean(),
            cont_abs_gt2=(pl.col(d_cont).abs() > 2).mean(),
            cont_abs_gt5=(pl.col(d_cont).abs() > 5).mean(),
        ).sort(by))

    _show('Our CheckM2 (Prodigal) minus SPIRE\'s published CheckM2 (version scale), by group',
          summary(vs_spire, ['group']), 'checkm2_vs_spire')
    print(f'\nOur CheckM2 picks the same table as SPIRE\'s for {vs_spire["same_table"].sum()} of '
          f'{vs_spire.height} MAGs.')
    _show('CheckM2 on startle calls minus CheckM2 on its Prodigal calls, by group',
          summary(j, ['caller', 'group']), 'checkm2_startle_vs_prodigal')
    scale = _scale_panels(j)
    if scale.height:
        _show('... in the scale panels (C: uniform over MAGs; D: one MAG per species; D_HQ: the best high-quality MAG per species)',
              summary(scale, ['caller', 'panel']), 'checkm2_startle_vs_prodigal_scale')
        _show('Quality tier in the scale panels (CheckM2 on Prodigal → on startle)',
              scale.group_by('caller', 'panel', 'tier', 'tier_alt').agg(n=pl.len())
              .sort('caller', 'panel', 'tier', 'tier_alt'), 'checkm2_tiers_scale')
    _show('... by whether startle used the table CheckM2 chose (always, except with -g 11,4)',
          summary(j, ['caller', 'same_table', 'Translation_Table_Used', 'Translation_Table_Used_alt']),
          'checkm2_by_table')
    _show('... by CheckM2 model (Prodigal run\'s choice) and whether the startle run used the same model',
          summary(j.with_columns(same_model=pl.col('Completeness_Model_Used') == pl.col('Completeness_Model_Used_alt')),
                  ['caller', 'Completeness_Model_Used', 'same_model']), 'checkm2_by_model')
    _show('Gene counts (startle / Prodigal), by group',
          j.group_by('caller', 'group').agg(
              n=pl.len(),
              cds_ratio_median=(pl.col('Total_Coding_Sequences_alt') / pl.col('Total_Coding_Sequences')).median())
          .sort('caller', 'group'), 'checkm2_cds_ratio')
    _show('Quality tier (CheckM2 on Prodigal → on startle)',
          j.group_by('caller', 'tier', 'tier_alt').agg(n=pl.len()).sort('caller', 'tier', 'tier_alt'),
          'checkm2_tiers')
    _show('Largest completeness changes',
          j.with_columns(abs_d=pl.col('d_comp').abs()).sort('abs_d', descending=True).head(15)
          .select('caller', 'genome_id', 'order', 'Completeness', 'Completeness_alt', 'Contamination',
                  'Contamination_alt', 'Completeness_Model_Used', 'Completeness_Model_Used_alt'),
          'checkm2_largest')


def table_calls() -> pl.DataFrame | None:
    """The table checks in long form: one row per genome and method
    (`codetta`, with its default exclusions; `kaci`, the full reference;
    `kaci-xcodetta`, without the families Codetta leaves out), with the
    implied ``call`` (11, 4, 25, or null: another TGA reading)."""
    parts = []
    c = _read('genetic_code', 'codetta')
    if c is not None:
        parts.append(c.select('genome_id', 'source', method=pl.lit('codetta'), call=pl.col('codetta_table'),
                              tga='tga', tga_n=pl.col('tga_n_used'), other_reassigned='other_reassigned'))
    k = _read('genetic_code', 'kaci')
    if k is not None:
        method = pl.when(pl.col('exclude') == 'none').then(pl.lit('kaci')).otherwise(pl.format('kaci-x{}', 'exclude'))
        parts.append(k.select('genome_id', 'source', method=method, call=pl.col('kaci_table'), tga='tga',
                              tga_n='tga_n', other_reassigned='other_reassigned'))
    if not parts:
        return None
    return pl.concat(parts, how='vertical_relaxed').with_columns(pl.col('other_reassigned').fill_null(''))


def genetic_code_report(meta: pl.DataFrame) -> None:
    calls = table_calls()
    if calls is None:
        return
    ref = calls.filter(pl.col('source') == 'reference')
    if ref.height:
        from . import datasets
        tables = pl.DataFrame([{'genome_id': g.genome_id, 'table': g.translation_table}
                               for g in datasets.load_manifest()])
        _show('Table checks on the benchmark genomes (known tables)',
              ref.join(tables, on='genome_id', how='left').group_by('method', 'table', 'call')
              .agg(n=pl.len(), genomes=pl.col('genome_id').str.join(',')).sort('method', 'table', 'call'),
              'genetic_code_reference')
    mags = (calls.filter(pl.col('source') == 'spire')
            .join(meta.select('genome_id', 'panels', 'group', 'quality', 'checkm2_table', 'phylum', 'order'),
                  on='genome_id', how='left'))
    if not mags.height:
        return
    by_panel = mags.with_columns(panel=pl.col('panels').str.split(',')).explode('panel')
    _show('Table checks on SPIRE MAGs, by panel (call: table implied by the TGA reading; null: another reading)',
          by_panel.group_by('method', 'panel').agg(
              n=pl.len(), call_11=(pl.col('call') == 11).sum(), call_4=(pl.col('call') == 4).sum(),
              call_25=(pl.col('call') == 25).sum(), other=pl.col('call').is_null().sum(),
              agree_checkm2=(pl.col('call') == pl.col('checkm2_table')).sum()).sort('method', 'panel'),
          'genetic_code_panels')
    _show('... against the lineage\'s expected table (lineage panels)',
          mags.filter(pl.col('group') != 'other').group_by('method', 'group', 'call').len()
          .sort('method', 'group', 'call'), 'genetic_code_expected')
    wide = mags.pivot(on='method', index='genome_id', values='call')
    methods = [m for m in ('codetta', 'kaci', 'kaci-xcodetta') if m in wide.columns]
    for a, b in [(a, b) for i, a in enumerate(methods) for b in methods[i + 1:]]:
        _show(f'{a} against {b} on SPIRE MAGs',
              wide.group_by(a, b).len().sort(a, b), f'genetic_code_{a}_vs_{b}')
    auto = _read('spire', 'startle_auto')
    if auto is not None:
        j = (mags.join(auto.select('genome_id', 'model', startle='table'), on='genome_id')
             .filter(pl.col('startle') != pl.col('checkm2_table'))
             .with_columns(right=pl.when(pl.col('call') == pl.col('startle')).then(pl.lit('startle'))
                           .when(pl.col('call') == pl.col('checkm2_table')).then(pl.lit('checkm2'))
                           .otherwise(pl.lit('neither'))))
        _show('Where startle -g 11,4 and CheckM2 (SPIRE) disagree: whom each check sides with, by quality tier',
              j.group_by('method', 'model', 'quality', 'right').len().sort('method', 'model', 'quality', 'right'),
              'genetic_code_disagree_quality')
        _show('... medium- and high-quality MAGs, by order',
              j.filter(pl.col('quality') != 'low').group_by('method', 'model', 'phylum', 'order', 'right').len()
              .sort('method', 'model', 'phylum', 'order', 'right'), 'genetic_code_disagree')
    odd = mags.filter(pl.col('other_reassigned') != '')
    if odd.height:
        _show('Other codons read differently from the standard code, by reading',
              odd.group_by('method', 'other_reassigned')
              .agg(n=pl.len(), orders=pl.col('order').unique().sort().str.join(','))
              .sort('method', 'n', descending=[False, True]).head(60), 'genetic_code_other')


def main() -> None:
    meta = _meta()
    auto_report(meta)
    checkm2_report(meta)
    genetic_code_report(meta)


if __name__ == '__main__':
    main()
