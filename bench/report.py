"""Aggregate benchmark results into tables (printed, and written to
generated/reports/). Run with `pixi run report` after `pixi run bench`.
"""

import sys

import jug
import pandas as pd

from . import impls, paths

METRIC_COLUMNS = [
    'genome_id', 'impl', 'n_pred', 'n_ref', 'sens_3p', 'prec_3p',
    'n_verified', 'verified_stop_found', 'start_acc',
    'verified_start_too_long', 'verified_start_too_short',
    'median_wrong_offset_codons', 'wall_s', 'cpu_s', 'maxrss_kib',
]
SILVER_COLUMNS = [
    'genome_id', 'impl', 'n_silver', 'silver_stop_found', 'silver_start_acc',
    'silver_start_too_long', 'silver_start_too_short', 'silver_median_wrong_offset_codons',
]

# Error breakdown. Missed reference genes and false positives are classified
# by the gene overlapping them (by more than evaluate.OVERLAP_MIN_BP) on the
# other side: nothing, a gene on the same strand (another frame), or a gene on
# the opposite strand. False positives at contig edges are counted apart.
ERROR_COLUMNS = {
    'genome_id': 'genome',
    'impl': 'impl',
    'n_missed': 'missed',
    'missed_no_overlap': 'm:none',
    'missed_same_strand': 'm:same',
    'missed_opposite_strand': 'm:opp',
    'missed_median_len': 'm:len',
    'n_fp': 'FP',
    'fp_no_overlap': 'fp:none',
    'fp_same_strand': 'fp:same',
    'fp_opposite_strand': 'fp:opp',
    'fp_edge_partial': 'fp:edge',
    'fp_median_len': 'fp:len',
    'verified_start_correct': 'st:ok',
    'verified_start_too_long': 'st:long',
    'verified_start_too_short': 'st:short',
    'verified_start_partial': 'st:partial',
    'verified_stop_missed': 'st:no_stop',
}


def _load(jugfile, jugdir, name):
    if not jugdir.exists():
        return None
    _, space = jug.init(str(jugfile), str(jugdir))
    task = space[name]
    if isinstance(task, list):
        return [jug.value(t) for t in task if t.can_load()]
    return jug.value(task) if task.can_load() else None


def main():
    summary = _load(paths.ROOT / 'bench' / 'jugfile.py', paths.BENCH_JUGDIR, 'summary')
    if summary is None:
        sys.exit('No complete benchmark results; run `pixi run bench` (and check `pixi run status`).')
    paths.REPORTS_DIR.mkdir(parents=True, exist_ok=True)

    genomes = pd.DataFrame(summary['genomes'])
    metrics = pd.DataFrame(summary['metrics'])
    comparisons = pd.DataFrame(summary['comparisons'])

    genomes.to_csv(paths.REPORTS_DIR / 'genomes.tsv', sep='\t', index=False)
    offsets = [c for c in metrics if c.endswith('wrong_start_offsets_codons')]
    metrics.drop(columns=offsets).to_csv(
        paths.REPORTS_DIR / 'metrics.tsv', sep='\t', index=False)
    comparisons.to_csv(paths.REPORTS_DIR / 'comparisons.tsv', sep='\t', index=False)

    pd.set_option('display.width', 250)
    pd.set_option('display.max_columns', 50)
    print('== Genomes and reference exclusions')
    gcols = ['genome_id', 'translation_table', 'initiation_class', 'gc', 'genome_bp',
             'reference_cds', 'reference_included', 'verified_cds', 'verified_included',
             'verified_stop_in_reference', 'verified_start_equals_reference',
             'silver_cds', 'silver_included', 'silver_stop_in_reference', 'silver_start_equals_reference']
    print(genomes[[c for c in gcols if c in genomes]].to_string(index=False, float_format='%.3f'))
    excl = [c for c in genomes if c.startswith(('reference_excluded_', 'verified_excluded_', 'silver_excluded_'))]
    if excl:
        print(genomes[['genome_id', *excl]].fillna(0).astype({c: int for c in excl}).to_string(index=False))

    print('\n== Metrics (3\' vs reference annotation; starts vs verified set only)')
    print(metrics[METRIC_COLUMNS].to_string(index=False, float_format='%.3f'))

    if 'n_silver' in metrics:
        silver = metrics[metrics['n_silver'].notna()]
        print('\n== Starts vs the silver set (StartLink+; partly derived from GeneMarkS-2, not a gold standard)')
        print(silver[SILVER_COLUMNS].to_string(index=False, float_format='%.3f'))

    print('\n== Errors: missed reference genes (m) and false positives (fp), by what overlaps them')
    print('   (none / same strand / opposite strand / contig edge; len = median bp);')
    print('   verified starts (st): correct, too long, too short, partial, stop not predicted')
    errors = metrics[[c for c in ERROR_COLUMNS if c in metrics]]
    errors = errors[errors['impl'].map(lambda i: not i.endswith('-stub'))] if 'impl' in errors else errors
    print(errors.rename(columns=ERROR_COLUMNS).to_string(index=False, float_format='%.0f'))

    if len(comparisons):
        print('\n== Agreement between implementations')
        print(comparisons.to_string(index=False))

    timings = _load(paths.ROOT / 'bench' / 'jug_timing.py', paths.TIMING_JUGDIR, 'timings')
    if timings:
        t = pd.DataFrame(timings).drop(columns=['wall_s_all'])
        t.to_csv(paths.REPORTS_DIR / 'timings.tsv', sep='\t', index=False)
        print('\n== Timings (median of repeated single-worker runs)')
        print(t.to_string(index=False, float_format='%.3f'))
    print(f'\nstartle commit: {impls.startle_commit()}')
    print(f'\nTables written to {paths.REPORTS_DIR.relative_to(paths.ROOT)}/', file=sys.stderr)


if __name__ == '__main__':
    main()
