"""Stratified (pooled) tables in the report."""

import math

import pandas as pd
import pytest

from bench.evaluate import evaluate
from bench.report import gc_bin, stratify
from bench.tests.test_evaluate import cds, ref  # noqa: F401 (ref is a fixture)

GENOMES = pd.DataFrame([
    {'genome_id': 'a', 'gc': 0.30, 'initiation_class': 'SD', 'translation_table': 11},
    {'genome_id': 'b', 'gc': 0.65, 'initiation_class': 'SD', 'translation_table': 11},
    {'genome_id': 'c', 'gc': 0.35, 'initiation_class': 'leaderless', 'translation_table': 4},
])


def row(genome_id, impl, tp, n_ref, n_pred, verified=None, silver=None):
    """A metrics row; `verified` and `silver` are (n, stop_found, start_correct)."""
    r = {'genome_id': genome_id, 'impl': impl, 'ref_3p_tp': tp, 'n_ref': n_ref,
         'n_pred': n_pred, 'n_pred_duplicate_stop': 0, 'n_pred_on_excluded_ref': 0}
    for prefix, v in (('verified', verified), ('silver', silver)):
        if v is not None:
            r[f'n_{prefix}'], r[f'{prefix}_stop_found'], r[f'{prefix}_start_correct'] = v
    return r


METRICS = pd.DataFrame([
    row('a', 'x', 90, 100, 120, verified=(10, 10, 9)),
    row('b', 'x', 180, 200, 200, silver=(50, 40, 20)),
    row('c', 'x', 5, 10, 10),
    row('a', 'y', 50, 100, 50, verified=(10, 5, 5)),
])


def test_gc_bin_edges():
    assert gc_bin(0.399).startswith('low')
    assert gc_bin(0.40).startswith('mid')
    assert gc_bin(0.549).startswith('mid')
    assert gc_bin(0.55).startswith('high')


def test_pooled_counts_not_mean_of_rates():
    t = stratify(GENOMES, METRICS, 'initiation_class').set_index(['initiation_class', 'impl'])
    sd = t.loc[('SD', 'x')]
    assert sd['genomes'] == 2
    assert sd['n_ref'] == 300
    assert sd['sens_3p'] == pytest.approx(270 / 300)
    assert sd['prec_3p'] == pytest.approx(270 / 320)
    # Starts pool only over genomes that have the set.
    assert sd['verified_genomes'] == 1 and sd['n_verified'] == 10
    assert sd['start_acc'] == pytest.approx(0.9)
    assert sd['silver_genomes'] == 1 and sd['silver_start_acc'] == pytest.approx(0.5)
    # A stratum without verified starts has no start accuracy.
    ll = t.loc[('leaderless', 'x')]
    assert ll['verified_genomes'] == 0 and math.isnan(ll['start_acc'])


def test_implementations_are_pooled_separately():
    t = stratify(GENOMES, METRICS, 'gc_bin').set_index(['gc_bin', 'impl'])
    low = gc_bin(0.3)
    assert t.loc[(low, 'x')]['genomes'] == 2      # a and c
    assert t.loc[(low, 'y')]['genomes'] == 1
    assert t.loc[(low, 'y')]['start_acc'] == 1.0
    assert t.loc[(low, 'x')]['sens_3p'] == pytest.approx(95 / 110)


def test_by_translation_table():
    t = stratify(GENOMES, METRICS, 'translation_table')
    assert set(t['translation_table']) == {4, 11}


def test_precision_denominator_matches_evaluator(ref):  # noqa: F811
    # Duplicate stops and predictions on excluded genes leave the denominator.
    preds = [cds('c1', 11, 22, '+'), cds('c1', 5, 22, '+'),   # same stop twice
             cds('c1', 41, 52, '+'),                           # excluded reference gene
             cds('c1', 60, 80, '+')]                           # false positive
    m = evaluate(preds, ref)
    metrics = pd.DataFrame([{'genome_id': 'a', 'impl': 'x', **m}])
    t = stratify(GENOMES, metrics, 'gc_bin')
    assert t['prec_3p'].iloc[0] == pytest.approx(m['prec_3p'])
    assert t['sens_3p'].iloc[0] == pytest.approx(m['sens_3p'])
