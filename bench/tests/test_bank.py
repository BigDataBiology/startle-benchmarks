"""Unit tests for bench/bank.py: JSD clustering, model signature parsing, and
strict clade holdout."""

import math
import re

import numpy as np

from bench import bank


def test_jsd_matrix_properties():
    p = np.array([
        [0.9, 0.1],
        [0.9, 0.1],
        [0.1, 0.9],
    ])
    d = bank.jsd_matrix(p)
    assert d.shape == (3, 3)
    assert np.allclose(d, d.T)
    assert np.allclose(np.diag(d), 0.0)
    assert math.isclose(d[0, 1], 0.0, abs_tol=1e-12)
    assert 0.0 < d[0, 2] < math.log(2.0)


def test_k_medoids_recovers_clusters():
    # Two tight clusters around points {0,1,2} and {3,4,5}.
    pts = np.array([[0.0], [0.1], [0.2], [5.0], [5.1], [5.2]])
    dist = np.abs(pts - pts.T)
    medoids, assign = bank.k_medoids(dist, 2)
    assert len(medoids) == 2
    assert assign[0] == assign[1] == assign[2]
    assert assign[3] == assign[4] == assign[5]
    assert assign[0] != assign[3]
    # Center of each cluster is the middle point (1 and 4).
    assert set(medoids) == {1, 4}


def test_k_medoids_weighted():
    # Three separated points on a line; heavy weight on point 2 should pull the
    # single medoid to 2 whereas uniform weights pick the middle point 1.
    pts = np.array([[0.0], [1.0], [2.0]])
    dist = np.abs(pts - pts.T)
    m_unw, _ = bank.k_medoids(dist, 1)
    assert m_unw == [1]
    m_w, _ = bank.k_medoids(dist, 1, weights=np.array([1.0, 1.0, 5.0]))
    assert m_w == [2]


def test_jsd_matrix_blocked_matches_small_block():
    rng = np.random.default_rng(0)
    p = rng.dirichlet(np.ones(16), size=25)
    assert np.allclose(bank.jsd_matrix(p, block=4), bank.jsd_matrix(p, block=100), atol=1e-13)


def test_jsd_matrix_parallel_identical():
    rng = np.random.default_rng(1)
    p = rng.dirichlet(np.ones(8), size=300)
    d1 = bank.jsd_matrix(p, block=32, workers=1)
    d4 = bank.jsd_matrix(p, block=32, workers=4)
    assert np.array_equal(d1, d4)


def test_parse_model_signature(tmp_path):
    # Minimal startle-model v1 with known coding hexamers, bg_bases, starts, context.
    hex_lines = [' '.join(['1.0'] * 16) for _ in range(256)]
    ctx_lines = ['1 2 3 4' for _ in range(45)] * 3
    text = '\n'.join([
        'startle-model v1',
        'table 11',
        'bg_bases 200 300 300 200',
        'hexamers_coding 4096',
        *hex_lines,
        'starts 80 15 5 100 100 100 1 1 1',
        'context 1',
        *ctx_lines,
    ]) + '\n'
    p = tmp_path / 'm.model'
    p.write_text(text)
    hex_c, motif, starts, gc = bank.parse_model_signature(p)
    assert hex_c.shape == (4096,)
    assert math.isclose(float(hex_c.sum()), 1.0, rel_tol=1e-9)
    assert motif.shape == (120,)
    # Equal chosen/upstream/downstream counts give zero log-odds everywhere.
    assert np.allclose(motif, 0.0)
    assert starts.shape == (3,)
    assert math.isclose(float(starts.sum()), 1.0, rel_tol=1e-9)
    assert math.isclose(gc, 0.6, rel_tol=1e-9)


def test_parse_bank_choices_in_fragments():
    from bench import fragments
    stderr = '\n'.join([
        'startle: contig=c1 len=1000 gc=0.500 model=t11_01 table=11 model_gc=0.510 dgc=0.010 ll=-1200.0',
        'startle: contig=c2 len=1000 gc=0.300 model=t4_00 table=4 model_gc=0.290 dgc=0.010 ll=-1100.0',
    ])
    res = fragments._parse_bank_choices(stderr, true_table=11)
    assert res == {'n_frags': 2, 'tbl_ok': 1, 'dgcs': [0.01, 0.01]}


def test_benchmark_families_holdout_regex():
    # Verify GTDB split suffixes (_A, _B, ...) map to held-out base families.
    for fam in ('Enterobacteriaceae_A', 'Microcystaceae_A', 'Bacillaceae_G', 'Haloarculaceae'):
        base = re.sub(r'_[A-Z]+$', '', fam)
        assert base in bank.BENCHMARK_FAMILIES
