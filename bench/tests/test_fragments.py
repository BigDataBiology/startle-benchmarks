"""Unit tests for bench/fragments.py: fragmentation, partial projection on both
strands, codon-boundary trimming, and scoring."""

from bench import fragments, gff


def _cds(seqid, strand, left, right, partial_l=False, partial_r=False):
    sp5, sp3 = (partial_l, partial_r) if strand == '+' else (partial_r, partial_l)
    return gff.CDS(seqid, left, right, strand, start_partial=sp5, stop_partial=sp3)


def test_fragment_tiling():
    frags = fragments.fragment_genome({'c1': 'A' * 2500, 'c2': 'C' * 400}, 1000)
    assert [(f.frag_id, f.start, f.end) for f in frags] == [
        ('c1__frag_0_1000', 0, 1000),
        ('c1__frag_1000_2000', 1000, 2000),
    ]


def test_project_gene_all_partial_cases_both_strands():
    fr = fragments.Fragment('f', 'c', 1000, 2000, 'A' * 1000)  # genomic 1-based [1001, 2000]

    # Complete gene on + and - inside fragment.
    g_plus = fragments.project_gene(fr, '+', 1101, 1400)
    assert (g_plus.left, g_plus.right, g_plus.start_partial, g_plus.stop_partial, g_plus.five_prime) == (101, 400, False, False, 101)
    assert g_plus.key == ('f', '+', 400)

    g_minus = fragments.project_gene(fr, '-', 1101, 1400)
    assert (g_minus.left, g_minus.right, g_minus.start_partial, g_minus.stop_partial, g_minus.five_prime) == (101, 400, False, False, 400)
    assert g_minus.key == ('f', '-', 101)

    # 5'-partial on + (starts at 900, ends at 1202 -> length 303, div by 3).
    # Genomic overlap [1001, 1202]; (1001 - 900) % 3 = 101 % 3 = 2 -> trim left by 1 to 1002 -> frag [2, 202].
    p5_plus = fragments.project_gene(fr, '+', 900, 1202)
    assert (p5_plus.left, p5_plus.right, p5_plus.start_partial, p5_plus.stop_partial, p5_plus.five_prime) == (2, 202, True, False, None)
    assert (p5_plus.right - p5_plus.left + 1) % 3 == 0
    assert p5_plus.key == ('f', '+', 202)

    # 3'-partial on + (starts at 1801, ends at 2202 -> length 402).
    # Genomic overlap [1801, 2000]; (2202 - 2000) % 3 = 202 % 3 = 1 -> trim right by 2 to 1998 -> frag [801, 998].
    p3_plus = fragments.project_gene(fr, '+', 1801, 2202)
    assert (p3_plus.left, p3_plus.right, p3_plus.start_partial, p3_plus.stop_partial, p3_plus.five_prime) == (801, 998, False, True, 801)
    assert (p3_plus.right - p3_plus.left + 1) % 3 == 0
    assert p3_plus.key == ('f', '+', '3p', 998)

    # 5'-partial on - (cut on RIGHT: g_left=1801, g_right=2202).
    p5_minus = fragments.project_gene(fr, '-', 1801, 2202)
    assert (p5_minus.left, p5_minus.right, p5_minus.start_partial, p5_minus.stop_partial, p5_minus.five_prime) == (801, 998, True, False, None)
    assert p5_minus.key == ('f', '-', 801)

    # 3'-partial on - (cut on LEFT: g_left=900, g_right=1202).
    p3_minus = fragments.project_gene(fr, '-', 900, 1202)
    assert (p3_minus.left, p3_minus.right, p3_minus.start_partial, p3_minus.stop_partial, p3_minus.five_prime) == (2, 202, False, True, 202)
    assert p3_minus.key == ('f', '-', '3p', 2)

    # Double-partial spanning the whole fragment: g_left=500, g_right=2500 (len 2001).
    # (1001-500)%3 = 501%3 = 0 -> ol=1001 (frag 1); (2500-2000)%3 = 500%3 = 2 -> or=1999 (frag 999).
    p11 = fragments.project_gene(fr, '+', 500, 2500)
    assert (p11.left, p11.right, p11.start_partial, p11.stop_partial, p11.five_prime) == (1, 999, True, True, None)
    assert p11.key == ('f', '+', '3p', 999)

    # Too short (< 90 bp) -> None.
    assert fragments.project_gene(fr, '+', 1950, 2249) is None


def test_score_fragments_counts():
    fr = fragments.Fragment('f', 'c', 0, 1000, 'A' * 1000)
    truth = fragments.project_intervals([fr], [
        ('c', '+', 101, 400),     # complete
        ('c', '+', 801, 1202),    # 3'-partial (trim right to 998)
        ('c', '-', 1, 999),       # complete (exact edges, not cut)
    ])
    preds = [
        _cds('f', '+', 104, 400),                      # right stop, start too short
        _cds('f', '+', 801, 998, partial_r=True),      # right 3'-partial + right start
        _cds('f', '-', 500, 700),                      # FP complete
    ]
    m = fragments.score_fragments(preds, truth)
    assert (m['n_truth'], m['n_truth_comp'], m['n_truth_part']) == (3, 2, 1)
    assert (m['tp'], m['tp_comp'], m['tp_part'], m['tp_p3']) == (2, 1, 1, 1)
    assert (m['fp'], m['fp_comp'], m['fp_part']) == (1, 1, 0)
    assert (m['st_found'], m['st_correct'], m['st_short'], m['st_long']) == (2, 1, 1, 0)
