"""Evaluator and reference loading on hand-made toy genomes.

Covers both strands, a gene spanning the origin of a circular replicon,
contig-edge (partial) predictions and the exclusion rules.
"""

import pytest

from bench import gff, reference, seqio
from bench.evaluate import (OVERLAP_MIN_BP, Intervals, classify_overlap, compare, error_breakdown,
                            evaluate, gene_interval, predictions_by_stop, start_offset)
from bench.reference import Reference

# A toy contig, built so coordinates are easy to check by hand.
#   gene P (+):  ATG AAA AAA TAA            at 11..22 (start 11, stop 22)
#                with an upstream in-frame GTG at 5..7: alternative start 5
#   gene M (-):  revcomp(ATG CCC TGA) = TCA GGG CAT  at 31..39 (start 39, stop 31)
#   gene X (+):  ATG TAA AAA TAG  at 41..52: internal stop -> excluded
P = 'ATGAAAAAATAA'
M = seqio.revcomp('ATGCCCTGA')
X = 'ATGTAAAAATAG'
CONTIG = 'CCCC' + 'GTG' + 'CCC' + P + 'CCCCCCCC' + M + 'C' + X + 'CCCCCCCC'
assert CONTIG[10:22] == P and CONTIG[30:39] == M and CONTIG[40:52] == X

# A circular replicon whose gene spans the origin:  ...ATGAA | ATAG...
#   NCBI-style coordinates: left = len-4, right = len+4 (> len).
CIRC = 'ATAG' + 'C' * 20 + 'ATGAA'
CIRC_LEN = len(CIRC)


def write(tmp_path, name, text):
    p = tmp_path / name
    p.write_text(text)
    return p


def gff_line(seqid, left, right, strand, attrs='.'):
    return f'{seqid}\ttest\tCDS\t{left}\t{right}\t.\t{strand}\t0\t{attrs}\n'


@pytest.fixture
def ref(tmp_path):
    fna = write(tmp_path, 'g.fna', f'>c1 toy\n{CONTIG}\n>circ\n{CIRC}\n')
    refgff = write(tmp_path, 'ref.gff', ''.join([
        '##gff-version 3\n',
        gff_line('c1', 11, 22, '+', 'ID=p'),
        gff_line('c1', 31, 39, '-', 'ID=m'),
        gff_line('c1', 41, 52, '+', 'ID=x'),                        # internal stop
        gff_line('c1', 1, 9, '+', 'ID=ps;pseudo=true'),            # pseudogene
        gff_line('circ', CIRC_LEN - 4, CIRC_LEN + 4, '+', 'ID=o'),  # spans origin
    ]))
    vergff = write(tmp_path, 'ver.gff', ''.join([
        gff_line('c1', 11, 22, '+', 'gene_id=p start_codon=ATG'),
        gff_line('c1', 31, 39, '-', 'gene_id=m start_codon=ATG'),
        gff_line('c1', 41, 52, '+', 'gene_id=x start_codon=ATG'),   # internal stop
    ]))
    return reference.load_reference('toy', fna, refgff, vergff, 11)


def test_extract_wraps_and_reverse_complements():
    assert seqio.extract(CONTIG, 11, 22, '+') == P
    assert seqio.extract(CONTIG, 31, 39, '-') == 'ATGCCCTGA'
    assert seqio.extract(CIRC, CIRC_LEN - 4, CIRC_LEN + 4, '+') == 'ATGAAATAG'


def test_reference_loading(ref):
    assert ref.genes == {
        ('c1', '+', 22): 11,
        ('c1', '-', 31): 39,
        ('circ', '+', 4): CIRC_LEN - 4,   # 3' end normalized past the origin
    }
    assert ref.excluded[('c1', '+', 52)] == 'internal_stop'
    assert ref.excluded[('c1', '+', 9)] == 'pseudo'
    assert ref.stats['reference_excluded_internal_stop'] == 1
    assert ref.stats['reference_excluded_pseudo'] == 1
    assert ref.verified == {('c1', '+', 22): 11, ('c1', '-', 31): 39}
    assert ref.stats['verified_excluded_internal_stop'] == 1
    assert ref.stats['verified_stop_in_reference'] == 2


def test_start_codon_mismatch_is_excluded(tmp_path):
    fna = write(tmp_path, 'g.fna', f'>c1\n{CONTIG}\n')
    vergff = write(tmp_path, 'ver.gff', gff_line('c1', 11, 22, '+', 'gene_id=p start_codon=GTG'))
    r = reference.load_reference('toy', fna, None, vergff, 11)
    assert r.verified == {}
    assert r.stats['verified_excluded_start_codon_mismatch'] == 1


def test_joined_features_are_excluded(tmp_path):
    fna = write(tmp_path, 'g.fna', f'>c1\n{CONTIG}\n')
    refgff = write(tmp_path, 'ref.gff', gff_line('c1', 11, 16, '+', 'ID=j') + gff_line('c1', 17, 22, '+', 'ID=j'))
    r = reference.load_reference('toy', fna, refgff, None, 11)
    assert r.genes == {}
    assert r.stats['reference_excluded_joined'] == 2


def test_same_id_on_different_replicons_is_not_joined(tmp_path):
    # Old PTT-derived files restart their id numbering on each replicon.
    fna = write(tmp_path, 'g.fna', f'>c1\n{CONTIG}\n>c2\n{CONTIG}\n')
    refgff = write(tmp_path, 'ref.gff', gff_line('c1', 11, 22, '+', 'id=1') + gff_line('c2', 11, 22, '+', 'id=1'))
    r = reference.load_reference('toy', fna, refgff, None, 11)
    assert len(r.genes) == 2


def test_table_4_reads_through_tga(tmp_path):
    # Under table 4, TGA is Trp: the '-' gene M (ending in TGA) has no stop.
    fna = write(tmp_path, 'g.fna', f'>c1\n{CONTIG}\n')
    refgff = write(tmp_path, 'ref.gff', gff_line('c1', 31, 39, '-', 'ID=m'))
    r = reference.load_reference('toy', fna, refgff, None, 4)
    assert r.genes == {}
    assert r.stats['reference_excluded_no_stop_codon'] == 1


def cds(seqid, left, right, strand, partial='00'):
    return gff.CDS(seqid, left, right, strand, {'partial': partial},
                   *gff._partial_flags(strand, {'partial': partial}))


def test_perfect_prediction(ref):
    preds = [cds('c1', 11, 22, '+'), cds('c1', 31, 39, '-'), cds('circ', CIRC_LEN - 4, CIRC_LEN + 4, '+')]
    m = evaluate(preds, ref)
    assert m['sens_3p'] == 1.0 and m['prec_3p'] == 1.0
    assert m['verified_stop_found'] == 2 and m['start_acc'] == 1.0


def test_wrong_start_upstream_on_plus_strand(ref):
    # Start at the upstream GTG (5) instead of 11: 2 codons upstream.
    m = evaluate([cds('c1', 5, 22, '+')], ref)
    assert m['verified_stop_found'] == 1 and m['verified_start_correct'] == 0
    assert m['wrong_start_offsets_codons'] == [2]
    assert m['verified_start_too_long'] == 1
    assert m['verified_start_too_short'] == 0


def test_wrong_start_on_minus_strand(ref):
    # On '-', the start is the GFF end: 42 is upstream (1 codon), 36 downstream.
    assert evaluate([cds('c1', 31, 42, '-')], ref)['wrong_start_offsets_codons'] == [1]
    assert evaluate([cds('c1', 31, 36, '-')], ref)['wrong_start_offsets_codons'] == [-1]


def test_start_offset_sign():
    assert start_offset('+', predicted=5, true=11) == 6
    assert start_offset('-', predicted=45, true=39) == 6


def test_partial_start_is_not_a_correct_start(ref):
    # A gene running off the left edge of the contig, with the right stop.
    m = evaluate([cds('c1', 2, 22, '+', partial='10')], ref)
    assert m['verified_stop_found'] == 1
    assert m['verified_start_partial'] == 1
    assert m['verified_start_correct'] == 0


def test_false_positive_and_excluded_predictions(ref):
    preds = [
        cds('c1', 11, 22, '+'),
        cds('c1', 41, 52, '+'),   # on an excluded reference gene: not a false positive
        cds('c1', 60, 80, '+'),   # false positive
    ]
    m = evaluate(preds, ref)
    assert m['ref_3p_tp'] == 1
    assert m['n_pred_on_excluded_ref'] == 1
    assert m['prec_3p'] == 0.5
    assert m['sens_3p'] == pytest.approx(1 / 3)


def test_wrong_start_too_short_and_stop_missed(ref):
    # '-' gene M predicted 1 codon short; '+' gene P not predicted at all.
    m = evaluate([cds('c1', 31, 36, '-')], ref)
    assert m['verified_start_too_short'] == 1 and m['verified_start_too_long'] == 0
    assert m['verified_stop_missed'] == 1


def test_classify_overlap():
    assert classify_overlap('+', None, 0) == 'no_overlap'
    assert classify_overlap('+', '+', OVERLAP_MIN_BP) == 'no_overlap'   # boundary overlap only
    assert classify_overlap('+', '+', OVERLAP_MIN_BP + 1) == 'same_strand'
    assert classify_overlap('+', '-', 500) == 'opposite_strand'


def test_intervals_best_overlap():
    iv = Intervals([('s', 100, 400, '+'), ('s', 350, 1000, '-'), ('s', 5000, 9000, '+')])
    assert iv.best('s', 360, 420) == ('-', 61)          # 61 bp with the '-' gene beats 41 with '+'
    assert iv.best('s', 1001, 4999) == (None, 0)
    assert iv.best('s', 8000, 8100) == ('+', 101)       # found although it starts far to the left
    assert iv.best('other', 1, 10) == (None, 0)


def test_gene_interval_across_origin():
    assert gene_interval('c', '+', 4, 26, {'c': 29}) == ('c', 26, 33, '+')
    assert gene_interval('c', '-', 26, 4, {'c': 29}) == ('c', 26, 33, '-')
    assert gene_interval('c', '-', 31, 39, {'c': 100}) == ('c', 31, 39, '-')


def test_error_breakdown():
    # Two long reference genes; prediction errors around them.
    ref = Reference('toy', 11, {'s': 20000}, 0.5)
    ref.genes = {('s', '+', 1000): 101,       # gene A, + strand, 101..1000
                 ('s', '-', 3001): 3900,      # gene B, - strand, 3001..3900
                 ('s', '+', 6000): 5101}      # gene C, + strand, 5101..6000
    ref.excluded = {('s', '+', 12000): 'pseudo'}
    preds = [
        cds('s', 101, 1000, '+'),             # A: correct
        cds('s', 3100, 3800, '+'),            # B missed; a '+' gene in its place
        cds('s', 5000, 5200, '-'),            # C missed; overlaps C by 100 bp, opposite strand
        cds('s', 8000, 8500, '+'),            # FP, nothing there
        cds('s', 11000, 12000, '+'),          # on an excluded gene: not an FP
        cds('s', 19900, 20000, '+', '01'),    # FP at the contig edge
    ]
    m = error_breakdown(predictions_by_stop(preds)[0], ref)
    assert m['n_missed'] == 2
    assert (m['missed_opposite_strand'], m['missed_same_strand'], m['missed_no_overlap']) == (2, 0, 0)
    assert m['n_fp'] == 4
    assert m['fp_opposite_strand'] == 2       # 3100..3800 (+) inside B (-); 5000..5200 (-) on C (+)
    assert m['fp_no_overlap'] == 1
    assert m['fp_edge_partial'] == 1
    assert m['fp_same_strand'] == 0


def test_error_breakdown_same_strand_and_boundary_overlap():
    ref = Reference('toy', 11, {'s': 20000}, 0.5)
    ref.genes = {('s', '+', 1000): 101}
    # Same strand, other frame, mostly inside A: A is missed, the prediction is an FP.
    m = error_breakdown(predictions_by_stop([cds('s', 202, 900, '+')])[0], ref)
    assert m['missed_same_strand'] == 1 and m['fp_same_strand'] == 1
    # A neighbour overlapping A's end by only 4 bp does not count as overlapping.
    m = error_breakdown(predictions_by_stop([cds('s', 997, 1500, '+')])[0], ref)
    assert m['missed_no_overlap'] == 1 and m['fp_no_overlap'] == 1


def test_evaluate_includes_breakdown(ref):
    m = evaluate([cds('c1', 11, 22, '+'), cds('c1', 60, 80, '+')], ref)
    assert m['n_missed'] == 2 and m['n_fp'] == 1
    assert m['n_missed'] == m['n_ref'] - m['ref_3p_tp']


def test_prodigal_partial_flags():
    assert gff._partial_flags('+', {'partial': '10'}) == (True, False)
    assert gff._partial_flags('-', {'partial': '10'}) == (False, True)
    assert gff._partial_flags('-', {'partial': '01'}) == (True, False)


def test_parse_attributes():
    assert gff.parse_attributes('gene_id=thrA start_codon=ATG') == {'gene_id': 'thrA', 'start_codon': 'ATG'}
    a = gff.parse_attributes('ID=cds0;product=DNA gyrase subunit A;partial=00')
    assert a == {'ID': 'cds0', 'product': 'DNA gyrase subunit A', 'partial': '00'}
    assert gff.parse_attributes('id=1;len=66;cog=-; thrL b0001 - thr operon')['id'] == '1'


def test_compare():
    a = [cds('c1', 11, 22, '+'), cds('c1', 31, 39, '-')]
    b = [cds('c1', 5, 22, '+'), cds('c1', 31, 39, '-'), cds('c1', 60, 80, '+')]
    c = compare(a, b)
    assert c['identical_genes'] == 1
    assert c['same_stop_different_start'] == 1
    assert c['only_b'] == 2


def test_read_cds(tmp_path):
    p = write(tmp_path, 'p.gff', '##gff-version 3\n# comment\n'
              + 'c1\tProdigal\tCDS\t2\t22\t5.0\t+\t0\tID=1_1;partial=10;start_type=Edge\n'
              + 'c1\tProdigal\tgene\t2\t22\t.\t+\t.\tID=g\n')
    (c,) = gff.read_cds(p)
    assert (c.left, c.right, c.five_prime, c.three_prime) == (2, 22, 2, 22)
    assert c.start_partial and not c.stop_partial


def test_silver_starts_are_scored_separately(tmp_path):
    fna = write(tmp_path, 'g.fna', f'>c1\n{CONTIG}\n')
    vergff = write(tmp_path, 'ver.gff', gff_line('c1', 31, 39, '-', 'gene_id=m'))
    # StartLink+ files are GTF-like: 'gene_id 1; gene_type native;'
    silgff = write(tmp_path, 'sil.gff', gff_line('c1', 5, 22, '+', 'gene_id 1; gene_type native;'))
    r = reference.load_reference('toy', fna, None, vergff, 11, silver_gff=silgff)
    assert r.verified == {('c1', '-', 31): 39}
    assert r.silver == {('c1', '+', 22): 5}
    assert r.stats['silver_included'] == 1
    m = evaluate([cds('c1', 11, 22, '+'), cds('c1', 31, 39, '-')], r)
    assert m['n_verified'] == 1 and m['start_acc'] == 1.0
    assert m['n_silver'] == 1 and m['silver_start_acc'] == 0.0
    assert m['silver_wrong_start_offsets_codons'] == [-2]


def test_no_silver_metrics_without_silver_set(ref):
    assert 'n_silver' not in evaluate([cds('c1', 11, 22, '+')], ref)


def test_stop_list(ref, tmp_path):
    # Included reference genes (the origin-spanning one keyed at its
    # normalized stop) plus verified ones; excluded genes are left out.
    assert reference.stop_list(ref) == [('c1', '+', 22), ('c1', '-', 31), ('circ', '+', 4)]
    ref.silver = {('c1', '+', 100): 90}
    out = tmp_path / 'stops.tsv'
    reference.write_stop_list(ref, out)
    assert out.read_text() == ('# seqid\tstrand\tstop\n'
                               'c1\t+\t22\nc1\t+\t100\nc1\t-\t31\ncirc\t+\t4\n')
