"""Metrics: compare predicted genes with a Reference.

- 3' sensitivity / precision against the reference annotation;
- start accuracy on verified genes, conditional on the stop being predicted;
- the same start metrics on the silver (StartLink+) set, under a ``silver_``
  prefix and never pooled with the verified ones;
- signed offsets of wrong starts, in codons (positive: predicted start is
  upstream of the true one, i.e. the predicted gene is longer);
- an error breakdown: missed reference genes and false-positive predictions,
  each classified by what lies at the same place on the other side (see
  ``classify_overlap``); wrong starts split into too long / too short.
"""

from bisect import bisect_left
from collections import Counter
from statistics import median

from . import gff
from .reference import Reference, five_prime_of, key_of

# Bump whenever the metrics change: it is passed to the Jug tasks, so cached
# evaluations are recomputed.
VERSION = 3

# Two genes "overlap", for the error breakdown, only if they share more than
# this many bp. Neighbouring genes routinely overlap by a few bp (e.g. ATGA),
# and Prodigal allows same-strand overlaps up to 60 bp; such overlaps do not
# mean one gene was predicted *instead of* the other.
OVERLAP_MIN_BP = 60

OVERLAP_CATEGORIES = ('no_overlap', 'same_strand', 'opposite_strand')


def predictions_by_stop(cds: list[gff.CDS], seq_lengths=None) -> tuple[dict, int]:
    """{3' key: CDS}; also returns how many predictions shared a stop with an earlier one."""
    out = {}
    dup = 0
    for c in cds:
        k = key_of(c, seq_lengths)
        if k in out:
            dup += 1
            continue
        out[k] = c
    return out, dup


def start_offset(strand: str, predicted: int, true: int) -> int:
    """Signed offset in bp; positive when the predicted start is upstream of the true one."""
    return true - predicted if strand == '+' else predicted - true


class Intervals:
    """Genes as (left, right, strand) intervals on each seqid, for overlap queries.

    A gene spanning the origin of a circular replicon is stored with
    ``right > seqlen``; overlaps across the origin are therefore only found
    from the left side. This is rare enough not to matter for the breakdown.
    """

    def __init__(self, genes):
        by_seq: dict[str, list] = {}
        for seqid, left, right, strand in genes:
            by_seq.setdefault(seqid, []).append((left, right, strand))
        self._by_seq = {}
        for seqid, ivs in by_seq.items():
            ivs.sort()
            self._by_seq[seqid] = ([iv[0] for iv in ivs], ivs, max(r - l + 1 for l, r, _ in ivs))

    def best(self, seqid: str, left: int, right: int) -> tuple[str | None, int]:
        """Strand of the gene sharing the most bp with [left, right], and that overlap."""
        if seqid not in self._by_seq:
            return None, 0
        lefts, ivs, max_len = self._by_seq[seqid]
        best_strand, best_bp = None, 0
        for i in range(bisect_left(lefts, left - max_len + 1), len(ivs)):
            l, r, strand = ivs[i]
            if l > right:
                break
            bp = min(r, right) - max(l, left) + 1
            if bp > best_bp:
                best_strand, best_bp = strand, bp
        return best_strand, best_bp


def gene_interval(seqid: str, strand: str, three: int, five: int, seq_lengths) -> tuple:
    """(seqid, left, right, strand) from normalized 3'/5' coordinates."""
    left, right = (five, three) if strand == '+' else (three, five)
    if left > right:   # spans the origin
        right += seq_lengths[seqid]
    return seqid, left, right, strand


def classify_overlap(strand: str, other_strand: str | None, bp: int) -> str:
    """Where a gene stands relative to the best-overlapping gene on the other side.

    For a missed reference gene the other side is the predictions (what was
    predicted there instead); for a false positive it is the reference genes.

    - ``no_overlap``: nothing overlaps by more than OVERLAP_MIN_BP;
    - ``same_strand``: the overlapping gene is on the same strand, so in
      another frame (or with another stop);
    - ``opposite_strand``: the overlapping gene is on the other strand.
    """
    if other_strand is None or bp <= OVERLAP_MIN_BP:
        return 'no_overlap'
    return 'same_strand' if other_strand == strand else 'opposite_strand'


def error_breakdown(preds: dict, ref: Reference) -> dict:
    """Classify missed reference genes and false-positive predictions.

    `preds` is {3' key: CDS}, as returned by predictions_by_stop.
    """
    L = ref.seq_lengths
    ref_iv = Intervals(gene_interval(*k, five, L) for k, five in ref.genes.items())
    pred_iv = Intervals((c.seqid, c.left, c.right, c.strand) for c in preds.values())

    missed: Counter = Counter()
    missed_len = []
    for k, five in ref.genes.items():
        if k in preds:
            continue
        seqid, left, right, strand = gene_interval(*k, five, L)
        missed[classify_overlap(strand, *pred_iv.best(seqid, left, right))] += 1
        missed_len.append(right - left + 1)

    fp: Counter = Counter()
    fp_len = []
    for k, c in preds.items():
        if k in ref.genes or k in ref.excluded:
            continue
        if c.start_partial or c.stop_partial:
            cat = 'edge_partial'
        else:
            cat = classify_overlap(c.strand, *ref_iv.best(c.seqid, c.left, c.right))
        fp[cat] += 1
        fp_len.append(c.length)

    m = {'n_missed': len(missed_len)}
    m.update({f'missed_{cat}': missed[cat] for cat in OVERLAP_CATEGORIES})
    m['missed_median_len'] = median(missed_len) if missed_len else float('nan')
    m['n_fp'] = len(fp_len)
    m.update({f'fp_{cat}': fp[cat] for cat in (*OVERLAP_CATEGORIES, 'edge_partial')})
    m['fp_median_len'] = median(fp_len) if fp_len else float('nan')
    return m


def evaluate(cds: list[gff.CDS], ref: Reference) -> dict:
    preds, dup = predictions_by_stop(cds, ref.seq_lengths)
    pred_keys = set(preds)
    ref_keys = set(ref.genes)
    tp = len(pred_keys & ref_keys)
    on_excluded = len(pred_keys & set(ref.excluded))
    scored_preds = len(pred_keys) - on_excluded

    m = {
        'n_pred': len(cds),
        'n_pred_duplicate_stop': dup,
        'n_pred_start_partial': sum(c.start_partial for c in cds),
        'n_pred_stop_partial': sum(c.stop_partial for c in cds),
        'n_ref': len(ref_keys),
        'n_pred_on_excluded_ref': on_excluded,
        'ref_3p_tp': tp,
        'sens_3p': tp / len(ref_keys) if ref_keys else float('nan'),
        'prec_3p': tp / scored_preds if scored_preds else float('nan'),
    }
    if ref_keys:
        m.update(error_breakdown(preds, ref))

    m.update(start_metrics(preds, ref.verified, ref.seq_lengths, 'verified'))
    m['start_acc'] = m.pop('verified_start_acc')
    m['median_wrong_offset_codons'] = m.pop('verified_median_wrong_offset_codons')
    m['wrong_start_offsets_codons'] = m.pop('verified_wrong_start_offsets_codons')
    if ref.silver:
        m.update(start_metrics(preds, ref.silver, ref.seq_lengths, 'silver'))
    return m


def start_metrics(preds: dict, starts: dict, seq_lengths, prefix: str) -> dict:
    """Start accuracy against one start set, conditional on the stop being predicted."""
    found = correct = too_long = too_short = partial = 0
    offsets = []
    for k, true5 in starts.items():
        c = preds.get(k)
        if c is None:
            continue
        found += 1
        if c.start_partial:
            partial += 1
            continue
        p5 = five_prime_of(c, seq_lengths)
        if p5 == true5:
            correct += 1
            continue
        off = start_offset(c.strand, p5, true5)
        if off % 3:
            raise AssertionError(f'Predicted and {prefix} starts for {k} are not in frame ({off} bp)')
        off //= 3
        offsets.append(off)
        if off > 0:
            too_long += 1     # predicted start upstream of the true one
        else:
            too_short += 1
    n = len(starts)
    return {
        f'n_{prefix}': n,
        f'{prefix}_stop_found': found,
        f'{prefix}_stop_missed': n - found,
        f'{prefix}_start_correct': correct,
        f'{prefix}_start_too_long': too_long,
        f'{prefix}_start_too_short': too_short,
        f'{prefix}_start_partial': partial,
        f'{prefix}_start_acc': correct / found if found else float('nan'),
        f'{prefix}_sens_3p': found / n if n else float('nan'),
        f'{prefix}_median_wrong_offset_codons': median(offsets) if offsets else float('nan'),
        f'{prefix}_wrong_start_offsets_codons': offsets,
    }


def compare(a: list[gff.CDS], b: list[gff.CDS]) -> dict:
    """Agreement between two sets of predictions (e.g. prodigal vs pyrodigal)."""
    def genes(cds):
        return {(c.seqid, c.strand, c.left, c.right) for c in cds}

    def stops(cds):
        return {key_of(c) for c in cds}

    ga, gb = genes(a), genes(b)
    sa, sb = stops(a), stops(b)
    return {
        'n_a': len(a),
        'n_b': len(b),
        'identical_genes': len(ga & gb),
        'only_a': len(ga - gb),
        'only_b': len(gb - ga),
        'same_stop': len(sa & sb),
        'same_stop_different_start': len(sa & sb) - len(ga & gb),
    }
