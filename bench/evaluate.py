"""Metrics: compare predicted genes with a Reference.

- 3' sensitivity / precision against the reference annotation;
- start accuracy on verified genes, conditional on the stop being predicted;
- signed offsets of wrong starts, in codons (positive: predicted start is
  upstream of the true one, i.e. the predicted gene is longer).
"""

from statistics import median

from . import gff
from .reference import Reference, five_prime_of, key_of

# Bump whenever the metrics change: it is passed to the Jug tasks, so cached
# evaluations are recomputed.
VERSION = 1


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

    n_ver = len(ref.verified)
    found = correct = upstream = downstream = partial = 0
    offsets = []
    for k, true5 in ref.verified.items():
        c = preds.get(k)
        if c is None:
            continue
        found += 1
        if c.start_partial:
            partial += 1
            continue
        p5 = five_prime_of(c, ref.seq_lengths)
        if p5 == true5:
            correct += 1
            continue
        off = start_offset(c.strand, p5, true5)
        if off % 3:
            raise AssertionError(f'Predicted and verified starts for {k} are not in frame ({off} bp)')
        off //= 3
        offsets.append(off)
        if off > 0:
            upstream += 1
        else:
            downstream += 1
    m.update({
        'n_verified': n_ver,
        'verified_stop_found': found,
        'verified_start_correct': correct,
        'verified_start_wrong_upstream': upstream,
        'verified_start_wrong_downstream': downstream,
        'verified_start_partial': partial,
        'start_acc': correct / found if found else float('nan'),
        'verified_sens_3p': found / n_ver if n_ver else float('nan'),
        'median_wrong_offset_codons': median(offsets) if offsets else float('nan'),
        'wrong_start_offsets_codons': offsets,
    })
    return m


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
