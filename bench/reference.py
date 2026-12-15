"""Reference genes (for 3' ends) and start sets (for 5' ends).

The reference annotation (RefSeq or similar) is used only to judge which
stops are real genes. Its starts are never used for evaluation: they mostly
come from Prodigal or GeneMarkS-2 themselves. Starts are evaluated against
the experimentally verified set and, separately, against a "silver" set
(StartLink+: homology-based starts that agree with GeneMarkS-2). The silver
set is partly derived from a competing tool, so it is never pooled with the
verified set.

Genes that no caller in scope can be expected to predict are excluded from the
reference and counted per reason, so the exclusions stay visible:
pseudogenes, partial genes, joined features, programmed frameshifts and
translational exceptions (selenocysteine, pyrrolysine), and anything whose
sequence is not a clean ORF (length not a multiple of 3, no stop codon at the
3' end, in-frame stop codon inside).
"""

from collections import Counter
from dataclasses import dataclass, field

from . import codes, gff, seqio

Key = tuple[str, str, int]   # (seqid, strand, 3' coordinate)

# Bump whenever the logic in this module changes: it is passed to the Jug
# task, so cached references are recomputed.
VERSION = 4


@dataclass
class Reference:
    genome_id: str
    table: int
    seq_lengths: dict[str, int]
    gc: float
    genes: dict[Key, int] = field(default_factory=dict)      # 3' key -> 5' coordinate
    excluded: dict[Key, str] = field(default_factory=dict)   # 3' key -> reason
    verified: dict[Key, int] = field(default_factory=dict)   # 3' key -> verified 5' coordinate
    silver: dict[Key, int] = field(default_factory=dict)     # 3' key -> StartLink+ 5' coordinate
    stats: dict[str, int] = field(default_factory=dict)


def normalize(pos: int, length: int | None) -> int:
    """Map a coordinate past the end of a circular sequence back into 1..length."""
    if length is None or pos <= length:
        return pos
    return (pos - 1) % length + 1


def key_of(c: gff.CDS, seq_lengths: dict[str, int] | None = None) -> Key:
    n = seq_lengths.get(c.seqid) if seq_lengths else None
    return (c.seqid, c.strand, normalize(c.three_prime, n))


def five_prime_of(c: gff.CDS, seq_lengths: dict[str, int] | None = None) -> int:
    n = seq_lengths.get(c.seqid) if seq_lengths else None
    return normalize(c.five_prime, n)


_EXCEPTION_KEYS = ('transl_except', 'exception', 'ribosomal_slippage')


def annotation_problem(c: gff.CDS) -> str | None:
    """Reason to exclude a CDS based on its annotation alone, or None."""
    a = c.attrs
    if a.get('pseudo', '').lower() == 'true' or 'pseudogene' in a:
        return 'pseudo'
    if c.start_partial or c.stop_partial:
        return 'partial'
    for k in _EXCEPTION_KEYS:
        if k in a:
            return 'translational_exception'
    return None


def sequence_problem(seqs: dict[str, str], c: gff.CDS, table: int) -> str | None:
    """Reason why the CDS sequence is not a clean ORF under `table`, or None."""
    if c.seqid not in seqs:
        return 'unknown_seqid'
    if c.length % 3:
        return 'length_not_multiple_of_3'
    try:
        s = seqio.extract(seqs[c.seqid], c.left, c.right, c.strand)
    except ValueError:
        return 'bad_coordinates'
    stops = codes.stops(table)
    if s[-3:] not in stops:
        return 'no_stop_codon'
    if any(s[i:i + 3] in stops for i in range(0, len(s) - 3, 3)):
        return 'internal_stop'
    return None


def _feature_id(c: gff.CDS) -> tuple[str, str] | None:
    """Feature identity for detecting joined features (several lines, one ID).

    Keyed on the seqid as well: old PTT-derived files restart their ``id``
    numbering on each replicon.
    """
    fid = c.attrs.get('ID') or c.attrs.get('id')
    return None if fid is None else (c.seqid, fid)


def _load_starts(path, seqs: dict[str, str], lengths: dict[str, int], table: int,
                 ref: Reference, prefix: str) -> dict[Key, int]:
    """Load a start set (verified or silver) into {3' key: 5' coordinate}, recording stats."""
    starts: dict[Key, int] = {}
    excluded: Counter = Counter()
    cds = gff.read_cds(path)
    for c in cds:
        reason = annotation_problem(c) or sequence_problem(seqs, c, table)
        if reason is None:
            s = seqio.extract(seqs[c.seqid], c.left, c.right, c.strand)
            declared = c.attrs.get('start_codon')
            if declared is not None and s[:3] != declared.upper():
                reason = 'start_codon_mismatch'
        k = key_of(c, lengths)
        if reason is None and k in starts:
            reason = 'duplicate_stop'
        if reason is not None:
            excluded[reason] += 1
            continue
        starts[k] = five_prime_of(c, lengths)
    ref.stats[f'{prefix}_cds'] = len(cds)
    ref.stats[f'{prefix}_included'] = len(starts)
    for reason, n in sorted(excluded.items()):
        ref.stats[f'{prefix}_excluded_{reason}'] = n
    # How the start set relates to the reference annotation: useful to spot
    # coordinate-system mismatches between the two files.
    if ref.stats.get('reference_cds') is not None:
        ref.stats[f'{prefix}_stop_in_reference'] = sum(k in ref.genes for k in starts)
        ref.stats[f'{prefix}_start_equals_reference'] = sum(ref.genes.get(k) == v for k, v in starts.items())
    return starts


def load_reference(genome_id: str, genome_fna, reference_gff, verified_gff, table: int,
                   silver_gff=None) -> Reference:
    seqs = seqio.read_fasta(genome_fna)
    lengths = {k: len(v) for k, v in seqs.items()}
    ref = Reference(genome_id=genome_id, table=table, seq_lengths=lengths, gc=seqio.gc_content(seqs))
    excluded: Counter = Counter()

    if reference_gff is not None:
        cds = gff.read_cds(reference_gff)
        id_counts = Counter(i for i in map(_feature_id, cds) if i is not None)
        for c in cds:
            k = key_of(c, lengths)
            fid = _feature_id(c)
            reason = 'joined' if fid is not None and id_counts[fid] > 1 else None
            reason = reason or annotation_problem(c) or sequence_problem(seqs, c, table)
            if reason is None and k in ref.genes:
                reason = 'duplicate_stop'
            if reason is not None:
                excluded[reason] += 1
                # An excluded gene still marks its stop as "not a false positive".
                ref.excluded.setdefault(k, reason)
                continue
            ref.genes[k] = five_prime_of(c, lengths)
        # A stop may appear both as an included and an excluded gene (e.g. a
        # duplicate entry); it counts as included.
        for k in ref.genes:
            ref.excluded.pop(k, None)
        ref.stats['reference_cds'] = len(cds)
        ref.stats['reference_included'] = len(ref.genes)
        for reason, n in sorted(excluded.items()):
            ref.stats[f'reference_excluded_{reason}'] = n

    if verified_gff is not None:
        ref.verified = _load_starts(verified_gff, seqs, lengths, table, ref, 'verified')
    if silver_gff is not None:
        ref.silver = _load_starts(silver_gff, seqs, lengths, table, ref, 'silver')
    return ref


def stop_list(ref: Reference) -> list[Key]:
    """Stops given to a gene caller in oracle-stop mode, sorted.

    Every included reference gene plus the verified and silver genes, so that
    a model sees all the real genes (e.g. for self-training) even though only
    the verified and silver starts are scored. Excluded reference genes are
    left out: they are not clean ORFs.
    """
    return sorted(set(ref.genes) | set(ref.verified) | set(ref.silver))


def write_stop_list(ref: Reference, path) -> None:
    """Write `stop_list(ref)` as the TSV that oracle-stop callers read:
    seqid, strand, 1-based coordinate of the stop codon's last base (the 3'
    key: GFF end on +, GFF start on -)."""
    with open(path, 'w') as f:
        f.write('# seqid\tstrand\tstop\n')
        for seqid, strand, pos in stop_list(ref):
            f.write(f'{seqid}\t{strand}\t{pos}\n')
