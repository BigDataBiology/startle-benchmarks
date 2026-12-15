"""Parsing CDS features from GFF and the gene coordinate model.

A gene is identified by its 3' end: ``(seqid, strand, stop)``, where ``stop``
is the last base of the stop codon. On '+' that is the GFF ``end``, on '-' the
GFF ``start``. The start (5' end, first base of the start codon) is the other
coordinate. All coordinates are 1-based inclusive, as in GFF.
"""

from dataclasses import dataclass, field


@dataclass(frozen=True)
class CDS:
    seqid: str
    left: int          # GFF column 4
    right: int         # GFF column 5
    strand: str        # '+' or '-'
    attrs: dict = field(default_factory=dict, compare=False, hash=False)
    start_partial: bool = False   # 5' end runs off the sequence (no real start)
    stop_partial: bool = False    # 3' end runs off the sequence (no real stop)

    @property
    def five_prime(self) -> int:
        return self.left if self.strand == '+' else self.right

    @property
    def three_prime(self) -> int:
        return self.right if self.strand == '+' else self.left

    @property
    def length(self) -> int:
        return self.right - self.left + 1


def parse_attributes(text: str) -> dict:
    """Parse GFF3 attributes; tolerate malformed fields (they are skipped).

    Also accepts GTF-like space-separated ``key=value`` fields, as used in the
    StartLink verified-start files.
    """
    attrs = {}
    if text == '.' or not text:
        return attrs
    parts = []
    for part in text.split(';'):
        tokens = part.split()
        if len(tokens) > 1 and all('=' in t for t in tokens):
            parts.extend(tokens)      # 'gene_id=thrA start_codon=ATG'
        else:
            parts.append(part)        # 'product=DNA gyrase subunit A'
    for part in parts:
        if '=' in part:
            k, v = part.split('=', 1)
            k = k.strip()
            if k and k not in attrs:
                attrs[k] = v.strip()
    return attrs


def _partial_flags(strand: str, attrs: dict) -> tuple[bool, bool]:
    """Return (start_partial, stop_partial) from the attributes.

    Prodigal writes ``partial=XY``, where X (Y) is 1 if the gene runs off the
    left (right) edge of the sequence. NCBI writes ``partial=true`` together
    with ``start_range``/``end_range``.
    """
    p = attrs.get('partial')
    if p is None:
        return False, False
    if len(p) == 2 and set(p) <= {'0', '1'}:
        left, right = p[0] == '1', p[1] == '1'
        return (left, right) if strand == '+' else (right, left)
    if p.lower() == 'true':
        left = 'start_range' in attrs
        right = 'end_range' in attrs
        if not (left or right):
            return True, True
        return (left, right) if strand == '+' else (right, left)
    return False, False


def read_cds(path, feature_types=('CDS',)) -> list[CDS]:
    """Read all CDS features from a GFF file, in file order."""
    out = []
    with open(path) as f:
        for line in f:
            if line.startswith('##FASTA'):
                break
            if not line.strip() or line.startswith('#'):
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 9:
                raise ValueError(f'Malformed GFF line in {path}: {line!r}')
            seqid, _source, ftype, start, end, _score, strand, _phase, attrs = fields[:9]
            if ftype not in feature_types:
                continue
            if strand not in '+-' or len(strand) != 1:
                raise ValueError(f'CDS without a strand in {path}: {line!r}')
            attrs = parse_attributes(attrs)
            sp, tp = _partial_flags(strand, attrs)
            out.append(CDS(seqid, int(start), int(end), strand, attrs, sp, tp))
    return out
