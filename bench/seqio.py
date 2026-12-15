"""Minimal sequence handling: FASTA reading and coordinate extraction."""

import gzip
from pathlib import Path

_COMPLEMENT = str.maketrans('ACGTNacgtnRYKMSWBDHVrykmswbdhv', 'TGCANtgcanYRMKSWVHDByrmkswvhdb')


def _open(path):
    path = Path(path)
    if path.suffix == '.gz':
        return gzip.open(path, 'rt')
    return open(path)


def read_fasta(path) -> dict[str, str]:
    """Read a FASTA file into {id: upper-case sequence}; id is the first word of the header."""
    seqs: dict[str, str] = {}
    name = None
    chunks: list[str] = []
    with _open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if name is not None:
                    seqs[name] = ''.join(chunks).upper()
                name = line[1:].split()[0]
                if name in seqs:
                    raise ValueError(f'Duplicate sequence id {name!r} in {path}')
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        seqs[name] = ''.join(chunks).upper()
    return seqs


def revcomp(s: str) -> str:
    return s.translate(_COMPLEMENT)[::-1]


def extract(seq: str, left: int, right: int, strand: str) -> str:
    """Return seq[left..right] (1-based, inclusive), reverse-complemented on '-'.

    ``right`` may exceed ``len(seq)`` for features spanning the origin of a
    circular replicon (as NCBI writes them); the sequence then wraps around.
    """
    n = len(seq)
    if not (1 <= left <= right) or left > n or right - left + 1 > n:
        raise ValueError(f'Invalid coordinates {left}..{right} on sequence of length {n}')
    if right <= n:
        s = seq[left - 1:right]
    else:
        s = seq[left - 1:] + seq[:right - n]
    return revcomp(s) if strand == '-' else s


def gc_content(seqs: dict[str, str]) -> float:
    gc = at = 0
    for s in seqs.values():
        g = s.count('G') + s.count('C')
        gc += g
        at += s.count('A') + s.count('T')
    return gc / (gc + at) if gc + at else float('nan')
