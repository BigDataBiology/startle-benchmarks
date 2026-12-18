"""Translation tables, as data: stop codons and canonical start codons."""

STOPS = {
    11: frozenset({'TAA', 'TAG', 'TGA'}),
    4: frozenset({'TAA', 'TAG'}),    # TGA = Trp (Mycoplasma, Spiroplasma)
    25: frozenset({'TAA', 'TAG'}),   # TGA = Gly (SR1, Gracilibacteria)
}

STARTS = {
    11: frozenset({'ATG', 'GTG', 'TTG'}),
    4: frozenset({'ATG', 'GTG', 'TTG'}),
    25: frozenset({'ATG', 'GTG', 'TTG'}),
}


def stops(table: int) -> frozenset:
    try:
        return STOPS[table]
    except KeyError:
        raise ValueError(f'Unsupported translation table: {table}') from None


# The standard code (NCBI table 1/11), codons in TCAG order.
_BASES = 'TCAG'
_STANDARD = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
_CODONS = [a + b + c for a in _BASES for b in _BASES for c in _BASES]
_TRANSLATION = {
    11: dict(zip(_CODONS, _STANDARD)),
    4: {**dict(zip(_CODONS, _STANDARD)), 'TGA': 'W'},
    25: {**dict(zip(_CODONS, _STANDARD)), 'TGA': 'G'},
}


def translate(nt: str, table: int, complete_start: bool = True) -> str:
    """Translate an in-frame CDS as Prodigal writes it: a complete gene's
    first codon as M (whichever start codon it is), a stop as '*', a codon
    with an ambiguous base as X."""
    code = _TRANSLATION.get(table)
    if code is None:
        raise ValueError(f'Unsupported translation table: {table}')
    if len(nt) % 3:
        raise ValueError(f'CDS length {len(nt)} is not a multiple of 3')
    nt = nt.upper()
    aa = [code.get(nt[i:i + 3], 'X') for i in range(0, len(nt), 3)]
    if complete_start and aa:
        aa[0] = 'M'
    return ''.join(aa)
