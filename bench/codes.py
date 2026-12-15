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
