import polars as pl

from bench import paths, spire


def _genomes():
    rows = []
    for i in range(40):   # 40 table-11 MAGs in 10 clusters
        rows.append((f'g{i:02d}', f'c{i % 10}', 'Firmicutes', 'Bacilli', 'Lactobacillales', 11))
    rows += [('m1', 'cm', 'Firmicutes', 'Bacilli', 'Mycoplasmatales', 4),
             ('m2', 'cm', 'Firmicutes', 'Bacilli', 'Mycoplasmatales', 11),
             ('x1', 'cx', 'Proteobacteria', 'Gammaproteobacteria', 'Enterobacterales', 4),
             ('r1', 'cr', 'Firmicutes', 'Bacilli', 'RF39', 11),
             ('r2', 'cr', 'Firmicutes', 'Bacilli', 'RF39', 11),
             ('r3', 'cr', 'Firmicutes', 'Bacilli', 'RF39', 11),
             ('n1', 'cn', None, None, None, None)]
    df = pl.DataFrame(rows, schema=['genome_id', 'spire_cluster', 'phylum', 'class', 'order', 'translation_table'],
                      orient='row')
    return df.with_columns(pl.lit(1000).alias('genome_size'), pl.lit('Bacteria').alias('domain'))


LINEAGES = pl.DataFrame({'rank': ['order', 'order'], 'taxon': ['Mycoplasmatales', 'RF39'],
                         'role': ['alt_code', 'near'], 'expected_table': [4, 11], 'note': ['', '']})


def _panels(sel):
    return {r['genome_id']: r['panels'].split(',') for r in sel.iter_rows(named=True)}


def test_select():
    g = _genomes()
    sel = spire.select(g, LINEAGES, n_random=5, n_species=4, near_per_taxon=2, seed='t')
    panels = _panels(sel)
    assert sum('C' in p for p in panels.values()) == 5
    d = sel.filter(pl.col('panels').str.contains(r'\bD\b'))
    assert d.height == 4 and d['spire_cluster'].n_unique() == 4
    assert {i for i, p in panels.items() if 'alt_code' in p} == {'m1', 'm2'}
    assert {i for i, p in panels.items() if 'checkm2_4_elsewhere' in p} == {'x1'}
    near = {i for i, p in panels.items() if 'near' in p}
    assert len(near) == 2 and near <= {'r1', 'r2', 'r3'}
    exp = dict(zip(sel['genome_id'], sel['expected_table']))
    assert exp['m1'] == exp['m2'] == 4 and exp['x1'] is None
    assert dict(zip(sel['genome_id'], sel['checkm2_table']))['m2'] == 11
    for p in panels.values():   # each panel once, in the documented order
        assert p == [x for x in spire.PANELS if x in p]
    assert sel['genome_id'].is_sorted() and sel['genome_id'].is_unique().all()
    # Fixed by the seed; another seed draws differently.
    assert sel.equals(spire.select(g, LINEAGES, 5, 4, 2, 't'))
    other = spire.select(g, LINEAGES, 5, 4, 2, 'u')
    assert set(other['genome_id']) != set(sel['genome_id'])
    s = spire.summary(sel, g)
    assert s['panel'].to_list() == [*spire.PANELS, 'all (union)']
    assert s.row(by_predicate=pl.col('panel') == 'all (union)', named=True)['mags'] == sel.height


def test_draws_nest():
    # A larger draw contains the smaller one, so panels can grow without reshuffling.
    g = _genomes()
    small = spire.select(g, LINEAGES, 3, 2, 1, 't')
    big = spire.select(g, LINEAGES, 10, 5, 1, 't')
    for panel in ('C', 'D'):
        ids = lambda s: set(s.filter(pl.col('panels').str.contains(rf'\b{panel}\b'))['genome_id'])
        assert ids(small) <= ids(big)


def test_lineage_table():
    lin = spire.load_lineages(paths.SPIRE_LINEAGES)
    assert set(lin.filter(pl.col('role') == 'alt_code')['expected_table']) <= {4, 25}
    assert set(lin.filter(pl.col('role') == 'near')['expected_table']) == {11}
