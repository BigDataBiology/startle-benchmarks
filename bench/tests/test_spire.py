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
    df = df.with_columns(pl.lit(1000).alias('genome_size'), pl.lit('Bacteria').alias('domain'),
                         pl.lit(10).alias('n_contigs'),
                         # Clusters c0-c4 have high-quality members (every
                         # g0x, x even: 95% complete, 1% contaminated);
                         # g0x, x odd, and c5-c9 do not.
                         pl.when(pl.col('genome_id').str.contains(r'^g0[02468]$')).then(95.0).otherwise(80.0)
                         .alias('completeness'),
                         pl.lit(1.0).alias('contamination'))
    empty = pl.DataFrame({'genome_id': ['e1'], 'spire_cluster': ['ce']})   # an empty metadata row
    return pl.concat([df, empty], how='diagonal_relaxed')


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
    # D_HQ: only clusters with a high-quality member, and that member.
    hq = sel.filter(pl.col('panels').str.contains(r'\bD_HQ\b'))
    assert hq.height == 4 and hq['spire_cluster'].n_unique() == 4
    assert set(hq['genome_id']) <= {'g00', 'g02', 'g04', 'g06', 'g08'}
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
    assert 'e1' not in panels and 'e1' not in _panels(spire.select(g, LINEAGES, 100, 100, 2, 't'))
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
    for panel in ('C', 'D', 'D_HQ'):
        ids = lambda s: set(s.filter(pl.col('panels').str.contains(rf'\b{panel}\b'))['genome_id'])
        assert ids(small) <= ids(big)


def test_lineage_table():
    lin = spire.load_lineages(paths.SPIRE_LINEAGES)
    assert set(lin.filter(pl.col('role') == 'alt_code')['expected_table']) <= {4, 25}
    assert set(lin.filter(pl.col('role') == 'near')['expected_table']) == {11}


def _gz(text):
    import gzip
    return gzip.compress(text.encode(), mtime=0)


def test_fetch_mags(tmp_path):
    files = {'a': _gz('>c1\nACGT\nAC\n>c2\nGGG\n'),      # 9 bp
             'b': _gz('>c1\nACGTACGT\n'),                # 8 bp, but SPIRE says 10
             'c': b'<html>not found</html>',
             'd': _gz('>c1\nAC GT\n')}                    # not sequence
    calls = []

    def get(url):
        g = url.rsplit('/', 1)[1]
        calls.append(g)
        if g == 'e':
            raise spire.DownloadError('HTTP 404')
        return files[g]

    dest = lambda g: tmp_path / f'{g}.fa.gz'
    wanted = {'a': 9, 'b': 10, 'c': 5, 'd': 4, 'e': 1}
    saved = []
    pins = {}
    done, failed = spire.fetch_mags(wanted, pins, dest, get=get, interval=0, save_pins=lambda p: saved.append(dict(p)))
    assert done == 1 and set(pins) == {'a'} and dest('a').read_bytes() == files['a']
    assert pins['a'].size == len(files['a'])
    assert set(failed) == {'b', 'c', 'd', 'e'}
    assert 'genome_size 10' in failed['b'] and 'gzip' in failed['c'] and 'non-letter' in failed['d']
    assert not any(dest(g).exists() for g in 'bcde')
    assert saved[-1] == pins

    # A second run fetches only what is missing; a pinned MAG that comes back
    # different is refused and its file kept.
    calls.clear()
    files['b'] = _gz('>x\nACGTACGTAC\n')
    done, failed = spire.fetch_mags(wanted, pins, dest, get=get, interval=0)
    assert 'a' not in calls and done == 1 and set(failed) == {'c', 'd', 'e'}
    dest('a').unlink()
    files['a'] = _gz('>c1\nACGTACGTA\n')    # also 9 bp, but not the pinned bytes
    done, failed = spire.fetch_mags({'a': 9}, pins, dest, get=get, interval=0)
    assert done == 0 and 'checksum mismatch' in failed['a'] and not dest('a').exists()


def test_pins_round_trip(tmp_path):
    p = tmp_path / 'pins.tsv'
    assert spire.load_pins(p) == {}
    pins = {'b': spire.Pin('0' * 64, 10), 'a': spire.Pin('f' * 64, 3)}
    spire.write_pins(pins, p)
    assert p.read_text().splitlines()[1].startswith('a\t')
    assert spire.load_pins(p) == pins


def test_fasta_length():
    assert spire.fasta_length(_gz('>a desc\nACGTN\nac\n\n>b\nT\n')) == 8
    import pytest
    for bad in [b'plain', _gz('ACGT\n'), _gz(''), _gz('>a\nAC-GT\n')]:
        with pytest.raises(ValueError):
            spire.fasta_length(bad)


def test_d_hq_takes_the_best_member():
    g = pl.DataFrame({'genome_id': ['a', 'b', 'c', 'd'], 'spire_cluster': ['k'] * 4,
                      'completeness': [99.0, 99.0, 95.0, 100.0], 'contamination': [1.0, 1.0, 0.0, 4.9],
                      'n_contigs': [50, 20, 1, 1], 'genome_size': [1000] * 4, 'translation_table': [11] * 4,
                      'domain': ['Bacteria'] * 4, 'phylum': ['P'] * 4, 'class': ['C'] * 4, 'order': ['O'] * 4})
    sel = spire.select(g, LINEAGES, 0, 1, 0, 't')
    # Scores: a, b 94; c 95; d 75.5. c wins; between a and b, fewer contigs.
    assert sel.filter(pl.col('panels').str.contains('D_HQ'))['genome_id'].to_list() == ['c']
    sel = spire.select(g.filter(pl.col('genome_id') != 'c'), LINEAGES, 0, 1, 0, 't')
    assert sel.filter(pl.col('panels').str.contains('D_HQ'))['genome_id'].to_list() == ['b']
