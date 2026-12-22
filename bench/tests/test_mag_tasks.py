import gzip

import polars as pl
import pytest

from bench import codes, ena_report, mag_tasks, mags, tasks


def test_translate():
    assert codes.translate('GTGAAATGATAA', 11) == 'MK**'
    assert codes.translate('GTGAAATGATAA', 4) == 'MKW*'
    assert codes.translate('GTGAAATGATAA', 25) == 'MKG*'
    assert codes.translate('GTGAAANNNTAG', 11, complete_start=False) == 'VKX*'
    assert codes.translate('atgtaa', 11) == 'M*'
    with pytest.raises(ValueError):
        codes.translate('ATGA', 11)
    with pytest.raises(ValueError):
        codes.translate('ATG', 2)


def test_parse_auto_comment(tmp_path):
    p = tmp_path / 'a.gff'
    p.write_text('##gff-version 3\n##sequence-region c 1 99\n'
                 '# startle: translation table 4 chosen from 11,4: tga_continues=80/100 taa_tag_continues=30/120 '
                 'tgg_continues=950/1000 '
                 'ln_bf_4=45.21 ln_bf_mixed=40.10 mixed_share_4=0.950 taa_tag_kappa=40.5 tgg_kappa=1002.0 '
                 'density_11=0.6400 density_4=0.9100\n'
                 'c\tstartle\tCDS\t1\t9\t.\t+\t0\tID=c_1\n')
    assert mag_tasks.parse_auto_comment(p) == {
        'table': 4, 'mixed_code': False, 'tga_n': 100, 'tga_continues': 80, 'taa_tag_n': 120,
        'taa_tag_continues': 30, 'tgg_n': 1000, 'tgg_continues': 950, 'ln_bf_4': 45.21, 'ln_bf_mixed': 40.1,
        'mixed_share_4': 0.95, 'taa_tag_kappa': 40.5, 'tgg_kappa': 1002.0,
        'density_11': 0.64, 'density_4': 0.91}
    # Table 11 (table 4 not called), flagged.
    m = tmp_path / 'm.gff'
    m.write_text('##gff-version 3\n'
                 '# startle: translation table 11 chosen from 11,4: tga_continues=300/400 taa_tag_continues=200/700 '
                 'tgg_continues=900/1000 '
                 'ln_bf_4=10.00 ln_bf_mixed=60.00 mixed_share_4=0.200 taa_tag_kappa=702.0 tgg_kappa=3.5 '
                 'density_11=0.9000 density_4=NA\n'
                 '# startle: flag mixed_code: coding continues past TGA on part of the genome only\n'
                 'c\tstartle\tCDS\t1\t9\t.\t+\t0\tID=c_1\n')
    r = mag_tasks.parse_auto_comment(m)
    assert (r['table'], r['mixed_code'], r['density_4'], r['tga_n']) == (11, True, None, 400)
    # Without the kappas (startle before a907587).
    o = tmp_path / 'o.gff'
    o.write_text(m.read_text().replace(' taa_tag_kappa=702.0 tgg_kappa=3.5', ''))
    r = mag_tasks.parse_auto_comment(o)
    assert (r['table'], r['taa_tag_kappa'], r['tgg_kappa']) == (11, None, None)
    q = tmp_path / 'b.gff'
    q.write_text('##gff-version 3\nc\tstartle\tCDS\t1\t9\t.\t+\t0\tID=c_1\n')
    with pytest.raises(ValueError):
        mag_tasks.parse_auto_comment(q)


def test_write_proteins(tmp_path):
    # c1: + gene 1..12 (GTG AAA TGA TAA) and - gene 13..21 whose revcomp is ATGCCCTAG;
    # c2: a gene running off the left edge (5' partial).
    fna = tmp_path / 'g.fna'
    fna.write_text('>c1\nGTGAAATGATAA' + 'CTAGGGCAT' + '\n>c2\nGAAATAA\n')
    g = tmp_path / 'g.gff'
    g.write_text('##gff-version 3\n'
                 'c1\tstartle\tCDS\t1\t12\t.\t+\t0\tID=a;partial=00\n'
                 'c1\tstartle\tCDS\t13\t21\t.\t-\t0\tID=b;partial=00\n'
                 'c2\tstartle\tCDS\t2\t7\t.\t+\t0\tID=c;partial=10\n')
    out = tmp_path / 'g.faa'
    assert mag_tasks.write_proteins(fna, g, 4, out) == 3
    lines = out.read_text().splitlines()
    assert lines[1::2] == ['MKW*', 'MP*', 'K*']   # c2 2..7 = AAA TAA, no start: K, not M
    assert lines[0].startswith('>c1_1 ')


def test_checkm2_report(tmp_path, monkeypatch, capsys):
    from bench import spire_report
    monkeypatch.setattr(spire_report.paths, 'ROOT', tmp_path)
    monkeypatch.setattr(spire_report.paths, 'RESULTS_DIR', tmp_path)
    monkeypatch.setattr(spire_report.paths, 'REPORTS_DIR', tmp_path / 'reports')
    ids = ['a', 'b', 'c']
    base = dict(Completeness_Model_Used='Gradient Boost (General Model)', Total_Coding_Sequences=100)
    rows = [dict(genome_id=g, caller='prodigal', Completeness=80.0, Contamination=2.0,
                 Translation_Table_Used=t, Coding_Density=0.9, **base) for g, t in zip(ids, [11, 4, 4])]
    rows += [dict(genome_id=g, caller='startle-longest', Completeness=90.0, Contamination=1.0,
                  Translation_Table_Used=t, **base) for g, t in zip(ids, [11, 4, 4])]
    auto = [dict(genome_id=g, caller='startle-m-auto', Completeness=81.0, Contamination=2.0,
                 Translation_Table_Used=t, density_11=0.9, density_4=0.8, **base)
            for g, t in zip(ids, [11, 11, 4])]
    # As tasks.write_table writes them: the Prodigal runs (tools part), and
    # startle's (startle part), columns of all its callers.
    tasks.write_table.f([rows[:3]], 'spire', 'checkm2_prodigal')
    tasks.write_table.f([rows[3:], auto], 'spire', 'checkm2_startle')
    meta = pl.DataFrame({'genome_id': ids, 'group': ['other', 'checkm2_4_elsewhere', 'expected 4'],
                         'panels': ['C,near', 'checkm2_4_elsewhere', 'C,D'],
                         'order': ['o1', 'o2', 'o3'], 'completeness': [80.0] * 3,
                         'contamination': [2.0] * 3, 'checkm2_table': [11, 4, 4]})
    spire_report.checkm2_report(meta)
    by_table = pl.read_csv(tmp_path / 'reports' / 'spire_checkm2_by_table.tsv', separator='\t')
    auto_rows = by_table.filter(pl.col('caller') == 'startle-m-auto')
    assert auto_rows.filter(~pl.col('same_table'))['n'].to_list() == [1]   # b: 4 -> 11
    assert by_table.filter(pl.col('caller') == 'startle-longest')['same_table'].all()
    s = pl.read_csv(tmp_path / 'reports' / 'spire_checkm2_startle_vs_prodigal.tsv', separator='\t')
    assert s.filter(pl.col('caller') == 'startle-longest')['comp_median'].to_list() == [10.0] * 3
    scale = pl.read_csv(tmp_path / 'reports' / 'spire_checkm2_startle_vs_prodigal_scale.tsv', separator='\t')
    longest = scale.filter(pl.col('caller') == 'startle-longest')
    assert longest['panel'].to_list() == ['C', 'D'] and longest['n'].to_list() == [2, 1]


def test_write_table_mixed_columns(tmp_path, monkeypatch):
    monkeypatch.setattr(tasks.paths, 'ROOT', tmp_path)
    monkeypatch.setattr(tasks.paths, 'RESULTS_DIR', tmp_path)
    batch1 = [{'genome_id': f'g{i}', 'Completeness': 1.0} for i in range(150)]
    batch2 = [{'genome_id': 'x', 'Completeness': 2.0, 'density_11': 0.5}]
    out = tasks.write_table.f([batch1, batch2], 'spire', 't')
    assert out == 'spire/t.tsv'   # relative to the repository root
    df = pl.read_csv(tmp_path / out, separator='\t')
    assert df.height == 151 and df['density_11'].null_count() == 150


def test_startle_builds(tmp_path, monkeypatch):
    from bench import impls
    binary = tmp_path / 'startle'
    binary.write_bytes(b'binary one')
    monkeypatch.setattr(impls.paths, 'STARTLE_BIN', binary)
    monkeypatch.setattr(impls.paths, 'STARTLE_BUILDS_DIR', tmp_path / 'builds')
    impls.startle_build.cache_clear()
    v = impls.keep_startle_build()
    assert impls.startle_build(v).read_bytes() == b'binary one'
    binary.write_bytes(b'binary two')    # a rebuild: the kept copy stays
    v2 = impls.keep_startle_build()
    assert v2 != v and impls.startle_build(v).read_bytes() == b'binary one'
    (tmp_path / 'builds' / f'startle-{v}').write_bytes(b'tampered')
    impls.startle_build.cache_clear()
    with pytest.raises(RuntimeError):
        impls.startle_build(v)
    with pytest.raises(FileNotFoundError):
        impls.startle_build('0' * 16)
    impls.startle_build.cache_clear()


def test_downloaded_spire(tmp_path, monkeypatch):
    from bench import paths, spire
    monkeypatch.setattr(spire, 'load_pins', lambda: dict.fromkeys(['m3', 'm1', 'm2']))
    for g in ['m1', 'm3']:    # m2 not downloaded
        (tmp_path / f'{g}.fa.gz').touch()
    monkeypatch.setattr(paths, 'spire_mag', lambda g: tmp_path / f'{g}.fa.gz')
    assert list(mags.downloaded('spire')) == ['m1', 'm3']
    assert mags.fasta('m2', 'spire') == tmp_path / 'm2.fa.gz'
    monkeypatch.setattr(spire, 'load_pins', lambda: {})
    assert mags.downloaded('spire') == {}
    with pytest.raises(ValueError):
        mags.downloaded('nonesuch')


def test_batches():
    assert list(mags.batches(['a', 'b', 'c'], 2)) == [('a..b', ['a', 'b']), ('c..c', ['c'])]


def _collection(tmp_path, monkeypatch):
    """A toy ENA collection `toy`: three MAGs listed, two pinned and downloaded."""
    monkeypatch.setattr(mags.ena_mags, 'STUDIES', {**mags.ena_mags.STUDIES, 'toy': 'PRJTOY'})
    monkeypatch.setattr(mags.paths, 'ena_mag_table', lambda c: tmp_path / f'{c}_mags.tsv')
    monkeypatch.setattr(mags.paths, 'ena_mag_checksums', lambda c: tmp_path / f'{c}_mag_checksums.tsv')
    monkeypatch.setattr(mags.paths, 'ena_mag', lambda c, f: tmp_path / 'mags' / f'{f}.fasta.gz')
    monkeypatch.setattr(mags.paths, 'ROOT', tmp_path)
    monkeypatch.setattr(mags.paths, 'RESULTS_DIR', tmp_path / 'results')
    monkeypatch.setattr(mags.paths, 'REPORTS_DIR', tmp_path / 'reports')
    (tmp_path / 'toy_mags.tsv').write_text(
        'mag\tfile_id\tbase_count\tcompleteness\tcontamination\tscientific_name\n'
        'M2\tF2\t4\t90.0\t1.0\tsp2\nM1\tF1\t4\t80.0\t2.0\tsp1\nM3\tF3\t4\t70.0\t3.0\tsp3\n')
    (tmp_path / 'toy_mag_checksums.tsv').write_text('file_id\tsha256\tbp\nF1\tx\t4\nF2\ty\t4\nF3\tz\t4\n')
    (tmp_path / 'mags').mkdir()
    for f in ['F1', 'F2']:   # F3 pinned but not present
        with gzip.open(tmp_path / 'mags' / f'{f}.fasta.gz', 'wt') as out:
            out.write('>c\nACGT\n')


def test_downloaded_ena(tmp_path, monkeypatch):
    _collection(tmp_path, monkeypatch)
    have = mags.downloaded('toy')
    assert list(have) == ['M1', 'M2']
    assert have['M1'].name == 'F1.fasta.gz'
    assert mags.fasta('M2', 'toy').name == 'F2.fasta.gz'
    assert 'toy' in mags.collections() and mags.collections()[0] == 'spire'


def test_named_inputs(tmp_path, monkeypatch):
    _collection(tmp_path, monkeypatch)
    inputs = mag_tasks._named_inputs(mags.downloaded('toy'), tmp_path / 'work')
    assert [p.rsplit('/', 1)[1] for p in inputs] == ['M1.fa.gz', 'M2.fa.gz']
    with gzip.open(inputs[0], 'rt') as f:
        assert f.read() == '>c\nACGT\n'
    # Files already named <id>.fa.gz (SPIRE) are passed as they are.
    spire = {'s1': tmp_path / 's1.fa.gz'}
    assert mag_tasks._named_inputs(spire, tmp_path / 'w2') == [str(tmp_path / 's1.fa.gz')]
    assert not (tmp_path / 'w2').exists()


def test_ena_report(tmp_path, monkeypatch):
    _collection(tmp_path, monkeypatch)
    base = dict(Completeness_Model_Used='Gradient Boost (General Model)', Total_Coding_Sequences=100)
    rows = [dict(genome_id=g, caller='prodigal', Completeness=80.0, Contamination=2.0,
                 Translation_Table_Used=11, Coding_Density=0.9, **base) for g in ['M1', 'M2']]
    alt = [dict(genome_id=g, caller='startle-m', Completeness=85.0, Contamination=1.0,
                Translation_Table_Used=11, **base) for g in ['M1', 'M2']]
    alt += [dict(genome_id=g, caller='startle-m-auto', Completeness=80.0, Contamination=2.0,
                 Translation_Table_Used=t, density_11=0.9, density_4=0.8, **base)
            for g, t in [('M1', 11), ('M2', 4)]]
    tasks.write_table.f([rows], 'toy', 'checkm2_prodigal')
    tasks.write_table.f([alt], 'toy', 'checkm2_startle')
    ena_report.checkm2_report('toy')
    s = pl.read_csv(tmp_path / 'reports' / 'ena_toy_checkm2_startle_vs_prodigal.tsv', separator='\t')
    assert s['caller'].to_list() == ['startle-m', 'startle-m-auto']
    assert s['comp_median'].to_list() == [5.0, 0.0]
    t = pl.read_csv(tmp_path / 'reports' / 'ena_toy_checkm2_by_table.tsv', separator='\t')
    assert t.filter(~pl.col('same_table'))['n'].to_list() == [1]


def test_genetic_code_report(tmp_path, monkeypatch):
    from bench import spire_report
    monkeypatch.setattr(spire_report.paths, 'ROOT', tmp_path)
    monkeypatch.setattr(spire_report.paths, 'RESULTS_DIR', tmp_path)
    monkeypatch.setattr(spire_report.paths, 'REPORTS_DIR', tmp_path / 'reports')
    ids = ['a', 'b', 'c']
    cod = [dict(genome_id=g, source='spire', codetta_table=t, tga=x, tga_n_used=5, other_reassigned=o)
           for g, t, x, o in [('a', 11, '?', None), ('b', 11, '?', None), ('c', 4, 'W', 'AGG:R>M')]]
    kac = [dict(genome_id=g, source='spire', exclude=e, kaci_table=t, tga=x, tga_n=5, other_reassigned=None)
           for e in ('none', 'codetta')
           for g, t, x in [('a', 11, '?'), ('b', 4 if e == 'none' else 11, 'W' if e == 'none' else '?'),
                           ('c', 4, 'W')]]
    tasks.write_table.f([cod], 'genetic_code', 'codetta')
    tasks.write_table.f([kac], 'genetic_code', 'kaci')
    # startle says 11 for b, where CheckM2 (SPIRE) says 4
    tasks.write_table.f([[dict(genome_id=g, model='m', table=t, density_11=0.9, density_4=0.8)
                          for g, t in zip(ids, [11, 11, 4])]], 'spire', 'startle_auto')
    meta = pl.DataFrame({'genome_id': ids, 'group': ['other', 'checkm2_4_elsewhere', 'expected 4'],
                         'panels': ['C,near', 'checkm2_4_elsewhere', 'C,D'], 'quality': ['high', 'medium', 'high'],
                         'phylum': ['p'] * 3, 'order': ['o1', 'o2', 'o3'], 'checkm2_table': [11, 4, 4]})
    spire_report.genetic_code_report(meta)
    r = tmp_path / 'reports'
    panels = pl.read_csv(r / 'spire_genetic_code_panels.tsv', separator='\t')
    c = panels.filter(pl.col('method') == 'codetta', pl.col('panel') == 'C')
    assert c['n'].to_list() == [2] and c['call_4'].to_list() == [1] and c['agree_checkm2'].to_list() == [2]
    vs = pl.read_csv(r / 'spire_genetic_code_kaci_vs_kaci-xcodetta.tsv', separator='\t')
    assert vs.filter(pl.col('kaci') == 4, pl.col('kaci-xcodetta') == 11)['len'].to_list() == [1]
    dis = pl.read_csv(r / 'spire_genetic_code_disagree_quality.tsv', separator='\t')
    assert dict(zip(dis['method'], dis['right'])) == {'codetta': 'startle', 'kaci': 'checkm2',
                                                      'kaci-xcodetta': 'startle'}
    other = pl.read_csv(r / 'spire_genetic_code_other.tsv', separator='\t')
    assert other['other_reassigned'].to_list() == ['AGG:R>M']


def test_by_panel(tmp_path, monkeypatch):
    from bench import paths, spire
    sel = tmp_path / 'sel.tsv'
    sel.write_text('genome_id\tpanels\n'
                   'm1\tC\nm2\tC,near\nm3\talt_code\nm4\tD,D_HQ\nm5\tD_HQ\nm6\tC,D\n')
    monkeypatch.setattr(paths, 'SPIRE_SELECTION', sel)
    ids = ['m1', 'm2', 'm3', 'm4', 'm5', 'm6']
    assert mags.by_panel('spire', ids) == {'alt_code': ['m3'], 'near': ['m2'], 'C': ['m1', 'm6'], 'D': ['m4'],
                                           'D_HQ': ['m5']}
    assert mags.by_panel('shdogs', ['a', 'b']) == {'shdogs': ['a', 'b']}
    assert list(mags.batches(['m1', 'm6'], 1, prefix='C-')) == [('C-m1..m1', ['m1']), ('C-m6..m6', ['m6'])]
    # a panel added to the selection but not to the batch order is refused
    monkeypatch.setattr(spire, 'PANELS', (*spire.PANELS, 'B'))
    with pytest.raises(ValueError):
        mags.by_panel('spire', ids)
