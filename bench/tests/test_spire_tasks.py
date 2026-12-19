import pytest

from bench import codes, spire_tasks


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
                 '# startle: translation table 4 chosen automatically (coding density: table 11 0.0927, '
                 'table 4 0.9530)\nc\tstartle\tCDS\t1\t9\t.\t+\t0\tID=c_1\n')
    assert spire_tasks.parse_auto_comment(p) == (4, 0.0927, 0.953)
    q = tmp_path / 'b.gff'
    q.write_text('##gff-version 3\nc\tstartle\tCDS\t1\t9\t.\t+\t0\tID=c_1\n')
    with pytest.raises(ValueError):
        spire_tasks.parse_auto_comment(q)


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
    assert spire_tasks.write_proteins(fna, g, 4, out) == 3
    lines = out.read_text().splitlines()
    assert lines[1::2] == ['MKW*', 'MP*', 'K*']   # c2 2..7 = AAA TAA, no start: K, not M
    assert lines[0].startswith('>c1_1 ')


def test_checkm2_report(tmp_path, monkeypatch, capsys):
    import polars as pl
    from bench import spire_report
    monkeypatch.setattr(spire_report.paths, 'SPIRE_OUTPUT_DIR', tmp_path)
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
    # As spire_tasks.write_table writes it: one table, columns of all callers;
    # MAGs only in the scale panels (here c) in their own table.
    df = pl.DataFrame(rows + auto, infer_schema_length=None)
    df.filter(pl.col('genome_id') != 'c').write_csv(tmp_path / 'checkm2.tsv', separator='\t')
    df.filter(pl.col('genome_id') == 'c').write_csv(tmp_path / 'checkm2_scale.tsv', separator='\t')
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
    import polars as pl
    monkeypatch.setattr(spire_tasks.paths, 'SPIRE_OUTPUT_DIR', tmp_path)
    batch1 = [{'genome_id': f'g{i}', 'Completeness': 1.0} for i in range(150)]
    batch2 = [{'genome_id': 'x', 'Completeness': 2.0, 'density_11': 0.5}]
    out = spire_tasks.write_table.f([batch1, batch2], 't')
    df = pl.read_csv(out, separator='\t')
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


def test_downloaded_mags_panels(tmp_path, monkeypatch):
    from bench import paths, spire
    sel = tmp_path / 'sel.tsv'
    sel.write_text('genome_id\tpanels\n'
                   'm1\tC\nm2\tC,near\nm3\talt_code\nm4\tD\nm5\tD\n')
    monkeypatch.setattr(paths, 'SPIRE_SELECTION', sel)
    monkeypatch.setattr(spire, 'load_pins', lambda: dict.fromkeys(['m1', 'm2', 'm3', 'm4', 'm5']))
    for g in ['m1', 'm2', 'm3', 'm4']:    # m5 not downloaded
        (tmp_path / f'{g}.fa.gz').touch()
    monkeypatch.setattr(paths, 'spire_mag', lambda g: tmp_path / f'{g}.fa.gz')
    lineage = ['alt_code', 'near', 'checkm2_4_elsewhere']
    assert spire_tasks.downloaded_mags() == ['m1', 'm2', 'm3', 'm4']
    assert spire_tasks.downloaded_mags(panels=lineage) == ['m2', 'm3']
    assert spire_tasks.downloaded_mags(exclude=lineage) == ['m1', 'm4']
