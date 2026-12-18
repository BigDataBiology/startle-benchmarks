import gzip

import polars as pl

from bench import ena_report, ena_tasks, spire_tasks


def _collection(tmp_path, monkeypatch):
    """A toy `toy` collection: three MAGs listed, two pinned and downloaded."""
    monkeypatch.setattr(ena_tasks.paths, 'ena_mag_table', lambda c: tmp_path / f'{c}_mags.tsv')
    monkeypatch.setattr(ena_tasks.paths, 'ena_mag_checksums', lambda c: tmp_path / f'{c}_mag_checksums.tsv')
    monkeypatch.setattr(ena_tasks.paths, 'ena_mag', lambda c, f: tmp_path / 'mags' / f'{f}.fasta.gz')
    monkeypatch.setattr(ena_tasks.paths, 'ena_output_dir', lambda c: tmp_path / 'out' / c)
    monkeypatch.setattr(ena_tasks.paths, 'REPORTS_DIR', tmp_path / 'reports')
    (tmp_path / 'toy_mags.tsv').write_text(
        'mag\tfile_id\tbase_count\tcompleteness\tcontamination\tscientific_name\n'
        'M2\tF2\t4\t90.0\t1.0\tsp2\nM1\tF1\t4\t80.0\t2.0\tsp1\nM3\tF3\t4\t70.0\t3.0\tsp3\n')
    (tmp_path / 'toy_mag_checksums.tsv').write_text('file_id\tsha256\tbp\nF1\tx\t4\nF2\ty\t4\nF3\tz\t4\n')
    (tmp_path / 'mags').mkdir()
    for f in ['F1', 'F2']:   # F3 pinned but not present
        with gzip.open(tmp_path / 'mags' / f'{f}.fasta.gz', 'wt') as out:
            out.write('>c\nACGT\n')


def test_downloaded_mags(tmp_path, monkeypatch):
    _collection(tmp_path, monkeypatch)
    mags = ena_tasks.downloaded_mags('toy')
    assert list(mags) == ['M1', 'M2']
    assert mags['M1'].name == 'F1.fasta.gz'


def test_named_inputs(tmp_path, monkeypatch):
    _collection(tmp_path, monkeypatch)
    mags = ena_tasks.downloaded_mags('toy')
    inputs = spire_tasks._named_inputs(mags, tmp_path / 'work')
    assert [p.rsplit('/', 1)[1] for p in inputs] == ['M1.fa.gz', 'M2.fa.gz']
    with gzip.open(inputs[0], 'rt') as f:
        assert f.read() == '>c\nACGT\n'
    # Files already named <id>.fa.gz (SPIRE) are passed as they are.
    spire = {'s1': tmp_path / 's1.fa.gz'}
    assert spire_tasks._named_inputs(spire, tmp_path / 'w2') == [str(tmp_path / 's1.fa.gz')]
    assert not (tmp_path / 'w2').exists()


def test_ena_report(tmp_path, monkeypatch):
    _collection(tmp_path, monkeypatch)
    base = dict(Completeness_Model_Used='Gradient Boost (General Model)', Total_Coding_Sequences=100)
    rows = [dict(genome_id=g, caller='prodigal', Completeness=80.0, Contamination=2.0,
                 Translation_Table_Used=11, Coding_Density=0.9, **base) for g in ['M1', 'M2']]
    rows += [dict(genome_id=g, caller='startle-m', Completeness=85.0, Contamination=1.0,
                  Translation_Table_Used=11, **base) for g in ['M1', 'M2']]
    rows += [dict(genome_id=g, caller='startle-m-auto', Completeness=80.0, Contamination=2.0,
                  Translation_Table_Used=t, density_11=0.9, density_4=0.8, **base)
             for g, t in [('M1', 11), ('M2', 4)]]
    out = ena_tasks.write_table.f('toy', [rows], 'checkm2')
    assert out.endswith('out/toy/checkm2.tsv')
    ena_report.checkm2_report('toy')
    s = pl.read_csv(tmp_path / 'reports' / 'ena_toy_checkm2_startle_vs_prodigal.tsv', separator='\t')
    assert s['caller'].to_list() == ['startle-m', 'startle-m-auto']
    assert s['comp_median'].to_list() == [5.0, 0.0]
    t = pl.read_csv(tmp_path / 'reports' / 'ena_toy_checkm2_by_table.tsv', separator='\t')
    assert t.filter(~pl.col('same_table'))['n'].to_list() == [1]
