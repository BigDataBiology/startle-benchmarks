import hashlib
import shutil
import zipfile

import pytest

from bench import datasets, impls, paths


def test_manifest_and_sources_are_consistent():
    genomes = datasets.load_manifest()
    sources = datasets.load_sources()
    ids = {g.genome_id for g in genomes}
    assert ids == {s.genome_id for s in sources}
    for g in genomes:
        files = datasets.genome_files(g.genome_id, sources)
        assert files.genome.is_relative_to(paths.EXTERNAL_DIR)
        assert (files.verified is not None) == g.verified_starts
    for s in sources:
        assert len(s.sha256) == 64, f'{s.genome_id}/{s.role} is not pinned by checksum'


def test_outputs_go_to_generated():
    assert paths.run_output('prodigal', '2.6.3', 'ecoli_k12').is_relative_to(paths.GENERATED_DIR)
    assert paths.BENCH_JUGDIR.is_relative_to(paths.GENERATED_DIR)


def test_impl_registry():
    for name in impls.BENCHMARKED:
        impls.get(name)
    for a, b in impls.COMPARE:
        assert a in impls.BENCHMARKED and b in impls.BENCHMARKED


def _zip(path, files):
    import zipfile
    with zipfile.ZipFile(path, 'w') as z:
        for name, data in files.items():
            z.writestr(name, data)


def test_fetch_tool_unpacks_and_pins(tmp_path, monkeypatch):
    import hashlib
    archive = tmp_path / 'm.zip'
    _zip(archive, {'models-abc/hubconf.py': 'x = 1\n', 'models-abc/weights/w.pt': 'w'})
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    monkeypatch.setattr(datasets.paths, 'EXTERNAL_DIR', tmp_path / 'external')
    monkeypatch.setattr(datasets, '_download', lambda url, dest: dest.write_bytes(archive.read_bytes()))
    src = datasets.ToolSource('m', 'https://example.org/m.zip', digest, 'test')
    repo = datasets.fetch_tool(src)
    assert repo == tmp_path / 'external' / 'tools' / 'm' / 'repo'
    assert (repo / 'hubconf.py').read_text() == 'x = 1\n'
    assert (repo / 'weights' / 'w.pt').exists()
    assert not (repo.parent / 'download.zip').exists()
    # Present and pinned: not downloaded again.
    monkeypatch.setattr(datasets, '_download', lambda url, dest: pytest.fail('re-downloaded'))
    assert datasets.fetch_tool(src) == repo


def test_fetch_tool_rejects_bad_checksum(tmp_path, monkeypatch):
    archive = tmp_path / 'm.zip'
    _zip(archive, {'top/a': 'a'})
    monkeypatch.setattr(datasets.paths, 'EXTERNAL_DIR', tmp_path / 'external')
    monkeypatch.setattr(datasets, '_download', lambda url, dest: dest.write_bytes(archive.read_bytes()))
    with pytest.raises(RuntimeError, match='Checksum mismatch'):
        datasets.fetch_tool(datasets.ToolSource('m', 'https://example.org/m.zip', '0' * 64, 'test'))
    assert not (tmp_path / 'external' / 'tools' / 'm' / 'repo').exists()


def test_fetch_tool_tar_gz(tmp_path, monkeypatch):
    # A .tar.gz with several top-level entries (as CheckM2's database: a
    # CONTENTS.json beside its directory) is unpacked whole; a complete
    # earlier download whose unpacking failed is reused.
    import hashlib
    import io
    import tarfile
    archive = tmp_path / 'db.tar.gz'
    with tarfile.open(archive, 'w:gz') as t:
        for name, data in {'CONTENTS.json': b'{}', 'DB/x.dmnd': b'db'}.items():
            info = tarfile.TarInfo(name)
            info.size = len(data)
            t.addfile(info, io.BytesIO(data))
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    monkeypatch.setattr(datasets.paths, 'EXTERNAL_DIR', tmp_path / 'external')
    d = tmp_path / 'external' / 'tools' / 'db'
    d.mkdir(parents=True)
    (d / 'download.tar.gz').write_bytes(archive.read_bytes())
    monkeypatch.setattr(datasets, '_download', lambda url, dest: pytest.fail('re-downloaded'))
    repo = datasets.fetch_tool(datasets.ToolSource('db', 'https://example.org/db.tar.gz', digest, 'test'))
    assert (repo / 'CONTENTS.json').exists()
    assert (repo / 'DB' / 'x.dmnd').read_bytes() == b'db'
    assert not (d / 'download.tar.gz').exists()


def test_fetch_tool_refuses_unsafe_tar(tmp_path, monkeypatch):
    import hashlib
    import io
    import tarfile
    archive = tmp_path / 'bad.tar.gz'
    with tarfile.open(archive, 'w:gz') as t:
        info = tarfile.TarInfo('top/../../evil')
        info.size = 1
        t.addfile(info, io.BytesIO(b'x'))
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    monkeypatch.setattr(datasets.paths, 'EXTERNAL_DIR', tmp_path / 'external')
    monkeypatch.setattr(datasets, '_download', lambda url, dest: dest.write_bytes(archive.read_bytes()))
    with pytest.raises(RuntimeError, match='unsafe path'):
        datasets.fetch_tool(datasets.ToolSource('bad', 'https://example.org/bad.tar.gz', digest, 'test'))


def test_tool_sources_are_pinned():
    for s in datasets.load_tool_sources():
        assert len(s.sha256) == 64, s.tool


def test_split_archive_url():
    assert datasets.split_archive_url('https://x/a.gff') == ('https://x/a.gff', None)
    assert datasets.split_archive_url('https://x/r.zip#results/g/p.gff') == ('https://x/r.zip', 'results/g/p.gff')
    with pytest.raises(ValueError):
        datasets.split_archive_url('https://x/r.tar#p.gff')


def test_fetch_archive_member(tmp_path, monkeypatch):
    archive = tmp_path / 'src.zip'
    with zipfile.ZipFile(archive, 'w') as z:
        z.writestr('results/g/p.gff', 'payload\n')
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    downloads = []

    def fake_download(url, dest):
        downloads.append(url)
        shutil.copy(archive, dest)

    monkeypatch.setattr(datasets, '_download', fake_download)
    monkeypatch.setattr(paths, 'EXTERNAL_DIR', tmp_path / 'external')
    monkeypatch.setattr(paths, 'external_genome_dir', lambda g: tmp_path / 'external' / 'genomes' / g)
    for g in ('g1', 'g2'):
        src = datasets.Source(g, 'silver', 'https://x/src.zip#results/g/p.gff', digest, '')
        assert datasets.fetch_source(src).read_text() == 'payload\n'
    assert downloads == ['https://x/src.zip']   # the archive is downloaded once and shared
    bad = datasets.Source('g3', 'silver', 'https://x/src.zip#results/g/p.gff', '0' * 64, '')
    with pytest.raises(RuntimeError):
        datasets.fetch_source(bad)


def test_split_extractor_url():
    assert datasets.split_extractor_url('https://x/a.gff') == ('https://x/a.gff', None)
    assert datasets.split_extractor_url('https://x/a.xlsx#extract=synech_6803_nterm') == (
        'https://x/a.xlsx', 'synech_6803_nterm',
    )
    with pytest.raises(ValueError):
        datasets.split_extractor_url('https://x/a.xlsx#extract=nonexistent')


def _mini_synech_xlsx(path):
    """Build a tiny valid .xlsx matching Hadjeras et al. (2026) Table S2 layout."""
    wb = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"'
        ' xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
        '<sheets><sheet name="Table S2" sheetId="1" r:id="rId1"/></sheets></workbook>'
    )
    rels = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet"'
        ' Target="worksheets/sheet1.xml"/></Relationships>'
    )

    def _row(idx, cells):
        parts = [f'<row r="{idx}">']
        for col, val in cells.items():
            parts.append(f'<c r="{col}{idx}" t="inlineStr"><is><t>{val}</t></is></c>')
        parts.append('</row>')
        return ''.join(parts)

    sheet_rows = [
        _row(1, {'A': 'Kazusa'}),
        _row(2, {'A': 'Location'}),
        _row(3, {
            'B': 'Genome', 'E': 'Start', 'F': 'Stop', 'G': 'Strand', 'H': 'Locus_tag',
            'N': 'N-term', 'O': 'Start', 'Y': 'KZS start corrected', 'Z': 'Detected N-Terminal Peptide',
            'AB': 'Tryptic', 'AD': 'Start', 'AQ': 'Tryptic',
        }),
        # Clean '+' confirmed start (corrected +6 bp downstream)
        _row(4, {'B': 'chr1', 'E': '100', 'F': '400', 'G': '+', 'H': 'g1', 'N': 'Yes', 'O': '106', 'Y': 'Yes', 'Z': 'MABC'}),
        # Clean '-' confirmed start (unchanged)
        _row(5, {'B': 'chr1', 'E': '500', 'F': '800', 'G': '-', 'H': 'g2', 'N': 'Yes', 'O': '800', 'Y': '', 'Z': 'MDEF'}),
        # Excluded: not confirmed
        _row(6, {'B': 'chr1', 'E': '900', 'F': '1200', 'G': '+', 'H': 'g3', 'N': '', 'O': '900'}),
        # Excluded: preceding tryptic cleavage
        _row(7, {'B': 'chr1', 'E': '1300', 'F': '1600', 'G': '+', 'H': 'g4', 'N': 'Yes', 'O': '1300', 'AB': 'Yes'}),
        # Excluded: distant paralog coordinate (>1000 bp shift)
        _row(8, {'B': 'chr1', 'E': '2000', 'F': '2300', 'G': '+', 'H': 'g5', 'N': 'Yes', 'O': '90000'}),
    ]
    sheet = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        '<sheetData>' + ''.join(sheet_rows) + '</sheetData></worksheet>'
    )
    _zip(path, {
        'xl/workbook.xml': wb,
        'xl/_rels/workbook.xml.rels': rels,
        'xl/worksheets/sheet1.xml': sheet,
    })


def test_fetch_extractor_synech_6803(tmp_path, monkeypatch):
    xlsx = tmp_path / 'supp.xlsx'
    _mini_synech_xlsx(xlsx)
    digest = hashlib.sha256(xlsx.read_bytes()).hexdigest()
    monkeypatch.setattr(datasets, '_download', lambda url, dest: shutil.copy(xlsx, dest))
    monkeypatch.setattr(paths, 'EXTERNAL_DIR', tmp_path / 'external')
    monkeypatch.setattr(paths, 'external_genome_dir', lambda g: tmp_path / 'external' / 'genomes' / g)
    src = datasets.Source('syn', 'verified', 'https://x/supp.xlsx#extract=synech_6803_nterm', digest, '')
    out = datasets.fetch_source(src)
    lines = [l for l in out.read_text().splitlines() if l and not l.startswith('#')]
    assert len(lines) == 2
    assert lines[0].split('\t')[:7] == ['chr1', 'Hadjeras2026', 'CDS', '106', '400', '.', '+']
    assert 'kzs_corrected=yes' in lines[0]
    assert lines[1].split('\t')[:7] == ['chr1', 'Hadjeras2026', 'CDS', '500', '800', '.', '-']
    assert 'kzs_corrected=no' in lines[1]
