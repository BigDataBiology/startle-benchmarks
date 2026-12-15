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
