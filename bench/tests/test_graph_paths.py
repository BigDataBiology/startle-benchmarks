"""The task graph passes paths relative to the repository root and hashes
inputs by content, so that a store holds on any machine."""

from jug.hash import hash_one

from bench import graph, paths


def _input_hash(monkeypatch, root, content):
    f = root / 'external' / 'genomes' / 'g1' / 'genome.fna'
    f.parent.mkdir(parents=True)
    f.write_text(content)
    monkeypatch.setattr(paths, 'ROOT', root)
    graph._input.cache_clear()
    arg = graph._input(f)
    assert arg.obj == 'external/genomes/g1/genome.fna'
    return hash_one(arg)


def test_input_hash_does_not_depend_on_root(tmp_path, monkeypatch):
    a = _input_hash(monkeypatch, tmp_path / 'here', '>c\nACGT\n')
    b = _input_hash(monkeypatch, tmp_path / 'there' / 'deeper', '>c\nACGT\n')
    c = _input_hash(monkeypatch, tmp_path / 'changed', '>c\nACGA\n')
    graph._input.cache_clear()
    assert a == b
    assert a != c


def test_none_input():
    assert graph._input(None) is None


def test_relative_and_resolve(tmp_path, monkeypatch):
    monkeypatch.setattr(paths, 'ROOT', tmp_path)
    p = tmp_path / 'generated' / 'runs' / 'x.gff'
    assert paths.relative(p) == 'generated/runs/x.gff'
    assert paths.resolve(paths.relative(p)) == p
    assert str(paths.resolve("/abs/x.fna")) == "/abs/x.fna"   # absolute paths (the timing graph) pass through
