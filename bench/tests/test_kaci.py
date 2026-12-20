"""The benchmark's glue around kaci; the driver itself is tested in the fork
(test_kaci_run.py there)."""

import json
from pathlib import Path

import pytest

from bench import kaci


def test_settings_key():
    assert kaci.settings_key(2, kaci.TABLE) == 'mqc2-paper'
    assert kaci.settings_key(5, kaci.STANDARD) == 'mqc5-standard'
    other = kaci.TABLE.replace('S', 'C', 1)
    assert kaci.settings_key(2, other).startswith('mqc2-') and len(kaci.settings_key(2, other)) == len('mqc2-') + 8


def test_exclusion_key():
    try:
        k = kaci.settings_key(2, kaci.TABLE, kaci.CODETTA_EXCLUDE)
    except SystemExit as e:   # tool_source needs no fetch, but be safe
        pytest.skip(str(e))
    assert k.startswith('mqc2-paper-xcodetta.') and len(k) == len('mqc2-paper-xcodetta.') + 8
    assert kaci.settings_key(2, kaci.TABLE, tuple(reversed(kaci.CODETTA_EXCLUDE))) == k
    assert kaci.settings_key(2, kaci.TABLE, ('mito',)).startswith('mqc2-paper-x')
    assert kaci.settings_key(2, kaci.TABLE, kaci.NO_EXCLUDE) == 'mqc2-paper'


def test_codetta_lists():
    from bench import datasets
    try:
        res = datasets.tool_repo('codetta') / 'resources'
    except SystemExit as e:
        pytest.skip(str(e))
    assert all((res / f'{x}_pfams.txt').exists() for x in kaci.CODETTA_EXCLUDE)


def test_tables():
    diff = [i for i in range(64) if kaci.TABLE[i] != kaci.STANDARD[i]]
    assert [kaci.STANDARD[i] for i in diff] == ['*', '*', '*']


def test_name():
    assert kaci._name(Path('x/GCA_1.fna.gz')) == 'GCA_1'
    assert kaci._name(Path('mag.fa')) == 'mag'
    assert kaci._name(Path('a.fasta')) == 'a'


def _driver():
    try:
        return kaci.driver()
    except SystemExit as e:   # tool_repo: not fetched
        pytest.skip(str(e))


def test_parse(tmp_path):
    d = _driver()
    if d.PAPER_TABLE != kaci.TABLE or d.MAX_QUERY_COUNT != kaci.MAX_QUERY_COUNT:
        pytest.fail("the benchmark's settings no longer match the driver's defaults (the paper's)")
    res = {'version': '0.0.1'}
    for i, c in enumerate(d.CODONS):
        aa = 'W' if c == 'TGA' else kaci.STANDARD[i].replace('*', '?')
        res[c] = {a: float(a == aa) for a in d.AAS} | {'n_': 50}
    p = tmp_path / 'g.json'
    p.write_text(json.dumps(res))
    s = kaci.parse(p)
    assert s['tga'] == 'W' and s['kaci_table'] == 4 and s['tga_n'] == 50
