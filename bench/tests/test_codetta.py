from pathlib import Path

from bench import codetta, paths

DATA = Path(__file__).with_name('data')


def test_parse_mycoplasma():
    """Codetta on M. genitalium G37 (table 4): TGA read as W."""
    r = codetta.parse(DATA / 'mgen_g37.genetic_code.out')
    assert r['code'][codetta.TGA] == 'W'
    assert r['tga'] == 'W'
    assert r['codetta_table'] == 4
    assert r['tga_n_aligned'] == 313 and r['tga_n_used'] == 311
    assert r['tga_logp_W'] == 0.0 and r['tga_logp_G'] < -1000
    assert r['other_reassigned'] == ''
    assert len(r['code']) == 64


def test_codon_order():
    codons = codetta._codons()
    assert codons[0] == 'TTT' and codons[codetta.TGA] == 'TGA' and codons[-1] == 'GGG'
    assert ''.join(codetta.STANDARD[codons.index(c)] for c in ('ATG', 'TAA', 'TAG', 'TGA', 'TGG')) == 'M***W'


def _with_code(tmp_path, code, tga_row='TGA       ?          *         ?        0          0         '):
    text = (DATA / 'mgen_g37.genetic_code.out').read_text().splitlines()
    i = text.index('# Final genetic code inference')
    text[i + 1] = code
    j = next(k for k, line in enumerate(text) if line.startswith('TGA '))
    text[j] = tga_row
    p = tmp_path / 'x.out'
    p.write_text('\n'.join(text))
    return p


def test_parse_tables(tmp_path):
    std = codetta.STANDARD.replace('*', '?')
    r = codetta.parse(_with_code(tmp_path, std))
    assert r['tga'] == '?' and r['codetta_table'] == 11 and r['other_reassigned'] == ''
    gly = std[:codetta.TGA] + 'G' + std[codetta.TGA + 1:]
    r = codetta.parse(_with_code(tmp_path, gly, 'TGA       G          *         Y        12         12        '))
    assert r['tga'] == 'G' and r['codetta_table'] == 25
    # another codon reassigned: reported, the table still from TGA
    odd = gly[:codetta._codons().index('AGG')] + 'M' + gly[codetta._codons().index('AGG') + 1:]
    r = codetta.parse(_with_code(tmp_path, odd, 'TGA       G          *         Y        12         12        '))
    assert r['other_reassigned'] == 'AGG:R>M'
    r = codetta.parse(_with_code(tmp_path, std[:codetta.TGA] + 'C' + std[codetta.TGA + 1:],
                                 'TGA       C          *         Y        12         12        '))
    assert r['codetta_table'] is None


def test_paths_are_codetta_safe():
    import re
    v = '3a118055+pfam.6cce99a1+hmmer.3.3.2+seed.0'
    for p in (paths.codetta_resources(v), paths.codetta_output(v, 'spire_mag_001'),
              paths.codetta_workdir(v, 'spire_mag_001')):
        s = str(p.relative_to(paths.GENERATED_DIR))
        assert re.sub(r'[^~/\\.\d\w-]', '_', s) == s
