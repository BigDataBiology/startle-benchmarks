from pathlib import Path

import polars as pl
import pytest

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


def test_select():
    ids = [f'm{i:02d}' for i in range(40)]
    rows = []
    sel = []
    gen = []
    for k, g in enumerate(ids):
        if k < 3:      # disagreements
            pro, st, exp, panel, genus = 4, 11, None, 'checkm2_4_elsewhere', 'X'
        elif k < 5:    # table 4 kept by startle, outside known lineages
            pro, st, exp, panel, genus = 4, 4, None, 'checkm2_4_elsewhere', 'Y'
        elif k < 7:    # UBA3375
            pro, st, exp, panel, genus = 11, 11, 4, 'alt_code', 'UBA3375'
        elif k < 17:
            pro, st, exp, panel, genus = 11, 11, None, 'near', None if k == 7 else 'Z'
        elif k < 27:
            pro, st, exp, panel, genus = 4, 4, 4, 'alt_code', 'Mycoplasma'
        elif k < 37:
            pro, st, exp, panel, genus = 4, 4, 25, 'alt_code', 'Absconditabacter'
        else:          # lineage expects 25, both say 11: not a control
            pro, st, exp, panel, genus = 11, 11, 25, 'alt_code', 'Gracilibacter'
        rows += [{'genome_id': g, 'caller': 'prodigal', 'Translation_Table_Used': pro},
                 {'genome_id': g, 'caller': 'startle-x-auto', 'Translation_Table_Used': st}]
        sel.append({'genome_id': g, 'panels': panel, 'expected_table': exp})
        gen.append({'genome_id': g, 'genus': genus})
    out = codetta.select(pl.DataFrame(rows), pl.DataFrame(sel), pl.DataFrame(gen), 'startle-x-auto', 4)
    by = {s: sorted(d['genome_id']) for (s,), d in out.group_by('set')}
    assert by['disagree'] == ['m00', 'm01', 'm02']
    assert by['checkm2_4_kept'] == ['m03', 'm04']
    assert by['uba3375'] == ['m05', 'm06']
    assert len(by['control_11']) == len(by['control_4']) == len(by['control_25']) == 4
    assert all(7 <= int(g[1:]) < 17 for g in by['control_11'])
    big = codetta.select(pl.DataFrame(rows), pl.DataFrame(sel), pl.DataFrame(gen), 'startle-x-auto', 10)
    assert 'm07' in big.filter(pl.col('set') == 'control_11')['genome_id']   # no genus: still a control
    assert all(27 <= int(g[1:]) < 37 for g in by['control_25'])
    assert not out['genome_id'].is_duplicated().any()
    again = codetta.select(pl.DataFrame(rows), pl.DataFrame(sel), pl.DataFrame(gen), 'startle-x-auto', 4)
    assert again.equals(out)
    with pytest.raises(ValueError):
        codetta.select(pl.DataFrame(rows), pl.DataFrame(sel), pl.DataFrame(gen), 'startle-y-auto', 4)


def test_paths_are_codetta_safe():
    import re
    v = '3a118055+pfam.6cce99a1+hmmer.3.3.2+seed.0'
    for p in (paths.codetta_resources(v), paths.codetta_output(v, 'spire_mag_001'),
              paths.codetta_workdir(v, 'spire_mag_001')):
        s = str(p.relative_to(paths.GENERATED_DIR))
        assert re.sub(r'[^~/\\.\d\w-]', '_', s) == s
