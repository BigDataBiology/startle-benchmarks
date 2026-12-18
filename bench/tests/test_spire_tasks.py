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
