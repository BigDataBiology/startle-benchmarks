import gzip

import pytest

from bench import ena_mags
from bench.spire import DownloadError

PORTAL = (
    'accession\tassembly_name\tversion\tsample_accession\tassembly_level\twgs_set\tsequence_accession\t'
    'base_count\tcompleteness_score\tcontamination_score\tscientific_name\ttax_id\n'
    'GCA_2\tM2\t1\tS2\tcomplete genome\t\tOZ1.1\t8\t99\t0\tX\t2\n'
    'GCA_1\tM1\t1\tS1\tcontig\tABCD01\t\t12\t90\t1\tY\t1\n'
    'GCA_3\tM3\t1\tS3\tcontig\tABCE01\t\t0\t90\t1\tY\t1\n'
)

WGS = (b'>ENA|ABCD010000001|ABCD010000001.1 Y isolate M1 genome assembly, contig: M1_1\nACGTAC\n'
       b'>ENA|ABCD010000002|ABCD010000002.1 Y isolate M1 genome assembly, contig: M1_2\nACG\nTAC\n')
SEQ = b'>ENA|OZ1|OZ1.1 X isolate M2 genome assembly, chromosome: 1\nACGTACGT\n'
M3 = b'>ENA|ABCE010000001|ABCE010000001.1 Y isolate M3 genome assembly, contig: M3_1\nACGTA\n'


def _rows():
    return ena_mags.parse_portal(PORTAL).to_dicts()


def test_parse_portal():
    rows = _rows()
    assert [r['mag'] for r in rows] == ['M1', 'M2', 'M3']
    assert [r['file_id'] for r in rows] == ['ABCD01', 'OZ1.1', 'ABCE01']
    assert ena_mags.url(rows[0]) == 'https://ftp.ebi.ac.uk/pub/databases/ena/wgs/public/abc/ABCD01.fasta.gz'
    assert ena_mags.url(rows[1]) == 'https://www.ebi.ac.uk/ena/browser/api/fasta/OZ1.1'
    with pytest.raises(ValueError):
        ena_mags.parse_portal(PORTAL.replace('\t\tOZ1.1', '\tABCF01\tOZ1.1'))


def test_verify():
    m1, m2, m3 = _rows()
    assert ena_mags.verify(WGS, m1).bp == 12
    assert ena_mags.verify(M3, m3).bp == 5   # base_count 0: length not checked
    with pytest.raises(ValueError, match='base_count'):
        ena_mags.verify(SEQ[:-3] + b'\n', m2)
    with pytest.raises(ValueError, match='name M2'):
        ena_mags.verify(SEQ.replace(b'M2', b'M9'), m2)
    with pytest.raises(ValueError):
        ena_mags.verify(b'ACGT\n', m2)


def test_fetch_mags(tmp_path):
    rows = _rows()
    local = tmp_path / 'local'
    local.mkdir()
    (local / 'ABCD01.fasta.gz').write_bytes(gzip.compress(WGS))
    dest = lambda f: tmp_path / 'mags' / f'{f}.fasta.gz'   # noqa: E731
    asked = []

    def get(url):
        asked.append(url)
        if url.endswith('OZ1.1'):
            return SEQ
        raise DownloadError('HTTP 404')

    pins, saved = {}, []
    copied, downloaded, failed = ena_mags.fetch_mags(rows, pins, dest, local=local, get=get, interval=0,
                                                     save_pins=lambda p: saved.append(dict(p)))
    assert (copied, downloaded) == (1, 1)
    assert set(failed) == {'ABCE01'} and not dest('ABCE01').exists()
    assert asked == [ena_mags.url(rows[1]), ena_mags.url(rows[2])]   # M1 came from the local copy
    assert gzip.decompress(dest('OZ1.1').read_bytes()) == SEQ
    assert set(pins) == {'ABCD01', 'OZ1.1'} and saved[-1] == pins

    # Present and pinned: nothing is fetched again
    asked.clear()
    assert ena_mags.fetch_mags(rows[:2], pins, dest, get=get, interval=0)[:2] == (0, 0)
    assert not asked

    # A file that no longer matches its pin is refused
    dest('OZ1.1').unlink()
    _, _, failed = ena_mags.fetch_mags(rows[:2], pins, dest, get=lambda u: SEQ.replace(b'ACGTACGT', b'TTTTTTTT'),
                                       interval=0)
    assert 'checksum mismatch' in failed['OZ1.1'] and not dest('OZ1.1').exists()
