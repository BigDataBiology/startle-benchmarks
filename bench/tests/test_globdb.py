"""Unit tests for bench/globdb.py: public downloader, MD5 verification,
escape-hatch resolution, metadata loading, and FASTA path resolution."""

import gzip
import hashlib
import io
import tarfile
from pathlib import Path

import pytest

from bench import globdb


def _make_fake_globdb(root: Path, compressed_tables: bool = False, chunked: bool = True) -> None:
    root.mkdir(parents=True, exist_ok=True)
    c2_text = (
        'Name\tCompleteness\tContamination\tCompleteness_Model_Used\tTranslation_Table_Used\t'
        'Coding_Density\tContig_N50\tAverage_Gene_Length\tGenome_Size\tGC_Content\tTotal_Coding_Sequences\t'
        'Total_Contigs\tMax_Contig_Length\tAdditional_Notes\n'
        'GCF_000005845.2\t99.9\t0.1\tNeural\t11\t0.88\t4600000\t310\t4600000\t0.51\t4300\t1\t4600000\tNone\n'
        'GCA_000123456.1\t96.5\t0.8\tNeural\t11\t0.89\t50000\t300\t3100000\t0.62\t2900\t40\t120000\tNone\n'
        'MAG_000000001\t93.0\t1.2\tNeural\t4\t0.91\t30000\t280\t900000\t0.27\t800\t18\t80000\tNone\n'
    )
    tax_text = (
        'GCF_000005845.2\td__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli\n'
        'GCA_000123456.1\td__Archaea;p__Thermoproteota;c__Nitrososphaeria;o__Nitrososphaerales;f__Nitrosopumilaceae;g__Nitrosopumilus;s__Nitrosopumilus sp1\n'
        'MAG_000000001\td__Bacteria;p__Mycoplasmatota;c__Mollicutes;o__Mycoplasmatales;f__Mycoplasmataceae;g__Mycoplasma;s__Mycoplasma sp1\n'
    )
    if compressed_tables:
        with gzip.open(root / 'globdb_r232_checkm2.tsv.gz', 'wt') as f:
            f.write(c2_text)
        with gzip.open(root / 'globdb_r232_taxonomy.tsv.gz', 'wt') as f:
            f.write(tax_text)
    else:
        (root / 'globdb_r232_checkm2.tsv').write_text(c2_text)
        (root / 'globdb_r232_taxonomy.tsv').write_text(tax_text)

    fa_root = root / globdb.FASTA_SUBDIR
    if chunked:
        (fa_root / 'R232CHUNK000').mkdir(parents=True)
        (fa_root / 'R232CHUNK001').mkdir(parents=True)
        (fa_root / 'R232CHUNK000' / 'GCF_000005845.2.fa.gz').write_bytes(b'fake')
        (fa_root / 'R232CHUNK000' / 'GCA_000123456.1.fa.gz').write_bytes(b'fake')
        (fa_root / 'R232CHUNK001' / 'MAG_000000001.fa.gz').write_bytes(b'fake')
    else:
        fa_root.mkdir(parents=True)
        (fa_root / 'GCF_000005845.2.fa.gz').write_bytes(b'fake')
        (fa_root / 'GCA_000123456.1.fa.gz').write_bytes(b'fake')
        (fa_root / 'MAG_000000001.fa.gz').write_bytes(b'fake')


def test_resolve_globdb_dir_precedence(tmp_path, monkeypatch):
    monkeypatch.delenv('GLOBDB_DIR', raising=False)
    default_dir = globdb.resolve_globdb_dir(None)
    assert default_dir.name == f'globdb_{globdb.RELEASE}'

    env_dir = tmp_path / 'env_mirror'
    monkeypatch.setenv('GLOBDB_DIR', str(env_dir))
    assert globdb.resolve_globdb_dir(None) == env_dir

    explicit = tmp_path / 'explicit_mirror'
    assert globdb.resolve_globdb_dir(explicit) == explicit


@pytest.mark.parametrize('compressed,chunked', [(False, True), (True, False)])
def test_load_metadata_and_resolve_fastas(tmp_path, compressed, chunked):
    root = tmp_path / 'globdb'
    _make_fake_globdb(root, compressed_tables=compressed, chunked=chunked)

    df = globdb.load_metadata(root)
    assert df.height == 3
    by_id = {r['genome_id']: r for r in df.to_dicts()}
    assert by_id['GCF_000005845.2']['source'] == 'refseq'
    assert by_id['GCF_000005845.2']['genus'] == 'Escherichia'
    assert by_id['GCF_000005845.2']['n_contigs'] == 1
    assert by_id['GCA_000123456.1']['source'] == 'genbank'
    assert by_id['GCA_000123456.1']['domain'] == 'Archaea'
    assert by_id['MAG_000000001']['source'] == 'mag'
    assert by_id['MAG_000000001']['table_hint'] == 4

    fmap = globdb.resolve_fasta_paths(root, set(by_id))
    assert set(fmap) == set(by_id)
    for gid, fp in fmap.items():
        assert Path(fp).exists()
        assert gid in Path(fp).name

    relmap = globdb.resolve_fasta_relpaths(root, set(by_id))
    assert set(relmap) == set(by_id)
    for gid, rel in relmap.items():
        assert not Path(rel).is_absolute()
        assert (root / rel).exists()


def test_fetch_verifies_md5_and_extracts(tmp_path, monkeypatch):
    # Build tiny synthetic archives and pin their MD5s in globdb.FILES.
    c2_gz = gzip.compress(b'Name\tCompleteness\n')
    tax_gz = gzip.compress(b'G1\td__Bacteria\n')
    tar_buf = io.BytesIO()
    with tarfile.open(fileobj=tar_buf, mode='w:gz') as tf:
        data = b'>c1\nATG\n'
        info = tarfile.TarInfo(name=f'{globdb.FASTA_SUBDIR}/R232CHUNK000/G1.fa')
        info.size = len(data)
        tf.addfile(info, io.BytesIO(data))
    tar_bytes = tar_buf.getvalue()

    payloads = {
        f'{globdb.BASE_URL}/globdb_r232_checkm2.tsv.gz': c2_gz,
        f'{globdb.BASE_URL}/globdb_r232_taxonomy.tsv.gz': tax_gz,
        f'{globdb.BASE_URL}/globdb_r232_genome_fasta.tar.gz': tar_bytes,
    }
    fake_files = {
        'globdb_r232_checkm2.tsv.gz': hashlib.md5(c2_gz).hexdigest(),
        'globdb_r232_taxonomy.tsv.gz': hashlib.md5(tax_gz).hexdigest(),
        'globdb_r232_genome_fasta.tar.gz': hashlib.md5(tar_bytes).hexdigest(),
    }
    monkeypatch.setattr(globdb, 'FILES', fake_files)

    calls: list[str] = []

    class _FakeResp(io.BytesIO):
        def __enter__(self):
            return self

        def __exit__(self, *args):
            self.close()

    def fake_urlopen(url):
        calls.append(url)
        return _FakeResp(payloads[url])

    monkeypatch.setattr(globdb.urllib.request, 'urlopen', fake_urlopen)

    dest = tmp_path / 'dl'
    globdb.fetch(dest=dest, metadata_only=False, extract=True)
    assert len(calls) == 3
    assert (dest / globdb.FASTA_SUBDIR / 'R232CHUNK000' / 'G1.fa').exists()

    # Second call hits MD5 cache with zero downloads.
    globdb.fetch(dest=dest, metadata_only=False, extract=True)
    assert len(calls) == 3

    # Corrupt file fails fast on MD5 check.
    (dest / 'globdb_r232_checkm2.tsv.gz').write_bytes(b'corrupt')
    with pytest.raises(ValueError, match='md5 mismatch'):
        globdb.fetch(dest=dest, metadata_only=True)
