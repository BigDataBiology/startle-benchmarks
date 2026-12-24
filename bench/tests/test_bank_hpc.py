"""Unit tests for bench/bank_hpc.py: proGenomes4 + SPIRE union selection,
GTDB taxonomy parsing, contiguity/isolate preference, holdout toggle, sharding,
and distance-matrix caching."""

from pathlib import Path

import numpy as np
import polars as pl
import pytest

from bench import bank_hpc


def _write_tsv(path: Path, df: pl.DataFrame) -> Path:
    df.write_csv(path, separator='\t')
    return path


def test_parse_gtdb_taxonomy():
    t = bank_hpc.parse_gtdb_taxonomy(
        'd__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;f__Enterobacteriaceae;g__Escherichia;s__Escherichia coli'
    )
    assert t == {
        'domain': 'Bacteria', 'phylum': 'Pseudomonadota', 'class': 'Gammaproteobacteria',
        'order': 'Enterobacterales', 'family': 'Enterobacteriaceae', 'genus': 'Escherichia',
        'species': 'Escherichia coli',
    }
    empty = bank_hpc.parse_gtdb_taxonomy('d__Archaea;p__Thermoproteota;c__;o__Sulfolobales;f__;g__;s__')
    assert empty['domain'] == 'Archaea'
    assert empty['order'] == 'Sulfolobales'
    assert empty['family'] is None and empty['genus'] is None


def test_select_union_prefers_progenomes4_and_contiguity_and_keeps_recoded_species(tmp_path):
    pg4 = _write_tsv(tmp_path / 'pg4.tsv', pl.DataFrame({
        'genome': ['pg_ecoli', 'pg_genA_iso', 'pg_t4_sp1'],
        'specI': ['sp_ecoli', 'sp_genA_1', 'sp_t4_1'],
        'gtdb_taxonomy': [
            'd__Bacteria;p__Pseudomonadota;c__Gamma;o__Ent;f__Enterobacteriaceae;g__Escherichia;s__E coli',
            'd__Bacteria;p__Bacillota;c__Bacilli;o__Lacto;f__FamX;g__GenA;s__GenA sp1',
            'd__Bacteria;p__Mycoplasmatota;c__Mollicutes;o__Mycoplasmatales;f__FamM;g__MycoX;s__MycoX sp1',
        ],
        'completeness': [99.0, 96.0, 92.0],
        'contamination': [0.1, 0.5, 0.2],
        'n_contigs': [1, 3, 2],
        'translation_table': [11, 11, 4],
    }))
    spire = _write_tsv(tmp_path / 'spire.tsv', pl.DataFrame({
        'genome_id': ['sp_genA_mag', 'sp_genB_frag', 'sp_genB_contig', 'sp_nogen_1', 'sp_nogen_2',
                      'sp_t4_sp2', 'sp_t25_sp1', 'sp_arch', 'sp_chimera'],
        'spire_cluster': ['c1', 'c2', 'c3', 'c4', 'c5', 'c6', 'c7', 'c8', 'c9'],
        'domain': ['Bacteria'] * 7 + ['Archaea', 'Bacteria'],
        'phylum': ['Bacillota', 'Actino', 'Actino', 'Chloroflexota', 'Chloroflexota',
                   'Mycoplasmatota', 'Patescibacteria', 'Halobacteriota', 'Actino'],
        'class': ['C'] * 9,
        'order': ['O', 'O', 'O', 'OrdU', 'OrdU', 'Mycoplasmatales', 'Absconditabacterales', 'Halo', 'O'],
        'family': ['FamX', 'FamY', 'FamY', 'FamU', 'FamU', 'FamM', 'FamP', 'FamA', 'FamZ'],
        'genus': ['GenA', 'GenB', 'GenB', None, None, 'MycoX', 'AbsGen', 'ArchGen', 'GenZ'],
        'species': [None] * 9,
        'completeness': [99.9, 99.5, 95.0, 96.0, 92.0, 91.0, 88.0, 94.0, 99.0],
        'contamination': [0.0, 0.1, 0.5, 0.2, 0.4, 0.5, 1.0, 0.3, 0.1],
        'n_contigs': [80, 450, 45, 50, 70, 30, 40, 25, 10],
        'gunc_pass': [True, True, True, True, True, True, True, True, False],
        'translation_table': [11, 11, 11, 11, 11, 4, 4, 11, 11],
    }))

    df_pg = bank_hpc._normalize_metadata(pg4, 'progenomes4', '/pg/{genome_id}.fna.gz')
    df_sp = bank_hpc._normalize_metadata(spire, 'spire', '/sp/{genome_id}.fa.gz')

    # Production (no holdout): includes Enterobacteriaceae.
    prod = bank_hpc.select_union_clades([df_pg, df_sp], holdout_benchmark_families=False)
    ids = set(prod['genome_id'].to_list())
    assert 'pg_ecoli' in ids
    # proGenomes4 isolate beats higher-completeness SPIRE MAG for GenA.
    assert 'pg_genA_iso' in ids and 'sp_genA_mag' not in ids
    # Contiguous MAG (45 contigs <= 200) beats fragmented MAG (450 contigs) for GenB.
    assert 'sp_genB_contig' in ids and 'sp_genB_frag' not in ids
    # No-genus fallback collapses FamU to 1 best rep.
    assert 'sp_nogen_1' in ids and 'sp_nogen_2' not in ids
    # Both species of recoded genus MycoX are kept!
    assert 'pg_t4_sp1' in ids and 'sp_t4_sp2' in ids
    # Patescibacteria Absconditabacterales is classified as t25 and kept at comp=88 >= 85.
    assert 'sp_t25_sp1' in ids
    assert prod.filter(pl.col('genome_id') == 'sp_t25_sp1')['stratum_hint'].item() == 't25'
    # Archaea kept as a11; GUNC-fail chimera dropped.
    assert prod.filter(pl.col('genome_id') == 'sp_arch')['stratum_hint'].item() == 'a11'
    assert 'sp_chimera' not in ids

    # Benchmark holdout excludes Enterobacteriaceae.
    held = bank_hpc.select_union_clades([df_pg, df_sp], holdout_benchmark_families=True)
    assert 'pg_ecoli' not in set(held['genome_id'].to_list())
    assert 'pg_genA_iso' in set(held['genome_id'].to_list())

    # Named-genera-only excludes FamU no-genus rep.
    named = bank_hpc.select_union_clades([df_pg, df_sp], include_no_genus=False)
    assert 'sp_nogen_1' not in set(named['genome_id'].to_list())


def test_gunc_pass_float_and_null_handling(tmp_path):
    # SPIRE metadata encodes gunc_pass as Float64 1.0 (pass) / empty (fail).
    p = tmp_path / 'spire_float.tsv'
    p.write_text(
        'genome_id\tspire_cluster\tdomain\tphylum\tfamily\tgenus\tcompleteness\tcontamination\tn_contigs\tgunc_pass\n'
        'g_pass\tc1\tBacteria\tP1\tF1\tG1\t95.0\t0.5\t10\t1.0\n'
        'g_null\tc2\tBacteria\tP1\tF2\tG2\t95.0\t0.5\t10\t\n'
        'g_zero\tc3\tBacteria\tP1\tF3\tG3\t95.0\t0.5\t10\t0.0\n'
    )
    df = bank_hpc._normalize_metadata(p, 'spire', '/sp/{genome_id}.fa.gz')
    sel = bank_hpc.select_union_clades([df])
    assert sel['genome_id'].to_list() == ['g_pass']


def test_sharding_partitions_cleanly():
    rows = [{'genome_id': f'g{i}'} for i in range(10)]
    shards = [bank_hpc.shard_rows(rows, *bank_hpc.parse_shard(f'{i}/3')) for i in range(3)]
    flat = [r['genome_id'] for s in shards for r in s]
    assert sorted(flat) == sorted(r['genome_id'] for r in rows)
    assert len(flat) == len(rows)
    with pytest.raises(ValueError):
        bank_hpc.parse_shard('3/3')


def test_dist_cache_roundtrip(tmp_path):
    hex_lines = [' '.join(['1.0'] * 16) for _ in range(256)]
    ctx_lines = ['1 2 3 4' for _ in range(45)] * 3
    entries = []
    for i, gc_bg in enumerate([('300 200 200 300', '80 15 5'), ('200 300 300 200', '60 30 10')]):
        p = tmp_path / f'g{i}.model'
        p.write_text('\n'.join([
            'startle-model v1',
            'table 11',
            f'bg_bases {gc_bg[0]}',
            'hexamers_coding 4096',
            *hex_lines,
            f'starts {gc_bg[1]} 100 100 100 1 1 1',
            'context 1',
            *ctx_lines,
        ]) + '\n')
        entries.append((f'g{i}', 11, p, {'genome_id': f'g{i}', 'family': 'F1'}))
    cache_dir = tmp_path / 'cache'
    d1, g1 = bank_hpc.load_or_compute_dist('b11', entries, workers=1, dist_cache=cache_dir)
    assert any(cache_dir.glob('b11_2_*.npz'))
    d2, g2 = bank_hpc.load_or_compute_dist('b11', entries, workers=1, dist_cache=cache_dir)
    assert np.array_equal(d1, d2)
    assert g1 == g2
