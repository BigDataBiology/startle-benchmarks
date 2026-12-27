"""Unit tests for bench/bank_build.py: GlobDB r232 clade selection, FASTA
SHA-256 hashing & model comments, portable bank specs, warning-flag exclusion,
required Codetta verification (>= 100 TGA columns), holdout equivalence, and
distance-matrix caching."""

import gzip
import hashlib
from pathlib import Path

import numpy as np
import polars as pl
import pytest

from bench import bank_build


def test_select_clades_prefers_refseq_contiguity_low_contam_and_keeps_recoded_species():
    df = pl.DataFrame({
        'genome_id': [
            'GCF_ecoli', 'GCF_g1', 'GCA_g1', 'MAG_g1',
            'GCA_g2_frag', 'GCA_g2_contig',
            'GCA_g3_hi_contam', 'GCA_g3_lo_contam',
            'GCF_t4_sp1', 'MAG_t4_sp2', 'MAG_t25_sp1',
            'GCA_arch',
        ],
        'source': [
            'refseq', 'refseq', 'genbank', 'mag',
            'genbank', 'genbank',
            'genbank', 'genbank',
            'refseq', 'mag', 'mag',
            'genbank',
        ],
        'fasta_rel': [''] * 12,
        'species_cluster': [f'sp{i}' for i in range(12)],
        'domain': ['Bacteria'] * 11 + ['Archaea'],
        'phylum': ['Pseudomonadota', 'Bacillota', 'Bacillota', 'Bacillota',
                   'Actino', 'Actino', 'Actino', 'Actino',
                   'Mycoplasmatota', 'Mycoplasmatota', 'Patescibacteria', 'Halobacteriota'],
        'class': ['C'] * 12,
        'order': ['O'] * 8 + ['Mycoplasmatales', 'Mycoplasmatales', 'Absconditabacterales', 'Halo'],
        'family': ['Enterobacteriaceae', 'FamX', 'FamX', 'FamX',
                   'FamY', 'FamY', 'FamZ', 'FamZ',
                   'FamM', 'FamM', 'FamP', 'FamA'],
        'genus': ['Escherichia', 'GenA', 'GenA', 'GenA',
                  'GenB', 'GenB', 'GenC', 'GenC',
                  'MycoX', 'MycoX', 'AbsGen', 'ArchGen'],
        'species': [f's{i}' for i in range(12)],
        'completeness': [99.0, 94.0, 99.0, 99.5, 99.5, 95.0, 99.5, 95.0, 92.0, 91.0, 88.0, 94.0],
        'contamination': [0.1, 0.5, 0.1, 0.0, 0.1, 0.5, 3.0, 0.5, 0.2, 0.5, 1.0, 0.3],
        'n_contigs': [1, 3, 2, 1, 450, 45, 10, 20, 2, 30, 40, 25],
        'table_hint': [11, 11, 11, 11, 11, 11, 11, 11, 4, 4, 4, 11],
    })

    prod = bank_build.select_clades(df, holdout_benchmark_families=False)
    ids = set(prod['genome_id'].to_list())
    assert 'GCF_ecoli' in ids
    # RefSeq isolate beats GenBank & MAG even with lower completeness.
    assert 'GCF_g1' in ids and 'GCA_g1' not in ids and 'MAG_g1' not in ids
    # Contiguous assembly (<= 200 contigs) beats fragmented assembly.
    assert 'GCA_g2_contig' in ids and 'GCA_g2_frag' not in ids
    # Low contamination (< 2%) beats 3% contamination.
    assert 'GCA_g3_lo_contam' in ids and 'GCA_g3_hi_contam' not in ids
    # Both species of recoded genus MycoX are kept.
    assert 'GCF_t4_sp1' in ids and 'MAG_t4_sp2' in ids
    # Absconditabacterales kept as recoded candidate at comp=88 >= 85.
    assert prod.filter(pl.col('genome_id') == 'MAG_t25_sp1')['stratum_hint'].item() == 'recoded_cand'
    # Archaea routed to a11.
    assert prod.filter(pl.col('genome_id') == 'GCA_arch')['stratum_hint'].item() == 'a11'

    held = bank_build.select_clades(df, holdout_benchmark_families=True)
    assert 'GCF_ecoli' not in set(held['genome_id'].to_list())
    assert 'GCF_g1' in set(held['genome_id'].to_list())


def test_fasta_sha256_compression_independent_and_portable_spec(tmp_path):
    seq_bytes = b'>c1\nATGAAATTTGGGTAA\n'
    expected_sha = hashlib.sha256(seq_bytes).hexdigest()
    plain = tmp_path / 'g1.fa'
    plain.write_bytes(seq_bytes)
    gz = tmp_path / 'g1.fa.gz'
    with gzip.open(gz, 'wb') as f:
        f.write(seq_bytes)
    assert bank_build.fasta_sha256(plain) == expected_sha
    assert bank_build.fasta_sha256(gz) == expected_sha

    models_dir = tmp_path / 'work' / 'models'
    models_dir.mkdir(parents=True)
    m1 = models_dir / 'GCF_0001.1.model'
    m1.write_text(f'startle-model v1\ncomment genome=GCF_0001.1 fasta_sha256={expected_sha}\ntable 11\n')
    assert bank_build.read_model_fasta_sha256(m1) == expected_sha

    spec = tmp_path / 'work' / 'banks' / 'test.spec.tsv'
    bank_build.write_portable_spec(
        spec,
        clusters=[('b11_00', [m1])],
        base_dir=tmp_path / 'work',
        genome_by_model={m1: 'GCF_0001.1'},
        header_comment='globdb-r232 split=full',
    )
    lines = spec.read_text().splitlines()
    assert lines[0] == '# startle-bank-spec v1'
    assert lines[1] == '# globdb-r232 split=full'
    assert lines[2] == '# cluster\tmodel_path\tgenome_id\tfasta_sha256'
    assert lines[3] == f'b11_00\tmodels/GCF_0001.1.model\tGCF_0001.1\t{expected_sha}'
    # Must contain zero absolute machine paths.
    assert str(tmp_path) not in spec.read_text()


def test_group_trained_models_requires_codetta_and_enforces_min_tga(tmp_path):
    models_dir = tmp_path / 'models'
    codetta_dir = tmp_path / 'codetta'
    models_dir.mkdir()
    codetta_dir.mkdir()

    for gid, tbl in [
        ('b_std', 11), ('a_std', 11),
        ('ok_t4', 4), ('ok_t25', 4), ('weak_t4', 4), ('other_code', 4),
        ('fp_t11_sp1', 4), ('fp_t11_sp2', 4),
    ]:
        (models_dir / f'{gid}.model').write_text(f'startle-model v1\ntable {tbl}\n')
    for gid in ('fp_t11_sp1', 'fp_t11_sp2'):
        (models_dir / f'{gid}.t11.model').write_text('startle-model v1\ntable 11\n')

    rows = [
        {'genome_id': 'b_std', 'source': 'mag', 'domain': 'Bacteria', 'genus_clade_key': 'GenStd',
         'completeness': 95.0, 'contamination': 0.5, 'n_contigs': 20},
        {'genome_id': 'a_std', 'source': 'mag', 'domain': 'Archaea', 'genus_clade_key': 'ArchStd',
         'completeness': 95.0, 'contamination': 0.5, 'n_contigs': 20},
        {'genome_id': 'ok_t4', 'source': 'mag', 'domain': 'Bacteria', 'genus_clade_key': 'Myco',
         'completeness': 92.0, 'contamination': 0.5, 'n_contigs': 15},
        {'genome_id': 'ok_t25', 'source': 'mag', 'domain': 'Bacteria', 'genus_clade_key': 'Abs',
         'completeness': 90.0, 'contamination': 0.5, 'n_contigs': 25},
        {'genome_id': 'weak_t4', 'source': 'mag', 'domain': 'Bacteria', 'genus_clade_key': 'WeakG',
         'completeness': 91.0, 'contamination': 1.5, 'n_contigs': 40},
        {'genome_id': 'other_code', 'source': 'mag', 'domain': 'Bacteria', 'genus_clade_key': 'ExoticG',
         'completeness': 91.0, 'contamination': 0.5, 'n_contigs': 20},
        {'genome_id': 'fp_t11_sp1', 'source': 'mag', 'domain': 'Bacteria', 'genus_clade_key': 'UBA3375',
         'completeness': 94.0, 'contamination': 0.5, 'n_contigs': 50},
        {'genome_id': 'fp_t11_sp2', 'source': 'refseq', 'domain': 'Bacteria', 'genus_clade_key': 'UBA3375',
         'completeness': 93.0, 'contamination': 0.2, 'n_contigs': 5},
    ]

    with pytest.raises(ValueError, match='lack required Codetta verification'):
        bank_build.group_trained_models(rows, models_dir, codetta_dir)

    pl.DataFrame({
        'genome_id': ['ok_t4', 'ok_t25', 'weak_t4', 'other_code', 'fp_t11_sp1', 'fp_t11_sp2'],
        'codetta_table': [4, 25, 4, None, 11, 11],
        'tga': ['W', 'G', 'W', 'C', '?', '?'],
        'tga_n_aligned': [250, 180, 75, 140, 2, 0],
        'tga_n_used': [210, 140, 62, 120, 0, 0],
        'other_reassigned': ['', '', '', '', '', ''],
    }).write_csv(codetta_dir / 'summary.tsv', separator='\t')

    by_grp, stats = bank_build.group_trained_models(rows, models_dir, codetta_dir, min_tga_used=100)
    assert stats['startle_t11'] == 2
    assert stats['startle_t4'] == 6
    assert stats['codetta_confirmed_t4'] == 1
    assert stats['codetta_confirmed_t25'] == 1
    assert stats['codetta_reverted_t11'] == 2
    assert stats['excluded_weak_codetta'] == 1
    assert stats['excluded_other_code'] == 1

    assert [e[0] for e in by_grp['b11']] == ['b_std', 'fp_t11_sp2']
    fp_entry = [e for e in by_grp['b11'] if e[0] == 'fp_t11_sp2'][0]
    assert fp_entry[1] == 11 and fp_entry[2].name == 'fp_t11_sp2.t11.model'
    assert [e[0] for e in by_grp['a11']] == ['a_std']
    assert [e[0] for e in by_grp['t4']] == ['ok_t4']
    assert [e[0] for e in by_grp['t25']] == ['ok_t25']


def test_startle_warning_flags_exclude_chimeric_models(tmp_path):
    models_dir = tmp_path / 'models'
    codetta_dir = tmp_path / 'codetta'
    models_dir.mkdir()
    codetta_dir.mkdir()

    for gid, tbl in [('clean', 11), ('chimera', 11), ('mixed_t4', 4), ('note_only', 11)]:
        (models_dir / f'{gid}.model').write_text(f'startle-model v1\ntable {tbl}\n')
    (models_dir / 'chimera.flags').write_text('not_one_genome\n')
    (models_dir / 'mixed_t4.flags').write_text('mixed_code\n')
    (models_dir / 'note_only.flags').write_text('heterogeneous_contigs\n')

    rows = [
        {'genome_id': gid, 'source': 'mag', 'domain': 'Bacteria', 'genus_clade_key': gid,
         'completeness': 95.0, 'contamination': 0.5, 'n_contigs': 20}
        for gid in ('clean', 'chimera', 'mixed_t4', 'note_only')
    ]
    by_grp, stats = bank_build.group_trained_models(rows, models_dir, codetta_dir)
    assert stats['excluded_startle_flags'] == 2
    assert stats['startle_t4'] == 0
    assert [e[0] for e in by_grp['b11']] == ['clean', 'note_only']


def test_holdout_in_group_matches_holdout_in_select(tmp_path):
    models_dir = tmp_path / 'models'
    codetta_dir = tmp_path / 'codetta'
    models_dir.mkdir()
    codetta_dir.mkdir()

    df = pl.DataFrame({
        'genome_id': ['GCF_ecoli', 'GCF_bac_a', 'GCF_other1', 'GCF_other2'],
        'source': ['refseq'] * 4,
        'fasta_rel': ['r1', 'r2', 'r3', 'r4'],
        'species_cluster': ['s1', 's2', 's3', 's4'],
        'domain': ['Bacteria'] * 4,
        'phylum': ['Pseudomonadota', 'Bacillota', 'Actinomycetota', 'Bacteroidota'],
        'class': ['C'] * 4,
        'order': ['O'] * 4,
        'family': ['Enterobacteriaceae', 'Bacillaceae_A', 'FamNovel1', 'FamNovel2'],
        'genus': ['Escherichia', 'Bacillus_A', 'Gen1', 'Gen2'],
        'species': ['s1', 's2', 's3', 's4'],
        'completeness': [99.0] * 4,
        'contamination': [0.1] * 4,
        'n_contigs': [1] * 4,
        'table_hint': [11] * 4,
    })
    for gid in df['genome_id'].to_list():
        (models_dir / f'{gid}.model').write_text('startle-model v1\ntable 11\n')

    sel_full = bank_build.select_clades(df, holdout_benchmark_families=False)
    sel_hold = bank_build.select_clades(df, holdout_benchmark_families=True)

    grp_via_select, _ = bank_build.group_trained_models(
        sel_hold.to_dicts(), models_dir, codetta_dir, holdout_benchmark_families=False
    )
    grp_via_group, stats = bank_build.group_trained_models(
        sel_full.to_dicts(), models_dir, codetta_dir, holdout_benchmark_families=True
    )
    assert stats['excluded_holdout'] == 2
    assert [e[0] for e in grp_via_group['b11']] == ['GCF_other1', 'GCF_other2']
    assert [e[0] for e in grp_via_group['b11']] == [e[0] for e in grp_via_select['b11']]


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
    d1, g1 = bank_build.load_or_compute_dist('b11', entries, workers=1, dist_cache=cache_dir)
    assert any(cache_dir.glob('b11_2_*.npz'))
    d2, g2 = bank_build.load_or_compute_dist('b11', entries, workers=1, dist_cache=cache_dir)
    assert np.array_equal(d1, d2)
    assert g1 == g2
