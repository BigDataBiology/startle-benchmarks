"""Unit tests for bench/bank_hpc.py: proGenomes4 + SPIRE union selection,
GTDB taxonomy parsing, contiguity/isolate preference, holdout toggle, sharding,
required Codetta verification (>= 100 TGA columns), and distance-matrix caching."""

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
    # Both species of recoded genus MycoX are kept as recoded candidates.
    assert 'pg_t4_sp1' in ids and 'sp_t4_sp2' in ids
    # Patescibacteria Absconditabacterales kept as recoded candidate at comp=88 >= 85.
    assert 'sp_t25_sp1' in ids
    assert prod.filter(pl.col('genome_id') == 'sp_t25_sp1')['stratum_hint'].item() == 'recoded_cand'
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


def test_group_trained_models_requires_codetta_and_enforces_min_tga(tmp_path):
    models_dir = tmp_path / 'models'
    codetta_dir = tmp_path / 'codetta'
    models_dir.mkdir()
    codetta_dir.mkdir()

    # Models: startle called table 11 for b_std & a_std; table 4 for 6 genomes.
    for gid, tbl in [
        ('b_std', 11), ('a_std', 11),
        ('ok_t4', 4), ('ok_t25', 4), ('weak_t4', 4), ('other_code', 4),
        ('fp_t11_sp1', 4), ('fp_t11_sp2', 4),
    ]:
        (models_dir / f'{gid}.model').write_text(f'startle-model v1\ntable {tbl}\n')
    # Re-trained .t11.model files for the two genomes Codetta reverted to table 11.
    for gid in ('fp_t11_sp1', 'fp_t11_sp2'):
        (models_dir / f'{gid}.t11.model').write_text('startle-model v1\ntable 11\n')

    rows = [
        {'genome_id': 'b_std', 'source': 'spire', 'domain': 'Bacteria', 'genus_clade_key': 'GenStd',
         'completeness': 95.0, 'contamination': 0.5, 'n_contigs': 20},
        {'genome_id': 'a_std', 'source': 'spire', 'domain': 'Archaea', 'genus_clade_key': 'ArchStd',
         'completeness': 95.0, 'contamination': 0.5, 'n_contigs': 20},
        {'genome_id': 'ok_t4', 'source': 'spire', 'domain': 'Bacteria', 'genus_clade_key': 'Myco',
         'completeness': 92.0, 'contamination': 0.5, 'n_contigs': 15},
        {'genome_id': 'ok_t25', 'source': 'spire', 'domain': 'Bacteria', 'genus_clade_key': 'Abs',
         'completeness': 90.0, 'contamination': 0.5, 'n_contigs': 25},
        {'genome_id': 'weak_t4', 'source': 'spire', 'domain': 'Bacteria', 'genus_clade_key': 'WeakG',
         'completeness': 91.0, 'contamination': 1.5, 'n_contigs': 40},
        {'genome_id': 'other_code', 'source': 'spire', 'domain': 'Bacteria', 'genus_clade_key': 'ExoticG',
         'completeness': 91.0, 'contamination': 0.5, 'n_contigs': 20},
        {'genome_id': 'fp_t11_sp1', 'source': 'spire', 'domain': 'Bacteria', 'genus_clade_key': 'UBA3375',
         'completeness': 94.0, 'contamination': 0.5, 'n_contigs': 50},
        {'genome_id': 'fp_t11_sp2', 'source': 'progenomes4', 'domain': 'Bacteria', 'genus_clade_key': 'UBA3375',
         'completeness': 93.0, 'contamination': 0.2, 'n_contigs': 5},
    ]

    # Fails fast when Codetta verification is missing for startle-table-4 genomes.
    with pytest.raises(ValueError, match='lack required Codetta verification'):
        bank_hpc.group_trained_models(rows, models_dir, codetta_dir)

    # Provide summary.tsv covering all 6 startle-table-4 genomes (startle-t11
    # genomes b_std and a_std do NOT need Codetta!).
    pl.DataFrame({
        'genome_id': ['ok_t4', 'ok_t25', 'weak_t4', 'other_code', 'fp_t11_sp1', 'fp_t11_sp2'],
        'codetta_table': [4, 25, 4, None, 11, 11],
        'tga': ['W', 'G', 'W', 'C', '?', '?'],
        'tga_n_aligned': [250, 180, 75, 140, 2, 0],
        'tga_n_used': [210, 140, 62, 120, 0, 0],
        'other_reassigned': ['', '', '', '', '', ''],
    }).write_csv(codetta_dir / 'summary.tsv', separator='\t')

    by_grp, stats = bank_hpc.group_trained_models(rows, models_dir, codetta_dir, min_tga_used=100)
    assert stats['startle_t11'] == 2
    assert stats['startle_t4'] == 6
    assert stats['codetta_confirmed_t4'] == 1
    assert stats['codetta_confirmed_t25'] == 1
    assert stats['codetta_reverted_t11'] == 2
    assert stats['excluded_weak_codetta'] == 1
    assert stats['excluded_other_code'] == 1

    # b11 has b_std + 1 deduplicated rep for UBA3375 (progenomes4 isolate wins, using .t11.model!).
    assert [e[0] for e in by_grp['b11']] == ['b_std', 'fp_t11_sp2']
    fp_entry = [e for e in by_grp['b11'] if e[0] == 'fp_t11_sp2'][0]
    assert fp_entry[1] == 11 and fp_entry[2].name == 'fp_t11_sp2.t11.model'
    assert [e[0] for e in by_grp['a11']] == ['a_std']
    assert [e[0] for e in by_grp['t4']] == ['ok_t4']
    assert [e[0] for e in by_grp['t25']] == ['ok_t25']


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


def test_source_rank_contam_tier_and_max_genera_per_family():
    df = pl.DataFrame({
        'genome_id': [
            'GCF_1', 'GCA_1', 'MAG_1',       # same genus G1 -> RefSeq wins
            'GCA_2_hi', 'GCA_2_lo',          # same genus G2 -> contam < 2% wins over higher qscore? Wait: contam < 2 tier first
            'GCF_f1_g1', 'GCF_f1_g2', 'GCF_f1_g3',  # 3 b11 genera in FamCap
            'GCF_arch_1', 'GCF_arch_2', 'GCF_arch_3',  # 3 a11 genera in FamArch (never capped)
            'GCF_t4_1', 'GCF_t4_2', 'GCF_t4_3',  # 3 recoded species in FamMyco (never capped)
        ],
        'source': [
            'refseq', 'genbank', 'mag',
            'genbank', 'genbank',
            'refseq', 'refseq', 'refseq',
            'refseq', 'refseq', 'refseq',
            'refseq', 'refseq', 'refseq',
        ],
        'fasta_path': ['/f.fa'] * 14,
        'species_cluster': [f'sp{i}' for i in range(14)],
        'domain': ['Bacteria'] * 8 + ['Archaea'] * 3 + ['Bacteria'] * 3,
        'phylum': ['P1'] * 8 + ['PA'] * 3 + ['Mycoplasmatota'] * 3,
        'class': ['C'] * 14,
        'order': ['O'] * 11 + ['Mycoplasmatales'] * 3,
        'family': ['Fam1'] * 3 + ['Fam2'] * 2 + ['FamCap'] * 3 + ['FamArch'] * 3 + ['FamMyco'] * 3,
        'genus': [
            'G1', 'G1', 'G1',
            'G2', 'G2',
            'GC1', 'GC2', 'GC3',
            'GA1', 'GA2', 'GA3',
            'GM', 'GM', 'GM',
        ],
        'species': [f's{i}' for i in range(14)],
        'completeness': [93.0, 99.0, 99.5, 99.5, 95.0, 99.0, 97.0, 95.0, 95.0, 95.0, 95.0, 92.0, 92.0, 92.0],
        'contamination': [0.5, 0.1, 0.0, 3.0, 0.5, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.2, 0.2, 0.2],
        'n_contigs': [5, 2, 1, 10, 20, 1, 2, 3, 5, 5, 5, 5, 5, 5],
        'gunc_pass': [True] * 14,
        'table_hint': [11] * 11 + [4, 4, 4],
    })
    sel = bank_hpc.select_union_clades([df], max_genera_per_family=2)
    ids = set(sel['genome_id'].to_list())
    # RefSeq beats GenBank & MAG even with lower completeness.
    assert 'GCF_1' in ids and 'GCA_1' not in ids and 'MAG_1' not in ids
    # Low contamination (< 2%) beats 3% contamination even with lower completeness.
    assert 'GCA_2_lo' in ids and 'GCA_2_hi' not in ids
    # FamCap b11 capped at 2 best genera (GC1, GC2 kept; GC3 dropped).
    assert {'GCF_f1_g1', 'GCF_f1_g2'}.issubset(ids)
    assert 'GCF_f1_g3' not in ids
    # Archaea and recoded candidates are NOT capped.
    assert {'GCF_arch_1', 'GCF_arch_2', 'GCF_arch_3'}.issubset(ids)
    assert {'GCF_t4_1', 'GCF_t4_2', 'GCF_t4_3'}.issubset(ids)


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
    # Note: mixed_t4 is flagged and excluded BEFORE Codetta is required!
    by_grp, stats = bank_hpc.group_trained_models(rows, models_dir, codetta_dir)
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
        'fasta_path': ['/f.fa'] * 4,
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
        'gunc_pass': [True] * 4,
        'table_hint': [11] * 4,
    })
    for gid in df['genome_id'].to_list():
        (models_dir / f'{gid}.model').write_text('startle-model v1\ntable 11\n')

    sel_full = bank_hpc.select_union_clades([df], holdout_benchmark_families=False)
    sel_hold = bank_hpc.select_union_clades([df], holdout_benchmark_families=True)

    grp_via_select, _ = bank_hpc.group_trained_models(
        sel_hold.to_dicts(), models_dir, codetta_dir, holdout_benchmark_families=False
    )
    grp_via_group, stats = bank_hpc.group_trained_models(
        sel_full.to_dicts(), models_dir, codetta_dir, holdout_benchmark_families=True
    )
    assert stats['excluded_holdout'] == 2
    assert [e[0] for e in grp_via_group['b11']] == ['GCF_other1', 'GCF_other2']
    assert [e[0] for e in grp_via_group['b11']] == [e[0] for e in grp_via_select['b11']]
