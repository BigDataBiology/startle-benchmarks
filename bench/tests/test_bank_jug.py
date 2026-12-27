"""End-to-end test of the Jug HPC bank graph (bench/jug_bank.py & bench/bank_tasks.py)
using a local Jug store and stubbed startle / Codetta runners."""

import json
from pathlib import Path

import jug
import jug.jug
import polars as pl
import pytest

from bench import bank_hpc, bank_tasks, codetta as codetta_mod, jug_bank


def _fake_model_text(table: int, gc_high: bool) -> str:
    hex_lines = [' '.join(['1.0'] * 16) for _ in range(256)]
    ctx_lines = ['1 2 3 4' for _ in range(45)] * 3
    bg = '200 300 300 200' if gc_high else '300 200 200 300'
    st = '50 40 10' if gc_high else '80 15 5'
    return '\n'.join([
        'startle-model v1',
        f'table {table}',
        f'bg_bases {bg}',
        'hexamers_coding 4096',
        *hex_lines,
        f'starts {st} 100 100 100 1 1 1',
        'context 1',
        *ctx_lines,
    ]) + '\n'


def test_jug_bank_end_to_end(tmp_path, monkeypatch):
    # Create dummy FASTAs and a fake startle binary.
    fa_dir = tmp_path / 'fastas'
    fa_dir.mkdir()
    for gid in ('b1', 'b2', 'a1', 't4_ok', 't25_ok', 't4_weak', 'fp_11'):
        (fa_dir / f'{gid}.fa').write_text('>c1\n' + 'ATG' * 100 + '\n')

    fake_bin = tmp_path / 'fake_startle'
    fake_bin.write_text('#!/bin/sh\nexit 0\n')
    fake_bin.chmod(0o755)

    spire = tmp_path / 'spire.tsv'
    pl.DataFrame({
        'genome_id': ['b1', 'b2', 'a1', 't4_ok', 't25_ok', 't4_weak', 'fp_11'],
        'spire_cluster': ['c1', 'c2', 'c3', 'c4', 'c5', 'c6', 'c7'],
        'domain': ['Bacteria', 'Bacteria', 'Archaea', 'Bacteria', 'Bacteria', 'Bacteria', 'Bacteria'],
        'phylum': ['P1', 'P2', 'PA', 'PM', 'PP', 'PM', 'P1'],
        'class': ['C'] * 7,
        'order': ['O', 'O', 'O', 'Mycoplasmatales', 'Absconditabacterales', 'Mycoplasmatales', 'Mycoplasmatales'],
        'family': ['F1', 'F2', 'FA', 'FM', 'FP', 'FM', 'F3'],
        'genus': ['G1', 'G2', 'GA', 'GM', 'GP', 'GW', 'GFP'],
        'species': [None] * 7,
        'completeness': [96.0, 95.0, 94.0, 91.0, 90.0, 89.0, 93.0],
        'contamination': [0.5] * 7,
        'n_contigs': [10] * 7,
        'gunc_pass': [1.0] * 7,
        'translation_table': [11, 11, 11, 4, 4, 4, 4],
    }).write_csv(spire, separator='\t')

    # Stub startle training, Codetta verification, and `startle bank build`.
    startle_tables = {'b1': 11, 'b2': 11, 'a1': 11, 't4_ok': 4, 't25_ok': 4, 't4_weak': 4, 'fp_11': 4}
    codetta_calls = {
        't4_ok': {'codetta_table': 4, 'tga': 'W', 'tga_n_aligned': 200, 'tga_n_used': 180, 'other_reassigned': ''},
        't25_ok': {'codetta_table': 25, 'tga': 'G', 'tga_n_aligned': 150, 'tga_n_used': 130, 'other_reassigned': ''},
        't4_weak': {'codetta_table': 4, 'tga': 'W', 'tga_n_aligned': 60, 'tga_n_used': 55, 'other_reassigned': ''},
        'fp_11': {'codetta_table': 11, 'tga': '?', 'tga_n_aligned': 3, 'tga_n_used': 0, 'other_reassigned': ''},
    }

    def fake_train(row, binary, model_name, mpath, table_arg):
        gid = row['genome_id']
        tbl = 11 if table_arg == '11' else startle_tables[gid]
        mpath.write_text(_fake_model_text(tbl, gc_high=(gid in ('b2', 't25_ok'))))
        return True

    def fake_codetta_verify(args):
        row, models_dir, codetta_dir, resources, binary, model_name, codetta_jobs = args
        gid = row['genome_id']
        call = codetta_calls[gid]
        if call['codetta_table'] == 11:
            t11 = bank_hpc.model_path_for(models_dir, gid, forced_t11=True)
            fake_train(row, binary, model_name, t11, '11')
        return {'genome_id': gid, **call, 'ran': True, 'retrained_t11': call['codetta_table'] == 11}

    def fake_subproc_run(cmd, **kwargs):
        # `startle bank build -o <out> --spec <spec> ...`
        out = Path(cmd[cmd.index('-o') + 1])
        spec = Path(cmd[cmd.index('--spec') + 1])
        out.write_text(f'FAKE-BANK\n{spec.read_text()}')

    monkeypatch.setattr(bank_hpc, '_run_startle_train', fake_train)
    monkeypatch.setattr(bank_hpc, '_codetta_verify_one', fake_codetta_verify)
    monkeypatch.setattr(codetta_mod, 'version', lambda: 'test-codetta-v1')
    monkeypatch.setattr(codetta_mod, 'ensure_resources', lambda v: tmp_path / 'res')
    monkeypatch.setattr(bank_tasks.subprocess, 'run', fake_subproc_run)

    work = tmp_path / 'work'
    cfg = {
        'work_dir': str(work),
        'spire_meta': str(spire),
        'spire_fasta_template': str(fa_dir / '{genome_id}.fa'),
        'binary': str(fake_bin),
        'train_batch_size': 3,
        'min_tga_used': 100,
        'eval_holdout': False,
        'banks': [
            {'name': 'test_k4', 'k_bact': 2, 'k_arch': 1, 'k4': 1, 'k25': 1, 'weighting': 'inv_sqrt_family'},
        ],
    }
    cfg_path = tmp_path / 'bank.json'
    cfg_path.write_text(json.dumps(cfg))
    monkeypatch.setenv('BANK_CONFIG', str(cfg_path))

    # Execute the Jugfile through all barriers using a temporary Jug store.
    jugdir = str(tmp_path / 'bank.jugdata')
    jugfile = str(Path(jug_bank.__file__))
    with pytest.raises(SystemExit) as exc:
        jug.jug.main(['jug', 'execute', '--will-cite', '--jugdir', jugdir, jugfile])
    assert exc.value.code in (0, None)
    store, space = jug.jug.init(jugfile, jugdir)
    try:
        res = space['results']
        bank_info = jug.value(res['banks'][0])
        assert bank_info['n_models'] == 5  # 2 b11 + 1 a11 + 1 t4 + 1 t25
        stats = bank_info['stats']
        assert stats['startle_t11'] == 3
        assert stats['startle_t4'] == 4
        assert stats['codetta_confirmed_t4'] == 1
        assert stats['codetta_confirmed_t25'] == 1
        assert stats['codetta_reverted_t11'] == 1
        assert stats['excluded_weak_codetta'] == 1
        spec_text = Path(bank_info['spec']).read_text()
        assert 'fp_11.t11.model' in spec_text
        assert 't4_weak' not in spec_text
        assert 't4_ok.model' in spec_text
        assert 't25_ok.model' in spec_text
    finally:
        store.close()


def test_jug_bank_globdb_and_flag_exclusion(tmp_path, monkeypatch):
    gdb = tmp_path / 'globdb_mirror'
    chunk = gdb / 'globdb_r232_genome_fasta' / 'R232CHUNK000'
    chunk.mkdir(parents=True)
    gids = ['GCF_0001.1', 'GCF_ecoli.1', 'GCA_0002.1', 'MAG_t4_ok', 'MAG_t4_mixed']
    for gid in gids:
        (chunk / f'{gid}.fa.gz').write_bytes(b'fake')

    (gdb / 'globdb_r232_checkm2.tsv').write_text(
        'Name\tCompleteness\tContamination\tTranslation_Table_Used\tTotal_Contigs\n'
        'GCF_0001.1\t99.0\t0.1\t11\t1\n'
        'GCF_ecoli.1\t99.5\t0.1\t11\t1\n'
        'GCA_0002.1\t95.0\t0.5\t11\t15\n'
        'MAG_t4_ok\t92.0\t0.4\t4\t20\n'
        'MAG_t4_mixed\t91.0\t1.0\t4\t30\n'
    )
    (gdb / 'globdb_r232_taxonomy.tsv').write_text(
        'GCF_0001.1\td__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G1;s__S1\n'
        'GCF_ecoli.1\td__Bacteria;p__Pseudomonadota;c__Gamma;o__Ent;f__Enterobacteriaceae;g__Escherichia;s__E coli\n'
        'GCA_0002.1\td__Archaea;p__PA;c__CA;o__OA;f__FA;g__GA;s__SA\n'
        'MAG_t4_ok\td__Bacteria;p__Mycoplasmatota;c__Mollicutes;o__Mycoplasmatales;f__FM;g__GM;s__SM1\n'
        'MAG_t4_mixed\td__Bacteria;p__Mycoplasmatota;c__Mollicutes;o__Mycoplasmatales;f__FM;g__GM;s__SM2\n'
    )

    fake_bin = tmp_path / 'fake_startle'
    fake_bin.write_text('#!/bin/sh\nexit 0\n')
    fake_bin.chmod(0o755)

    codetta_seen: list[str] = []

    def fake_train(row, binary, model_name, mpath, table_arg):
        gid = row['genome_id']
        tbl = 4 if gid.startswith('MAG_t4') else 11
        mpath.write_text(_fake_model_text(tbl, gc_high=(gid in ('GCA_0002.1', 'GCF_ecoli.1'))))
        if gid == 'MAG_t4_mixed':
            mpath.with_suffix('.flags').write_text('mixed_code\n')
        return True

    def fake_codetta_verify(args):
        row = args[0]
        gid = row['genome_id']
        codetta_seen.append(gid)
        return {
            'genome_id': gid, 'codetta_table': 4, 'tga': 'W',
            'tga_n_aligned': 200, 'tga_n_used': 180, 'other_reassigned': '',
            'ran': True, 'retrained_t11': False,
        }

    def fake_subproc_run(cmd, **kwargs):
        out = Path(cmd[cmd.index('-o') + 1])
        spec = Path(cmd[cmd.index('--spec') + 1])
        out.write_text(f'FAKE-BANK\n{spec.read_text()}')

    def fake_eval(lengths, bank_path=None, binary=None, mode='startle-meta', **kwargs):
        return [{
            'len_bp': L, 'sens': 97.0, 'prec': 96.5, 'f1': 96.75,
            'comp_sens': 98.0, 'part_sens': 95.0, 'ver_start': 94.0, 'sil_start': 95.0,
            'tbl_acc': 100.0 if mode == 'startle-meta' else None,
            'dgc_p50': 0.01 if mode == 'startle-meta' else None,
            'dgc_p95': 0.03 if mode == 'startle-meta' else None,
            'sec': 1.0, 'mb_per_sec': 10.0,
        } for L in lengths]

    monkeypatch.setattr(bank_hpc, '_run_startle_train', fake_train)
    monkeypatch.setattr(bank_hpc, '_codetta_verify_one', fake_codetta_verify)
    monkeypatch.setattr(codetta_mod, 'version', lambda: 'test-codetta-v1')
    monkeypatch.setattr(codetta_mod, 'ensure_resources', lambda v: tmp_path / 'res')
    monkeypatch.setattr(bank_tasks.subprocess, 'run', fake_subproc_run)
    monkeypatch.setattr(bank_tasks.fragments, 'evaluate_meta_on_fragments', fake_eval)

    # Use $GLOBDB_DIR escape hatch with `globdb: true` and build BOTH full and holdout banks in one pass.
    monkeypatch.setenv('GLOBDB_DIR', str(gdb))
    work = tmp_path / 'work_gdb'
    cfg = {
        'work_dir': str(work),
        'globdb': True,
        'binary': str(fake_bin),
        'train_batch_size': 2,
        'eval_lengths': [2000, 20000],
        'gc_window_sweep_banks': ['gdb_holdout'],
        'gc_windows': [0.06],
        'adapt_prior_sweep_bank': 'gdb_holdout',
        'adapt_priors': [0.0],
        'banks': [
            {'name': 'gdb_full',    'holdout': False, 'k_bact': 2, 'k_arch': 1, 'k4': 1, 'k25': 0, 'weighting': 'inv_sqrt_family'},
            {'name': 'gdb_holdout', 'holdout': True,  'k_bact': 2, 'k_arch': 1, 'k4': 1, 'k25': 0, 'weighting': 'inv_sqrt_family'},
        ],
    }
    cfg_path = tmp_path / 'gdb_bank.json'
    cfg_path.write_text(json.dumps(cfg))
    monkeypatch.setenv('BANK_CONFIG', str(cfg_path))

    jugdir = str(tmp_path / 'gdb.jugdata')
    jugfile = str(Path(jug_bank.__file__))
    with pytest.raises(SystemExit) as exc:
        jug.jug.main(['jug', 'execute', '--will-cite', '--jugdir', jugdir, jugfile])
    assert exc.value.code in (0, None)
    # MAG_t4_mixed was flagged by startle and must NOT be sent to Codetta!
    assert codetta_seen == ['MAG_t4_ok']

    store, space = jug.jug.init(jugfile, jugdir)
    try:
        full_info = jug.value(space['results']['banks'][0])
        hold_info = jug.value(space['results']['banks'][1])
        assert full_info['holdout'] is False
        assert hold_info['holdout'] is True
        assert full_info['n_models'] == 4  # 2 b11 (incl ecoli) + 1 a11 + 1 t4
        assert hold_info['n_models'] == 3  # 1 b11 (ecoli held out!) + 1 a11 + 1 t4
        assert full_info['stats']['excluded_startle_flags'] == 1
        assert hold_info['stats']['excluded_holdout'] == 1
        full_spec = Path(full_info['spec']).read_text()
        hold_spec = Path(hold_info['spec']).read_text()
        assert 'GCF_ecoli.1.model' in full_spec
        assert 'GCF_ecoli.1.model' not in hold_spec
        assert 'GCF_0001.1.model' in hold_spec
        assert 'GCA_0002.1.model' in hold_spec
        assert 'MAG_t4_ok.model' in hold_spec
        assert 'MAG_t4_mixed' not in full_spec and 'MAG_t4_mixed' not in hold_spec
        # Stage 5 evaluated only the held-out bank (default + gc_window + adapt_prior) + pyrodigal-meta!
        report_path = Path(jug.value(space['results']['eval_report']))
        assert report_path.exists()
        rdf = pl.read_csv(report_path, separator='\t')
        assert set(rdf['bank'].to_list()) == {'gdb_holdout', 'pyrodigal-meta'}
        assert set(rdf['len_bp'].to_list()) == {2000, 20000}
        assert set(rdf.filter(pl.col('bank') == 'gdb_holdout')['gc_window'].to_list()) == {'default', '0.06'}
        assert set(rdf.filter(pl.col('bank') == 'gdb_holdout')['adapt_prior'].to_list()) == {'eb', '0.0'}
    finally:
        store.close()


def test_jug_bank_default_config_needs_no_bank_json(tmp_path, monkeypatch):
    monkeypatch.delenv('BANK_CONFIG', raising=False)
    cfg = jug_bank.load_config()
    assert cfg['globdb'] is True
    assert Path(cfg['work_dir']).name == 'bank_globdb_r232'
    assert Path(cfg['work_dir']).parent.name == 'generated'

    # Partial override JSON inherits generated/bank_globdb_r232 and globdb=True.
    override = tmp_path / 'override.json'
    override.write_text(json.dumps({'holdout_benchmark_families': True}))
    cfg2 = jug_bank.load_config(override)
    assert cfg2['globdb'] is True
    assert cfg2['holdout_benchmark_families'] is True
    assert Path(cfg2['work_dir']).parent.name == 'generated'
