"""End-to-end tests of the GlobDB r232 Jug bank graph (bench/bank_graph.py,
bench/jug_bank.py, bench/bank_tasks.py) using a local Jug store and stubbed
startle / Codetta runners."""

import gzip
import hashlib
import json
from pathlib import Path

import jug
import jug.jug
import polars as pl
import pytest

from bench import bank_build, bank_graph, bank_tasks, codetta as codetta_mod, paths


def _fake_model_text(table: int, variant: int, gid: str, sha: str) -> str:
    hex_lines = [' '.join(['1.0'] * 16) for _ in range(256)]
    ctx_lines = ['1 2 3 4' for _ in range(45)] * 3
    bgs = ['300 200 200 300', '200 300 300 200', '250 250 250 250']
    sts = ['80 15 5', '50 40 10', '65 25 10']
    bg = bgs[variant % len(bgs)]
    st = sts[variant % len(sts)]
    return '\n'.join([
        'startle-model v1',
        f'comment genome={gid} fasta_sha256={sha}',
        f'table {table}',
        f'bg_bases {bg}',
        'hexamers_coding 4096',
        *hex_lines,
        f'starts {st} 100 100 100 1 1 1',
        'context 1',
        *ctx_lines,
    ]) + '\n'


def test_jug_bank_globdb_full_holdout_and_portable_specs(tmp_path, monkeypatch):
    gdb = tmp_path / 'globdb_mirror'
    chunk = gdb / 'globdb_r232_genome_fasta' / 'R232CHUNK000'
    chunk.mkdir(parents=True)
    gids = ['GCF_0001.1', 'GCF_ecoli.1', 'GCA_0002.1', 'MAG_t4_ok', 'MAG_t25_ok', 'MAG_t4_weak', 'MAG_fp11', 'MAG_t4_mixed']
    expected_shas: dict[str, str] = {}
    for gid in gids:
        raw = f'>{gid}\nATGAAATTTGGGTAA\n'.encode()
        expected_shas[gid] = hashlib.sha256(raw).hexdigest()
        with gzip.open(chunk / f'{gid}.fa.gz', 'wb') as f:
            f.write(raw)

    (gdb / 'globdb_r232_checkm2.tsv').write_text(
        'Name\tCompleteness\tContamination\tTranslation_Table_Used\tTotal_Contigs\n'
        'GCF_0001.1\t99.0\t0.1\t11\t1\n'
        'GCF_ecoli.1\t99.5\t0.1\t11\t1\n'
        'GCA_0002.1\t95.0\t0.5\t11\t15\n'
        'MAG_t4_ok\t92.0\t0.4\t4\t20\n'
        'MAG_t25_ok\t90.0\t0.5\t4\t25\n'
        'MAG_t4_weak\t89.0\t0.5\t4\t25\n'
        'MAG_fp11\t93.0\t0.5\t4\t15\n'
        'MAG_t4_mixed\t91.0\t1.0\t4\t30\n'
    )
    (gdb / 'globdb_r232_taxonomy.tsv').write_text(
        'GCF_0001.1\td__Bacteria;p__P1;c__C1;o__O1;f__F1;g__G1;s__S1\n'
        'GCF_ecoli.1\td__Bacteria;p__Pseudomonadota;c__Gamma;o__Ent;f__Enterobacteriaceae;g__Escherichia;s__E coli\n'
        'GCA_0002.1\td__Archaea;p__PA;c__CA;o__OA;f__FA;g__GA;s__SA\n'
        'MAG_t4_ok\td__Bacteria;p__Mycoplasmatota;c__Mollicutes;o__Mycoplasmatales;f__FM;g__GM;s__SM1\n'
        'MAG_t25_ok\td__Bacteria;p__Patescibacteria;c__C;o__Absconditabacterales;f__FP;g__GP;s__SP1\n'
        'MAG_t4_weak\td__Bacteria;p__Mycoplasmatota;c__Mollicutes;o__Mycoplasmatales;f__FM;g__GW;s__SW1\n'
        'MAG_fp11\td__Bacteria;p__P1;c__C;o__Mycoplasmatales;f__F3;g__GFP;s__SFP\n'
        'MAG_t4_mixed\td__Bacteria;p__Mycoplasmatota;c__Mollicutes;o__Mycoplasmatales;f__FM;g__GM;s__SM2\n'
    )

    fake_bin = tmp_path / 'fake_startle'
    fake_bin.write_text('#!/bin/sh\nexit 0\n')
    fake_bin.chmod(0o755)

    codetta_seen: list[str] = []
    codetta_calls = {
        'MAG_t4_ok': {'codetta_table': 4, 'tga': 'W', 'tga_n_aligned': 200, 'tga_n_used': 180, 'other_reassigned': ''},
        'MAG_t25_ok': {'codetta_table': 25, 'tga': 'G', 'tga_n_aligned': 150, 'tga_n_used': 130, 'other_reassigned': ''},
        'MAG_t4_weak': {'codetta_table': 4, 'tga': 'W', 'tga_n_aligned': 60, 'tga_n_used': 55, 'other_reassigned': ''},
        'MAG_fp11': {'codetta_table': 11, 'tga': '?', 'tga_n_aligned': 2, 'tga_n_used': 0, 'other_reassigned': ''},
    }

    def fake_train(row, binary, mpath, table_arg, globdb_dir=None, model_name=None):
        gid = row['genome_id']
        fa = bank_build.resolve_row_fasta(row, globdb_dir)
        sha = bank_build.fasta_sha256(fa)
        tbl = 11 if table_arg == '11' else (4 if gid.startswith('MAG_') else 11)
        var = {'GCF_0001.1': 0, 'GCF_ecoli.1': 1, 'MAG_fp11': 2}.get(gid, 1 if gid in ('GCA_0002.1', 'MAG_t25_ok') else 0)
        mpath.write_text(_fake_model_text(tbl, variant=var, gid=gid, sha=sha))
        if gid == 'MAG_t4_mixed':
            mpath.with_suffix('.flags').write_text('mixed_code\n')
        return True

    def fake_codetta_verify(args):
        row, models_dir, codetta_dir, resources, binary, model_name, codetta_jobs, globdb_dir = args
        gid = row['genome_id']
        codetta_seen.append(gid)
        call = codetta_calls[gid]
        if call['codetta_table'] == 11:
            t11 = bank_build.model_path_for(models_dir, gid, forced_t11=True)
            fake_train(row, binary, t11, '11', globdb_dir=globdb_dir)
        return {'genome_id': gid, **call, 'ran': True, 'retrained_t11': call['codetta_table'] == 11}

    def fake_subproc_run(cmd, **kwargs):
        out = Path(cmd[cmd.index('-o') + 1])
        spec = Path(cmd[cmd.index('--spec') + 1])
        base = Path(cmd[cmd.index('--base-dir') + 1])
        # Verify every relative model_path in spec resolves cleanly under --base-dir.
        for line in spec.read_text().splitlines():
            if not line.strip() or line.startswith('#'):
                continue
            parts = line.split('\t')
            assert len(parts) == 4
            assert not Path(parts[1]).is_absolute()
            assert (base / parts[1]).exists()
            assert parts[3] == expected_shas[parts[2]]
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

    res_dir = paths.GENERATED_DIR / 'codetta' / 'test-codetta-v1' / 'resources'
    monkeypatch.setattr(bank_build, 'run_startle_train', fake_train)
    monkeypatch.setattr(bank_build, 'codetta_verify_one', fake_codetta_verify)
    monkeypatch.setattr(codetta_mod, 'version', lambda: 'test-codetta-v1')
    monkeypatch.setattr(codetta_mod, 'ensure_resources', lambda v: res_dir)
    monkeypatch.setattr(bank_tasks.subprocess, 'run', fake_subproc_run)
    monkeypatch.setattr(bank_tasks.fragments, 'evaluate_meta_on_fragments', fake_eval)

    monkeypatch.setenv('GLOBDB_DIR', str(gdb))
    work = tmp_path / 'work_gdb'
    cfg = {
        'work_dir': str(work),
        'binary': str(fake_bin),
        'train_batch_size': 3,
        'eval_lengths': [2000, 20000],
        'gc_window_sweep_banks': ['gdb_holdout'],
        'gc_windows': [0.06],
        'adapt_prior_sweep_bank': 'gdb_holdout',
        'adapt_priors': [0.0],
        'banks': [
            {'name': 'gdb_full',    'holdout': False, 'k_bact': 3, 'k_arch': 1, 'k4': 1, 'k25': 1, 'weighting': 'inv_sqrt_family'},
            {'name': 'gdb_holdout', 'holdout': True,  'k_bact': 2, 'k_arch': 1, 'k4': 1, 'k25': 1, 'weighting': 'inv_sqrt_family'},
            {'name': 'gdb_medoid',  'holdout': False, 'k_bact': 1, 'k_arch': 1, 'k4': 1, 'k25': 0, 'weighting': 'inv_sqrt_family', 'medoids_only': True},
        ],
    }
    cfg_path = tmp_path / 'bank.json'
    cfg_path.write_text(json.dumps(cfg))
    monkeypatch.setenv('BANK_CONFIG', str(cfg_path))

    jugdir = str(tmp_path / 'bank.jugdata')
    jugfile = str(Path(__file__).resolve().parents[1] / 'jug_bank.py')
    with pytest.raises(SystemExit) as exc:
        jug.jug.main(['jug', 'execute', '--will-cite', '--jugdir', jugdir, jugfile])
    assert exc.value.code in (0, None)
    # MAG_t4_mixed was flagged by startle and must NOT be sent to Codetta.
    assert sorted(codetta_seen) == ['MAG_fp11', 'MAG_t25_ok', 'MAG_t4_ok', 'MAG_t4_weak']

    store, space = jug.jug.init(jugfile, jugdir)
    try:
        # Manifest stores only relative fasta_rel paths, never the mirror path.
        manifest_text = (work / 'selected.tsv').read_text()
        assert str(gdb) not in manifest_text
        assert 'globdb_r232_genome_fasta/R232CHUNK000/GCF_0001.1.fa.gz' in manifest_text

        full_info = jug.value(space['results']['banks'][0])
        hold_info = jug.value(space['results']['banks'][1])
        med_info = jug.value(space['results']['banks'][2])
        assert full_info['holdout'] is False and hold_info['holdout'] is True
        assert full_info['n_models'] == 6  # 3 b11 (incl ecoli + fp11.t11) + 1 a11 + 1 t4 + 1 t25
        assert hold_info['n_models'] == 5  # 2 b11 (ecoli held out!) + 1 a11 + 1 t4 + 1 t25
        assert med_info['n_models'] == 3   # 1 b11 + 1 a11 + 1 t4 medoids only
        med_spec_rows = [ln for ln in paths.resolve(med_info['spec']).read_text().splitlines() if ln and not ln.startswith('#')]
        assert len(med_spec_rows) == 3     # exactly 1 genome per cluster (no pooling)
        assert full_info['stats']['excluded_startle_flags'] == 1
        assert full_info['stats']['excluded_weak_codetta'] == 1
        assert full_info['stats']['codetta_reverted_t11'] == 1
        assert hold_info['stats']['excluded_holdout'] == 1

        full_spec = paths.resolve(full_info['spec']).read_text()
        hold_spec = paths.resolve(hold_info['spec']).read_text()
        assert str(tmp_path) not in full_spec and str(tmp_path) not in hold_spec
        assert 'models/MAG_fp11.t11.model' in full_spec
        assert 'models/GCF_ecoli.1.model' in full_spec
        assert 'models/GCF_ecoli.1.model' not in hold_spec
        assert 'MAG_t4_weak' not in full_spec and 'MAG_t4_mixed' not in full_spec

        report_path = paths.resolve(jug.value(space['results']['eval_report']))
        assert report_path.exists()
        rdf = pl.read_csv(report_path, separator='\t')
        assert set(rdf['bank'].to_list()) == {'gdb_holdout', 'pyrodigal-meta'}
        assert set(rdf['len_bp'].to_list()) == {2000, 20000}
        assert set(rdf.filter(pl.col('bank') == 'gdb_holdout')['gc_window'].to_list()) == {'default', '0.06'}
        assert set(rdf.filter(pl.col('bank') == 'gdb_holdout')['adapt_prior'].to_list()) == {'eb', '0.0'}
    finally:
        store.close()


def test_default_config_needs_no_bank_json(tmp_path, monkeypatch):
    monkeypatch.delenv('BANK_CONFIG', raising=False)
    cfg = bank_graph.load_config()
    assert cfg['work_dir'] == 'generated/bank_globdb_r232'

    override = tmp_path / 'override.json'
    override.write_text(json.dumps({'holdout_benchmark_families': True}))
    cfg2 = bank_graph.load_config(override)
    assert cfg2['work_dir'] == 'generated/bank_globdb_r232'
    assert cfg2['holdout_benchmark_families'] is True
