from bench import quickscore


def test_row_formats_metrics():
    m = {'n_pred': 10, 'sens_3p': 0.5, 'prec_3p': 0.25, 'start_acc': float('nan'), 'n_verified': 0}
    assert quickscore.row('g', 'full', m, 1.234) == ['g', 'full', '10', '50.0', '25.0', '-', '-', '-', '-', '1.2']
    m.update(n_verified=4, start_acc=0.75, verified_start_too_long=1, verified_start_too_short=0,
             silver_start_acc=1.0)
    assert quickscore.row('g', 'oracle', m, 0)[5:9] == ['75.0', '1', '0', '100.0']


def test_label_names_args_and_binary(tmp_path):
    b = tmp_path / 'bin'
    b.write_bytes(b'x')
    plain = quickscore.label(str(b), [])
    assert len(plain) == 12
    assert quickscore.label(str(b), ['--model', 'coding']) == f'model_coding_{plain}'
