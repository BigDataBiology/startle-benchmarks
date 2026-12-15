import sys

from bench import measure


def test_measures_memory_and_exit_status(tmp_path):
    code = 'import sys; x = bytearray(200 * 1024 * 1024); sys.stderr.write("hello"); sys.exit(3)'
    m = measure.run([sys.executable, '-c', code])
    assert m['returncode'] == 3
    assert m['maxrss_kib'] > 150 * 1024
    assert m['wall_s'] > 0 and m['cpu_s'] >= 0
    assert m['stderr_tail'] == 'hello'


def test_stderr_to_file(tmp_path):
    err = tmp_path / 'err.txt'
    m = measure.run([sys.executable, '-c', 'import sys; sys.stderr.write("x" * 100000)'], stderr_path=err)
    assert m['returncode'] == 0
    assert err.stat().st_size == 100000
    assert len(m['stderr_tail']) == 2000


def test_parent_memory_not_counted():
    # Without GNU time in between, the child's peak RSS includes this
    # process's memory at fork (vfork shares it until exec).
    big = bytearray(b'x') * (200 * 1024 * 1024)
    m = measure.run(['true'])
    assert m['returncode'] == 0
    assert m['maxrss_kib'] < 20 * 1024
    del big


def test_signal_and_missing_command():
    assert measure.run(['sh', '-c', 'kill -9 $$'])['returncode'] == 128 + 9
    assert measure.run(['/nonexistent/command'])['returncode'] == 127
