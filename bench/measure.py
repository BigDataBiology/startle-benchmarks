"""Run a command and record wall time, CPU time and peak memory.

Wall time is timed here. CPU time is user + system of the child and every
descendant it waited for, from ``os.wait4``.

Peak RSS comes from GNU time (``%M``, KiB), which runs the command. It
cannot come from our own ``wait4``: ``Popen`` starts the child with vfork, and
Linux counts the memory the child shares with its parent before ``exec`` in
its peak RSS, so every value would be at least the RSS of this Python process
(about 43 MB in a Jug worker). GNU time is a small process (about 2 MB) and
starts the command with a plain fork, so that floor is about 2 MB. Like
``wait4``, ``%M`` is the largest peak of a single process among the command
and its waited-for descendants, not their sum.

Bump VERSION whenever what is measured changes; the timing tasks take it as
an argument, so that their results are redone.
"""

import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

VERSION = 2

# GNU time from the pixi environment (conda-forge `time`), not the system's.
GNU_TIME = Path(sys.prefix) / 'bin' / 'time'


def run(argv: list[str], stdout_path: Path | None = None, stderr_path: Path | None = None,
        cwd=None, env=None) -> dict:
    """Run argv to completion; return measurements. Does not raise on failure.

    The return code is the command's, but a command killed by signal N
    gives 128 + N (GNU time's convention), and one that cannot be started
    gives 127.
    """
    argv = [str(a) for a in argv]
    out = open(stdout_path, 'wb') if stdout_path else subprocess.DEVNULL
    err = open(stderr_path, 'wb') if stderr_path else subprocess.PIPE
    fd, rss_path = tempfile.mkstemp(prefix='measure-', suffix='.txt')
    os.close(fd)
    try:
        t0 = time.perf_counter()
        # -q: do not write "Command exited with non-zero status" to the -o file.
        proc = subprocess.Popen([str(GNU_TIME), '-q', '-f', '%M', '-o', rss_path, '--', *argv],
                                stdout=out, stderr=err, cwd=cwd, env=env)
        stderr_data = b''
        if err is subprocess.PIPE:
            # Drain stderr before waiting, so a chatty child cannot block.
            stderr_data = proc.stderr.read()
            proc.stderr.close()
        _, status, ru = os.wait4(proc.pid, 0)
        wall = time.perf_counter() - t0
        proc.returncode = os.waitstatus_to_exitcode(status)
        rss_lines = Path(rss_path).read_text().split()
    finally:
        if stdout_path:
            out.close()
        if stderr_path:
            err.close()
        os.unlink(rss_path)
    if stderr_path:
        stderr_data = Path(stderr_path).read_bytes()
    return {
        'argv': argv,
        'returncode': proc.returncode,
        'wall_s': wall,
        'user_s': ru.ru_utime,
        'sys_s': ru.ru_stime,
        'cpu_s': ru.ru_utime + ru.ru_stime,
        'maxrss_kib': int(rss_lines[-1]) if rss_lines else None,
        'stderr_tail': stderr_data[-2000:].decode('utf-8', 'replace'),
    }
