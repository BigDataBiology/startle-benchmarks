"""Run a command and record wall time, CPU time and peak memory.

Uses ``os.wait4`` to get the child's ``rusage``. ``ru_maxrss`` is in KiB on
Linux. CPU time is user + system of the child (and any descendants it waited
for).
"""

import os
import subprocess
import time
from pathlib import Path


def run(argv: list[str], stdout_path: Path | None = None, stderr_path: Path | None = None,
        cwd=None, env=None) -> dict:
    """Run argv to completion; return measurements. Does not raise on failure."""
    argv = [str(a) for a in argv]
    out = open(stdout_path, 'wb') if stdout_path else subprocess.DEVNULL
    err = open(stderr_path, 'wb') if stderr_path else subprocess.PIPE
    try:
        t0 = time.perf_counter()
        proc = subprocess.Popen(argv, stdout=out, stderr=err, cwd=cwd, env=env)
        stderr_data = b''
        if err is subprocess.PIPE:
            # Drain stderr before waiting, so a chatty child cannot block.
            stderr_data = proc.stderr.read()
            proc.stderr.close()
        _, status, ru = os.wait4(proc.pid, 0)
        wall = time.perf_counter() - t0
        proc.returncode = os.waitstatus_to_exitcode(status)
    finally:
        if stdout_path:
            out.close()
        if stderr_path:
            err.close()
    if stderr_path:
        stderr_data = Path(stderr_path).read_bytes()
    return {
        'argv': argv,
        'returncode': proc.returncode,
        'wall_s': wall,
        'user_s': ru.ru_utime,
        'sys_s': ru.ru_stime,
        'cpu_s': ru.ru_utime + ru.ru_stime,
        'maxrss_kib': ru.ru_maxrss,
        'stderr_tail': stderr_data[-2000:].decode('utf-8', 'replace'),
    }
