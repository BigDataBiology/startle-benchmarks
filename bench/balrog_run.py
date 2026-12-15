"""Run Balrog for the benchmark, in its own pixi environment.

Usage::

    python -m bench.balrog_run --prefix ENV_PREFIX --models MODEL_REPO GENOME TABLE OUT

Balrog needs some setup that a plain command line cannot express:

- it calls ``python`` (with PyTorch) and ``mmseqs`` from PATH, so the balrog
  environment's ``bin/`` goes first on PATH;
- it loads its models with ``torch.hub`` from its temp directory, downloading
  them from GitHub (the default branch, unpinned) if they are not there. Each
  run gets a fresh temp directory next to OUT, holding a symlink to the
  pinned model archive fetched into external/ (a directory named like a
  torch.hub cache entry is trusted and used as is). torch.hub still checks
  online that the ``main`` branch exists, and falls back to the cache when
  offline;
- the MMseqs2 reference index is built in the temp directory on every run (a
  few seconds); it is part of the measured cost;
- it is limited to one thread (OpenMP/MKL, which also covers MMseqs2), like
  ``pyrodigal -j 1``, so CPU and wall times compare with the other callers.

The temp directory is removed after a successful run and kept on failure.
"""

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

# torch.hub's cache entry name for Markusjsommer/balrog_models on branch main.
HUB_ENTRY = 'Markusjsommer_balrog_models_main'


def main(argv=None):
    p = argparse.ArgumentParser(prog='python -m bench.balrog_run')
    p.add_argument('--prefix', required=True, help='balrog pixi environment prefix')
    p.add_argument('--models', required=True, help='unpacked balrog_models archive')
    p.add_argument('genome')
    p.add_argument('table')
    p.add_argument('out')
    args = p.parse_args(argv)

    prefix = Path(args.prefix)
    tmp = Path(args.out + '.balrog-tmp')
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True)
    (tmp / HUB_ENTRY).symlink_to(Path(args.models).resolve(), target_is_directory=True)

    env = dict(os.environ)
    env['PATH'] = f'{prefix / "bin"}{os.pathsep}{env.get("PATH", "")}'
    env['PYTHONPATH'] = ''               # not the benchmark's
    env['PYTHONDONTWRITEBYTECODE'] = '1'  # hubconf.py lives in external/: never write there
    env['OMP_NUM_THREADS'] = '1'
    env['MKL_NUM_THREADS'] = '1'
    cmd = [str(prefix / 'bin' / 'balrog'), '-i', args.genome, '-o', args.out,
           '--table', args.table, f'--temp={tmp}', '--verbose=false']
    rc = subprocess.run(cmd, env=env).returncode
    if rc == 0:
        if not Path(args.out).exists():
            print(f'balrog exited 0 but wrote no {args.out}', file=sys.stderr)
            return 1
        shutil.rmtree(tmp)
    return rc


if __name__ == '__main__':
    sys.exit(main())
