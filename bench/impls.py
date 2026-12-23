"""Registry of gene callers under test.

Contract: each implementation is a command-line program that takes a FASTA
file (one genome, possibly several contigs), a translation table and an output
path (optionally a stop list, for oracle-stop mode), and writes GFF3 with CDS
features in 1-based inclusive coordinates *including the stop codon*, with
``partial`` flags for genes running off sequence edges.

``version()`` must change whenever the implementation's output could change.
It is passed into every Jug task as an argument: Jug hashes arguments, not
code, so a new version automatically invalidates that implementation's
results.
"""

import functools
import hashlib
import os
import shutil
import importlib.metadata
import json
import re
import subprocess
import sys
from pathlib import Path
from dataclasses import dataclass
from typing import Callable

from . import datasets, paths


@dataclass(frozen=True)
class Impl:
    name: str
    argv: Callable[..., list[str]]       # (genome, table, out, stops=None) -> argv
    version: Callable[[], str]
    oracle_stops: bool = False           # accepts a stop list
    tables: frozenset = frozenset({11, 4, 25})
    metagenomic: bool = False            # has a mode without per-genome training


@functools.cache
def _prodigal_version() -> str:
    p = subprocess.run(['prodigal', '-v'], capture_output=True, text=True)
    m = re.search(r'Prodigal V(\S+?):?\s', p.stdout + p.stderr)
    if not m:
        raise RuntimeError(f'Cannot parse prodigal version from: {p.stdout + p.stderr!r}')
    return m.group(1)


def _prodigal_argv(genome, table, out, stops=None):
    if stops is not None:
        raise ValueError('prodigal does not support oracle-stop mode')
    return ['prodigal', '-i', genome, '-o', out, '-f', 'gff', '-g', str(table), '-p', 'single', '-q']


@functools.cache
def _pyrodigal_version() -> str:
    return importlib.metadata.version('pyrodigal')


def _pyrodigal_argv(genome, table, out, stops=None):
    if stops is not None:
        raise ValueError('pyrodigal does not support oracle-stop mode')
    return ['pyrodigal', '-i', genome, '-o', out, '-f', 'gff', '-g', str(table), '-p', 'single', '-j', '1']


@functools.cache
def _pixi_env_prefix(env: str) -> str:
    # The pixi project we run in (pixi sets PIXI_PROJECT_MANIFEST), else this
    # checkout's. They differ when a copy of the repository elsewhere (a
    # cluster's, mounted) is run with this checkout's environments: pixi
    # names detached environments by the project's path, so the copy's own
    # are not installed here.
    manifest = os.environ.get('PIXI_PROJECT_MANIFEST') or str(paths.ROOT / 'pixi.toml')
    p = subprocess.run(['pixi', 'info', '--json', '--manifest-path', manifest],
                       capture_output=True, text=True, check=True)
    for e in json.loads(p.stdout)['environments_info']:
        if e['name'] == env:
            prefix = e['prefix']
            if not (Path(prefix) / 'conda-meta').is_dir():
                raise RuntimeError(f'pixi environment {env!r} is not installed; run `pixi install -e {env}`')
            return prefix
    raise RuntimeError(f'No pixi environment {env!r}')


def _conda_version(prefix: str, package: str) -> str:
    metas = list(Path(prefix, 'conda-meta').glob(f'{package}-[0-9]*.json'))
    if len(metas) != 1:
        raise RuntimeError(f'Cannot find package {package!r} in {prefix}')
    return json.loads(metas[0].read_text())['version']


@functools.cache
def _balrog_version() -> str:
    """Balrog, its model weights and the packages that can change its output."""
    prefix = _pixi_env_prefix('balrog')
    v = {pkg: _conda_version(prefix, pkg) for pkg in ('balrog', 'mmseqs2', 'pytorch', 'numpy')}
    models = datasets.tool_source('balrog_models').sha256[:8]
    return f'{v["balrog"]}+models.{models}+mmseqs2.{v["mmseqs2"]}+torch.{v["pytorch"]}+numpy.{v["numpy"]}'


def _balrog_argv(genome, table, out, stops=None):
    if stops is not None:
        raise ValueError('balrog does not support oracle-stop mode')
    return [sys.executable, '-m', 'bench.balrog_run',
            '--prefix', _pixi_env_prefix('balrog'),
            '--models', str(datasets.tool_repo('balrog_models')),
            genome, str(table), out]


@functools.cache
def _deeprok_version() -> str:
    """deeprok (its model weights ship in the package) and the packages that
    can change its output."""
    prefix = _pixi_env_prefix('deeprok')
    v = {pkg: _conda_version(prefix, pkg) for pkg in ('deeprok', 'pytorch', 'numpy')}
    return f'{v["deeprok"]}+torch.{v["pytorch"]}+numpy.{v["numpy"]}'


def _deeprok_argv(genome, table, out, stops=None):
    """deeprok in its own pixi environment: CPU, one thread (like `pyrodigal
    -j 1`), single mode (its default: a second decoding pass with a start
    ranker trained on the genome). `env` clears the benchmark's PYTHONPATH."""
    if stops is not None:
        raise ValueError('deeprok does not support oracle-stop mode')
    if table != 11:
        raise ValueError('deeprok supports translation table 11 only')
    return ['env', 'PYTHONPATH=', 'PYTHONNOUSERSITE=1', 'OMP_NUM_THREADS=1', 'MKL_NUM_THREADS=1',
            str(Path(_pixi_env_prefix('deeprok')) / 'bin' / 'deeprok'),
            '-i', genome, '-o', out, '-p', 'single', '--threads', '1', '--device', 'cpu']


def _binary_hash(b: Path) -> str:
    return hashlib.sha256(b.read_bytes()).hexdigest()[:16]


def _startle_version() -> str:
    """Hash of the binary: rebuilding startle invalidates its results."""
    b = paths.STARTLE_BIN
    if not b.exists():
        raise FileNotFoundError(f'{b} not found; run `pixi run build`')
    return _binary_hash(b)


def keep_startle_build() -> str:
    """Copy the current release build to paths.startle_build(<its version>),
    if not there yet; return the version."""
    v = _startle_version()
    dest = paths.startle_build(v)
    if not dest.exists():
        dest.parent.mkdir(parents=True, exist_ok=True)
        tmp = dest.with_name(dest.name + '.tmp')
        shutil.copy2(paths.STARTLE_BIN, tmp)
        os.replace(tmp, dest)
    return v


@functools.cache
def startle_build(version: str) -> Path:
    """A kept startle build, checked against its version (its hash)."""
    b = paths.startle_build(version)
    if not b.exists():
        raise FileNotFoundError(f'{b} not found: build that startle and keep it '
                                f'(impls.keep_startle_build), or copy it from where it was kept')
    if _binary_hash(b) != version:
        raise RuntimeError(f'{b} does not hash to its version {version}')
    return b


def startle_commit() -> str:
    """The startle submodule's commit, for reports (`-dirty` if it has local changes).

    Only informative: the binary hash (``_startle_version``) is what keys the
    results.
    """
    if not (paths.STARTLE_DIR / '.git').exists():
        return 'unknown (submodule not checked out)'
    p = subprocess.run(['git', '-C', str(paths.STARTLE_DIR), 'describe', '--always', '--dirty', '--tags'],
                       capture_output=True, text=True)
    return p.stdout.strip() if p.returncode == 0 else 'unknown'


def _startle_argv(variant_args):
    def argv(genome, table, out, stops=None):
        a = [str(paths.STARTLE_BIN), 'predict', '-i', genome, '-o', out, '-g', str(table), *variant_args]
        if stops is not None:
            a += ['--stops', stops]
        return a
    return argv


IMPLS = {impl.name: impl for impl in [
    Impl('prodigal', _prodigal_argv, _prodigal_version),
    Impl('pyrodigal', _pyrodigal_argv, _pyrodigal_version),
    # Runs in the `balrog` pixi environment, through bench/balrog_run.py.
    Impl('balrog', _balrog_argv, _balrog_version, tables=frozenset({11, 4})),
    # Runs in the `deeprok` pixi environment. Table 11 only: 0.1.3 has no
    # translation-table option and does not support table 4.
    Impl('deeprok', _deeprok_argv, _deeprok_version, tables=frozenset({11})),
    # Phase 2 baselines: most upstream start / most upstream ATG per ORF,
    # overlaps resolved greedily by length (in oracle-stop mode: the start
    # rule alone, one gene per given stop).
    Impl('startle-longest', _startle_argv(['--model', 'longest']), _startle_version, oracle_stops=True),
    Impl('startle-atg', _startle_argv(['--model', 'atg']), _startle_version, oracle_stops=True),
    Impl('startle-coding', _startle_argv(['--model', 'coding']), _startle_version, oracle_stops=True),
    Impl('startle-coding-start', _startle_argv(['--model', 'coding-start']), _startle_version, oracle_stops=True),
    Impl('startle-coding-start-context', _startle_argv(['--model', 'coding-start-context']), _startle_version,
         oracle_stops=True),
    Impl('startle-coding-start-context-mix', _startle_argv(['--model', 'coding-start-context-mix']),
         _startle_version, oracle_stops=True),
    Impl('startle-coding-start-context-mix-length', _startle_argv(['--model', 'coding-start-context-mix-length']),
         _startle_version, oracle_stops=True),
    Impl('startle-coding-start-context-mix-length-beta',
         _startle_argv(['--model', 'coding-start-context-mix-length-beta']), _startle_version, oracle_stops=True),
    Impl('startle-coding-start-context-mix-length-beta-seed',
         _startle_argv(['--model', 'coding-start-context-mix-length-beta-seed']), _startle_version, oracle_stops=True),
    Impl('startle-coding-start-context-mix-length-beta-seed-overlap',
         _startle_argv(['--model', 'coding-start-context-mix-length-beta-seed-overlap']), _startle_version,
         oracle_stops=True),
    Impl('startle-coding-start-context-mix-length-beta-seed-overlap-gen',
         _startle_argv(['--model', 'coding-start-context-mix-length-beta-seed-overlap-gen']), _startle_version,
         oracle_stops=True),
    Impl('startle-coding-start-context-mix-length-beta-seed-overlap-gen-stopfree',
         _startle_argv(['--model', 'coding-start-context-mix-length-beta-seed-overlap-gen-stopfree']),
         _startle_version, oracle_stops=True),
]}


def is_startle(name: str) -> bool:
    """A startle variant (registered as `startle-<variant>`). These run in the
    startle part of the graph (bench/graph.py), as their own Jug tasks."""
    return name.startswith('startle-')


def get(name: str) -> Impl:
    try:
        return IMPLS[name]
    except KeyError:
        raise KeyError(f'Unknown implementation {name!r}; known: {", ".join(IMPLS)}') from None


# Implementations run by the benchmark (bench/graph.py: the other tools in its
# tools part, startle variants in its startle part; and bench/jug_timing.py).
BENCHMARKED = ['prodigal', 'pyrodigal', 'balrog', 'deeprok', 'startle-longest', 'startle-atg', 'startle-coding',
               'startle-coding-start', 'startle-coding-start-context', 'startle-coding-start-context-mix',
               'startle-coding-start-context-mix-length', 'startle-coding-start-context-mix-length-beta',
               'startle-coding-start-context-mix-length-beta-seed',
               'startle-coding-start-context-mix-length-beta-seed-overlap',
               'startle-coding-start-context-mix-length-beta-seed-overlap-gen',
               'startle-coding-start-context-mix-length-beta-seed-overlap-gen-stopfree']

# Pairs whose predictions should agree; reported as a sanity check.
COMPARE = [('prodigal', 'pyrodigal')]
