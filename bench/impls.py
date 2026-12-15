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
import importlib.metadata
import re
import subprocess
from dataclasses import dataclass
from typing import Callable

from . import paths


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


def _startle_version() -> str:
    """Hash of the binary: rebuilding startle invalidates its results."""
    b = paths.STARTLE_BIN
    if not b.exists():
        raise FileNotFoundError(f'{b} not found; run `pixi run build`')
    h = hashlib.sha256(b.read_bytes()).hexdigest()
    return h[:16]


def _startle_argv(variant_args):
    def argv(genome, table, out, stops=None):
        a = [str(paths.STARTLE_BIN), '-i', genome, '-o', out, '-g', str(table), *variant_args]
        if stops is not None:
            a += ['--stops', stops]
        return a
    return argv


IMPLS = {impl.name: impl for impl in [
    Impl('prodigal', _prodigal_argv, _prodigal_version),
    Impl('pyrodigal', _pyrodigal_argv, _pyrodigal_version),
    # Phase 0 stub: writes no genes. Checks the plumbing end to end; replaced
    # by real variants in Phase 2.
    Impl('startle-stub', _startle_argv([]), _startle_version, oracle_stops=True),
]}


def get(name: str) -> Impl:
    try:
        return IMPLS[name]
    except KeyError:
        raise KeyError(f'Unknown implementation {name!r}; known: {", ".join(IMPLS)}') from None


# Implementations run by the benchmark (jugfile.py and jug_timing.py).
BENCHMARKED = ['prodigal', 'pyrodigal', 'startle-stub']

# Pairs whose predictions should agree; reported as a sanity check.
COMPARE = [('prodigal', 'pyrodigal')]
