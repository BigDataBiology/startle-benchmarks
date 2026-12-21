"""Codetta (Shulgina & Eddy 2023) as an independent check of the
translation table: it infers each codon's meaning from Pfam alignments, so
a TGA read as W means table 4, as G table 25, and no call (a stop, or too
little evidence) table 11.

Jug tasks for bench/jug_tools.py, one per genome (6-12 CPU min per Mb, in
hmmscan batches of ~2 Mb of six-frame translation; $CODETTA_JOBS of them at
once, default 2). Codetta is our fork (github.com/luispedro/codetta: parallel
hmmscan batches, a seed, HMMER from the environment; see bench/codetta_run.py),
run in the `codetta` pixi environment; its source and Pfam database are
pinned in data/tool_sources.tsv (`codetta`, `codetta_pfam`).
"""

import os
import subprocess
from pathlib import Path

from jug import TaskGenerator

from . import datasets, impls, mags, paths

SEED = 0
TGA = 14   # index in Codetta's 64-codon string: TCAG order, first base slowest
STANDARD = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
TGA_TABLE = {'W': 4, 'G': 25}


def version() -> str:
    prefix = impls._pixi_env_prefix('codetta')
    v = {pkg: impls._conda_version(prefix, pkg) for pkg in ('hmmer', 'numpy', 'scipy')}
    return (f'{datasets.tool_source("codetta").sha256[:8]}+pfam.{datasets.tool_source("codetta_pfam").sha256[:8]}'
            f'+hmmer.{v["hmmer"]}+numpy.{v["numpy"]}+scipy.{v["scipy"]}+seed.{SEED}')


def _argv(*args) -> list[str]:
    prefix = Path(impls._pixi_env_prefix('codetta'))
    return ['env', 'PYTHONPATH=', 'PYTHONNOUSERSITE=1', 'PYTHONDONTWRITEBYTECODE=1', str(prefix / 'bin' / 'python'),
            str(Path(__file__).with_name('codetta_run.py')),
            '--codetta', str(datasets.tool_repo('codetta')), '--hmmer-bin', str(prefix / 'bin'), *args]


def _check(v):
    if version() != v:
        raise RuntimeError('Codetta changed since the task graph was built; re-run jug')


PROFILES = 'Pfam-A_enone.hmm'


def _resources_ready(res: Path) -> bool:
    """Links resolve (they are absolute: a directory copied from another
    machine does not) and Codetta's cache is there."""
    return all((res / f).exists() for f in (PROFILES, PROFILES + '.h3m', PROFILES + '.emissions_dict.p',
                                            'bad_pfams.txt'))


def ensure_resources(v: str) -> Path:
    """The resource directory of version ``v``, (re)built if not ready, under
    a lock: Codetta writes its emissions cache there on first use, and runs
    that start together would race to write it."""
    import fcntl
    res = paths.codetta_resources(v)
    res.parent.mkdir(parents=True, exist_ok=True)
    with open(res.parent / 'resources.lock', 'w') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if not _resources_ready(res):
            subprocess.run(_argv('--resources', str(res), '--prepare-resources',
                                 str(datasets.tool_repo('codetta_pfam'))), check=True)
    return res


def jobs() -> int:
    """hmmscan batches run at once (one thread each): $CODETTA_JOBS, else 2.
    Read when a task runs, not passed as an argument: results do not depend
    on it."""
    return int(os.environ.get('CODETTA_JOBS', '2'))


@TaskGenerator
def prepare(v: str) -> str:
    """Build the resource directory once, before the runs (each run also
    checks it: see `ensure_resources`)."""
    _check(v)
    return paths.relative(ensure_resources(v))


@TaskGenerator
def run(v: str, resources, genome_id: str, source: str) -> dict:
    """Codetta on one genome (``source`` as in `mags.fasta`), with its default
    exclusions (mitochondrial, mobile-element, viral, selenocysteine and
    pyrrolysine families, and its bad Pfams); returns `parse`'s summary. ``resources`` is
    `prepare`'s task, for the dependency only (its path is recomputed here)."""
    _check(v)
    res = ensure_resources(v)
    out = paths.codetta_output(v, genome_id)
    out.parent.mkdir(parents=True, exist_ok=True)
    log = out.with_name(out.name + '.log')
    with open(log, 'w') as f:
        p = subprocess.run(_argv('--resources', str(res), '--seed', str(SEED), '--jobs', str(jobs()),
                                 str(mags.fasta(genome_id, source)),
                                 str(out), str(paths.codetta_workdir(v, genome_id))),
                           stdout=f, stderr=subprocess.STDOUT)
    if p.returncode != 0:
        raise RuntimeError(f'Codetta failed on {genome_id} (exit {p.returncode}); see {log}')
    return {'genome_id': genome_id, 'source': source, **parse(out)}


def parse(path) -> dict:
    """Codetta's inference file: the 64-codon code, the TGA call and its
    evidence (consensus columns aligned and used, log decoding
    probabilities), the table it implies, and the other codons it reads
    differently from the standard code."""
    lines = Path(path).read_text().splitlines()
    code = lines[lines.index('# Final genetic code inference') + 1].strip()
    if len(code) != 64:
        raise ValueError(f'{path}: genetic code string of length {len(code)}')
    rows = {}
    i = lines.index('# codon   inference  std code  diff?    N aligned  N used') + 1
    while not lines[i].startswith('#'):
        codon, inference, std, diff, n_aligned, n_used = lines[i].split()
        rows[codon] = (inference, int(n_aligned), int(n_used))
        i += 1
    header_at = next(k for k, line in enumerate(lines) if line.startswith('# codon      logP('))
    aas = [h[5:-1] for h in lines[header_at][len('# codon'):].split()]
    logp = {}
    for line in lines[header_at + 1:header_at + 65]:
        f = line.split()
        logp[f[0]] = dict(zip(aas, map(float, f[1:])))
    tga, n_aligned, n_used = rows['TGA']
    other = [f'{c}:{STANDARD[k]}>{code[k]}' for k, c in enumerate(_codons())
             if k != TGA and code[k] != '?' and code[k] != STANDARD[k]]
    return {'code': code, 'tga': tga, 'tga_n_aligned': n_aligned, 'tga_n_used': n_used,
            'tga_logp_W': logp['TGA']['W'], 'tga_logp_G': logp['TGA']['G'],
            'codetta_table': TGA_TABLE.get(tga, 11 if tga == '?' else None),
            'other_reassigned': ','.join(other)}


def _codons():
    b = 'TCAG'
    return [x + y + z for x in b for y in b for z in b]
