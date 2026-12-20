"""kaci (Melnykov 2026) as a fast check of the translation table: it infers
each codon's meaning from the amino-acid k-mers of Pfam families, so a TGA
read as W means table 4, as G table 25, and no call table 11 (as
bench/codetta.py, whose output it is meant to replace).

kaci is a C library, run through `src/kaci_run.py` of our fork of it
(github.com/luispedro/lib-kaci), a driver that checks for the errors kaci's
own wrapper ignores (see its docstring). Both the fork and the k-mer reference
are pinned in data/tool_sources.tsv (`kaci`, `kaci_ref`). This module builds
the library with the `kaci` pixi environment's compiler, and runs the driver
there, in a subprocess: the library's state is global, a crash stays out of
the Jug worker, and the reference's memory (15 GB) is freed after each
batch. Loading the reference takes ~40 s, so genomes run in batches, with
threads ($KACI_THREADS, default 8) sharing one reference: run one such
process per machine.

Python (Jug scripts):

    v = kaci.version()
    kaci.run_batch(v, [(genome_id, source), ...], kaci.MAX_QUERY_COUNT, kaci.TABLE,
                   kaci.CODETTA_EXCLUDE)   # a Jug task (bench/jug_tools.py); or kaci.NO_EXCLUDE
    kaci.run_genomes(v, {name: fasta_path, ...})   # no Jug; returns {name: summary}

CLI (default environment), on FASTA files or genomes by ID:

    pixi run kaci [--threads N] [--outdir DIR] [--exclude codetta] GENOME.fna[.gz] ...
    pixi run kaci --source reference mgen_g37 hsal_r1      # also spire, shdogs (a MAG collection)

prints one summary row per genome (TSV). Files are written to DIR (default
the current directory) as <name>.json; genomes by ID go to generated/kaci/.
"""

import argparse
import fcntl
import functools
import hashlib
import importlib.util
import os
import subprocess
import sys
import tempfile
from pathlib import Path

from jug import TaskGenerator

from . import datasets, impls, mags, paths

# The settings of kaci's paper: at most 2 hits per k-mer, and stops read as
# placeholder amino acids (TAA A, TAG G, TGA S) so that k-mers span them and
# stop codons are scored (under the standard table TGA never is).
MAX_QUERY_COUNT = 2
TABLE = 'FFLLSSSSYYAGCCSWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
STANDARD = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
# Families to leave out of the reference (an option; default none), as lists
# of Codetta's resources/<name>_pfams.txt. CODETTA_EXCLUDE: those Codetta
# leaves out by default (mitochondrial, mobile-element, viral, selenocysteine
# and pyrrolysine proteins, and bad_pfams). Without them, a mitochondrial
# contig in a bacterial bin can make kaci read TGA as W for the whole bin.
NO_EXCLUDE: tuple[str, ...] = ()
CODETTA_EXCLUDE = ('mito', 'transposon', 'viral', 'selenocysteine', 'pyrrolysine', 'bad')


def runner() -> Path:
    return datasets.tool_repo('kaci') / 'src' / 'kaci_run.py'


@functools.cache
def driver():
    """The fork's kaci_run module (standard library only), for reading results."""
    spec = importlib.util.spec_from_file_location('kaci_run', runner())
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def version() -> str:
    """Source (with the driver), reference, compiler and zlib."""
    prefix = impls._pixi_env_prefix('kaci')
    gcc = impls._conda_version(prefix, 'gcc_impl_linux-64')
    zlib = impls._conda_version(prefix, 'zlib')
    return (f'{datasets.tool_source("kaci").sha256[:8]}+ref.{datasets.tool_source("kaci_ref").sha256[:8]}'
            f'+gcc.{gcc}+zlib.{zlib}')


def _check(v: str) -> None:
    if version() != v:
        raise RuntimeError('kaci changed since the task graph was built; re-run jug')


def exclusion_name(exclude: tuple[str, ...]) -> str:
    """Short name of an exclusion: `none`, `codetta` or a hash of the lists."""
    if not exclude:
        return 'none'
    if tuple(sorted(exclude)) == tuple(sorted(CODETTA_EXCLUDE)):
        return 'codetta'
    return hashlib.sha256(','.join(sorted(exclude)).encode()).hexdigest()[:8]


def exclusion_key(exclude: tuple[str, ...]) -> str:
    """Name of an exclusion ('' for none), with the Codetta source its lists
    come from."""
    if not exclude:
        return ''
    return f'x{exclusion_name(exclude)}.{datasets.tool_source("codetta").sha256[:8]}'


def settings_key(max_query_count: int, table: str, exclude: tuple[str, ...] = NO_EXCLUDE) -> str:
    """Name of the run settings, for output paths."""
    t = {TABLE: 'paper', STANDARD: 'standard'}.get(table)
    key = f'mqc{max_query_count}-{t or hashlib.sha256(table.encode()).hexdigest()[:8]}'
    x = exclusion_key(tuple(exclude))
    return f'{key}-{x}' if x else key


def _python() -> Path:
    return Path(impls._pixi_env_prefix('kaci')) / 'bin' / 'python'


def _argv(*args) -> list[str]:
    return ['env', 'PYTHONPATH=', 'PYTHONNOUSERSITE=1', str(_python()), '-I', str(runner()), *map(str, args)]


def library(v: str) -> Path:
    """The library of version ``v``, built if missing, under a lock (workers
    that start together would race to build it)."""
    lib = paths.kaci_library(v)
    if lib.exists():
        return lib
    lib.parent.mkdir(parents=True, exist_ok=True)
    with open(lib.parent / 'build.lock', 'w') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if not lib.exists():
            prefix = Path(impls._pixi_env_prefix('kaci'))
            p = subprocess.run(_argv('build', '--src', datasets.tool_repo('kaci') / 'src', '--out', lib,
                                     '--cc', prefix / 'bin' / 'gcc', '--prefix', prefix),
                               capture_output=True, text=True)
            if p.returncode != 0:
                raise RuntimeError(f'Building kaci failed:\n{p.stdout}{p.stderr}')
    return lib


def reference(v: str | None = None, exclude: tuple[str, ...] = NO_EXCLUDE) -> Path:
    """The binary k-mer reference (`ref.bin` in the unpacked archive); with
    ``exclude``, a copy without those families, built if missing (under a
    lock; ~8 GB in generated/kaci/<v>/)."""
    refs = sorted(datasets.tool_repo('kaci_ref').rglob('*.bin'))
    if len(refs) != 1:
        raise RuntimeError(f'Expected one .bin in the kaci reference, got {refs}')
    if not exclude:
        return refs[0]
    if v is None:
        raise ValueError('a filtered reference needs the version')
    out = paths.kaci_reference(v, exclusion_key(tuple(exclude)))
    if out.exists():
        return out
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out.parent / 'build.lock', 'w') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if not out.exists():
            res = datasets.tool_repo('codetta') / 'resources'
            lists = [res / f'{x}_pfams.txt' for x in sorted(exclude)]
            missing = [str(f) for f in lists if not f.exists()]
            if missing:
                raise RuntimeError(f'No such Codetta exclusion list: {missing}')
            p = subprocess.run(_argv('filter-ref', '--ref', refs[0], '--families', refs[0].with_name('families.txt'),
                                     '--exclude', *lists, '--out', out), capture_output=True, text=True)
            if p.returncode != 0:
                raise RuntimeError(f'Filtering the kaci reference failed:\n{p.stdout}{p.stderr}')
            (out.parent / f'{out.stem}.log').write_text(p.stdout + p.stderr)
    return out


def threads() -> int:
    return int(os.environ.get('KACI_THREADS', 8))


def run_files(v: str, jobs: dict[Path, Path], max_query_count: int = MAX_QUERY_COUNT, table: str = TABLE,
              n_threads: int | None = None, log: Path | None = None,
              exclude: tuple[str, ...] = NO_EXCLUDE) -> None:
    """Run kaci (one process, one reference load) on ``jobs`` ({output JSON:
    genome FASTA}). Raises, naming the failed genomes, if any failed; the
    others' outputs are written all the same. kaci's messages go to ``log``
    (default: inherited stdout and stderr)."""
    _check(v)
    if not jobs:
        return
    lib = library(v)
    with tempfile.NamedTemporaryFile('w', suffix='.tsv', delete=False) as f:
        for out, genome in jobs.items():
            if '\t' in f'{out}{genome}' or '\n' in f'{out}{genome}':
                raise ValueError(f'Tab or newline in path {genome} or {out}')
            f.write(f'{Path(genome).resolve()}\t{Path(out).resolve()}\n')
        pairs = f.name
    argv = _argv('run', '--lib', lib, '--ref', reference(v, exclude), '--threads', n_threads or threads(),
                 '--max-query-count', max_query_count, '--table', table, '--pairs', pairs)
    try:
        if log is None:   # kaci's messages to stderr: stdout is for results
            p = subprocess.run(argv, stdout=sys.stderr)
        else:
            log.parent.mkdir(parents=True, exist_ok=True)
            with open(log, 'w') as fh:
                p = subprocess.run(argv, stdout=fh, stderr=subprocess.STDOUT)
    finally:
        os.unlink(pairs)
    if p.returncode != 0:
        failed = [str(g) for o, g in jobs.items() if not Path(o).exists()]
        where = f'; see {log}' if log else ''
        raise RuntimeError(f'kaci failed (exit {p.returncode}) on {len(failed)} of {len(jobs)} genomes'
                           f'{where}: {", ".join(failed[:10])}{" ..." if len(failed) > 10 else ""}')


def _valid(out: Path) -> bool:
    try:
        driver().load_result(out)
        return True
    except driver().KaciError:
        return False


def run_genomes(v: str, genomes: dict[str, Path], max_query_count: int = MAX_QUERY_COUNT,
                table: str = TABLE, n_threads: int | None = None,
                exclude: tuple[str, ...] = NO_EXCLUDE) -> dict[str, dict]:
    """kaci on ``genomes`` ({genome_id: FASTA}), outputs kept in
    generated/kaci/ (so a batch that fails part-way resumes where it
    stopped); returns {genome_id: `summarize`'s summary}."""
    settings = settings_key(max_query_count, table, exclude)
    outs = {gid: paths.kaci_output(v, settings, gid) for gid in genomes}
    todo = {outs[gid]: Path(g) for gid, g in genomes.items() if not _valid(outs[gid])}
    if todo:
        digest = hashlib.sha256('\n'.join(sorted(genomes)).encode()).hexdigest()[:12]
        log = paths.KACI_DIR / paths._safe(v) / paths._safe(settings) / 'logs' / f'batch-{digest}.log'
        run_files(v, todo, max_query_count, table, n_threads, log, exclude)
    return {gid: parse(out) for gid, out in outs.items()}


@TaskGenerator
def run_batch(v: str, genomes: list, max_query_count: int, table: str, exclude: tuple) -> list[dict]:
    """kaci on a batch of genomes, ``genomes`` as (genome_id, source) pairs
    (``exclude``: families left out of the reference, as names of Codetta's
    lists; NO_EXCLUDE or CODETTA_EXCLUDE)
    (sources as in `mags.fasta`; resolved here, so task hashes hold no
    machine-specific paths). One row per genome: `summarize`'s summary, and
    `exclude` (`exclusion_name`).
    The thread count ($KACI_THREADS) does not change the results."""
    _check(v)
    fastas = {gid: mags.fasta(gid, source) for gid, source in genomes}
    res = run_genomes(v, fastas, max_query_count, table, exclude=tuple(exclude))
    sources = dict(genomes)
    return [{'genome_id': gid, 'source': sources[gid], 'exclude': exclusion_name(tuple(exclude)), **res[gid]}
            for gid in fastas]


def parse(path) -> dict:
    """The driver's summary of a kaci JSON: the inferred code (the paper's
    thresholds), the TGA call and its evidence, the table it implies, and the
    other codons read differently from the standard code."""
    d = driver()
    return d.summarize(d.load_result(path))


COLUMNS = ['tga', 'kaci_table', 'tga_n', 'tga_p_W', 'tga_p_G', 'n_total', 'other_reassigned', 'code']


def _name(p: Path) -> str:
    n = p.name
    for ext in ('.gz', '.fna', '.fasta', '.fa'):
        n = n.removesuffix(ext)
    return n


def main(argv=None):
    p = argparse.ArgumentParser(description='kaci (genetic-code inference) on genomes; prints a summary per genome.')
    p.add_argument('--threads', type=int, default=None, help='default: $KACI_THREADS or 8')
    p.add_argument('--max-query-count', type=int, default=MAX_QUERY_COUNT)
    p.add_argument('--table', default=TABLE, help="query translation table (default: kaci's paper's)")
    p.add_argument('--outdir', type=Path, default=Path('.'), help='for FASTA files (default: .)')
    p.add_argument('--source', help='genomes are IDs: reference, or a MAG collection (spire, shdogs, ...)')
    p.add_argument('--exclude', choices=['none', 'codetta'], default='none',
                   help="families left out of the reference: none, or those Codetta leaves out by default")
    p.add_argument('genomes', nargs='+')
    a = p.parse_args(argv)
    v = version()
    exclude = CODETTA_EXCLUDE if a.exclude == 'codetta' else NO_EXCLUDE
    settings = settings_key(a.max_query_count, a.table, exclude)
    if a.source:
        files = {g: mags.fasta(g, a.source) for g in a.genomes}
        outs = {g: paths.kaci_output(v, settings, g) for g in files}
    else:
        files = {}
        for g in map(Path, a.genomes):
            n = _name(g)
            if n in files:
                sys.exit(f'Two genomes named {n}: {files[n]} and {g}')
            files[n] = g
        outs = {n: a.outdir / f'{n}.json' for n in files}
    error = None
    try:
        if a.source:
            run_genomes(v, files, a.max_query_count, a.table, a.threads, exclude)
        else:
            run_files(v, {outs[n]: g for n, g in files.items()}, a.max_query_count, a.table, a.threads,
                      exclude=exclude)
    except (RuntimeError, driver().KaciError) as e:
        error = e
    print('\t'.join(['genome', *COLUMNS]))
    for g, out in outs.items():
        if out.exists():
            d = parse(out)
            print('\t'.join([g, *(str(d[k]) for k in COLUMNS)]))
    if error:
        sys.exit(str(error))


if __name__ == '__main__':
    main()
