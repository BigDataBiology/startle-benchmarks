"""The benchmark's task graph, in two parts that share one Jug store
(`paths.BENCH_JUGDIR`):

- `tools()` (bench/jug_tools.py): what does not change as startle develops,
  so in principle runs once: the other gene callers on the reference
  genomes, CheckM2 on its own Prodigal calls of each MAG collection, and
  the translation-table checks (Codetta; kaci, with and without the
  families Codetta leaves out) on the SPIRE MAGs and the reference genomes.
- `startle()` (bench/jug_startle.py): startle on the reference genomes
  (full and oracle-stop mode), the evaluation of every run and the summary
  read by bench/report.py; and startle on the MAGs (`-g 11,4`, and CheckM2 on
  startle's calls). It uses the tool tasks it depends on (the other
  callers' runs, CheckM2's Prodigal baselines) directly, so Jug orders the
  two parts.

The builders are cached, so that each task is created once, however many
builders use it, and both parts can be built in one process (bench/jug_all.py,
for `jug status` and `jug cleanup` on the shared store: never clean it up
from one part alone, which would delete the other's results).

Jug hashes task arguments, not code: implementation versions and the
VERSION constants of reference.py / evaluate.py are passed as arguments, so
that changing any of them recomputes exactly the affected results. Paths go
to and from tasks relative to the repository root (`paths.relative`), and
downloaded inputs are hashed by content (`_input`), so the store holds on
any machine: run any part here or on a cluster and copy the store back
(the timing graph, bench/jug_timing.py, is the exception: one machine).
MAG tasks take the collection and genome IDs, resolved to paths when they
run.
"""

import functools
import hashlib
import sys
from dataclasses import asdict

from jug.hash import hash_one
from jug.utils import CustomHash

from . import codetta, datasets, evaluate, impls, kaci, mag_tasks, mags, paths, reference, tasks

# Startle on MAGs runs from a kept build (impls.keep_startle_build copies the
# current release build to generated/startle-builds/), so that rebuilding
# startle while working on the reference genomes does not redo days of
# CheckM2. Moving it to a newer build is a deliberate change here.
MAG_STARTLE = '51d1cfa38c5cb323'    # startle a907587 (-g 11,4: TGG control to the gene's stop, controls' spread across contigs)
MAG_MODELS = ['coding-start-context-mix-length-beta-seed-overlap']
AUTO_BATCH = 100       # startle -g 11,4: ~1 s per MAG
CHECKM2_BATCH = 200    # CheckM2: ~30 min per batch on 14 threads

# Translation-table checks: on these collections' MAGs, and on the reference
# genomes (known tables: positive controls).
TABLE_CHECK_COLLECTIONS = ['spire']
KACI_BATCH = 500       # ~30 CPU s per MAG, after ~40 s loading the reference
KACI_EXCLUSIONS = [kaci.NO_EXCLUDE, kaci.CODETTA_EXCLUDE]


# --- Inputs ---------------------------------------------------------------

@functools.cache
def genomes() -> dict:
    """The reference genomes, by ID (the manifest; all must be downloaded)."""
    gs = datasets.load_manifest()
    datasets.require_downloaded(gs)
    return {g.genome_id: g for g in gs}


@functools.cache
def _sources():
    return datasets.load_sources()


def _hash_input(rel: str) -> bytes:
    with open(paths.resolve(rel), 'rb') as f:
        return hash_one((rel, hashlib.file_digest(f, 'sha256').hexdigest()))


@functools.cache
def _input(path):
    """A downloaded file as a task argument: its path relative to the
    repository root (tasks resolve it with `paths.resolve`), hashed with its
    content, so that the graph hashes the same on any machine (run it here or
    on a cluster, and copy the store) and a download that changes the file
    invalidates the tasks that read it."""
    return None if path is None else CustomHash(paths.relative(path), _hash_input)


def genome_files(genome_id: str):
    return datasets.genome_files(genome_id, _sources())


def genome_fna(genome_id: str):
    return _input(genome_files(genome_id).genome)


@functools.cache
def version(impl_name: str) -> str:
    return impls.get(impl_name).version()


def runs_on(impl_name: str, genome_id: str) -> bool:
    return genomes()[genome_id].translation_table in impls.get(impl_name).tables


@functools.cache
def downloaded(collection: str) -> list[str]:
    """IDs of the collection's downloaded MAGs, sorted."""
    return list(mags.downloaded(collection))


@functools.cache
def collections() -> list[str]:
    """The MAG collections with downloaded MAGs (the others are skipped, with
    a warning, so that the reference genomes need no MAG downloads)."""
    out = []
    for c in mags.collections():
        if downloaded(c):
            out.append(c)
        else:
            print(f'graph: no {c} MAGs downloaded; skipping that collection', file=sys.stderr)
    return out


@functools.cache
def mag_batches(collection: str, size: int) -> list[tuple[str, list[str]]]:
    """Batches of the collection's downloaded MAGs, by panel (`mags.by_panel`:
    adding a panel leaves the other panels' batches in place), over each
    panel's sorted IDs (so more downloads in a panel shift its batches: run
    after downloading). Batch names start with the panel."""
    return [b for panel, ids in mags.by_panel(collection, downloaded(collection)).items()
            for b in mags.batches(ids, size, prefix=f'{panel}-')]


@functools.cache
def checkm2_version() -> str:
    return mag_tasks.checkm2_version()


# --- Tools ----------------------------------------------------------------

TOOLS = [n for n in impls.BENCHMARKED if not impls.is_startle(n)]
STARTLE = [n for n in impls.BENCHMARKED if impls.is_startle(n)]


@functools.cache
def tool_run(impl_name: str, genome_id: str):
    g = genomes()[genome_id]
    return tasks.run_impl(impl_name, version(impl_name), genome_id, genome_fna(genome_id), g.translation_table)


@functools.cache
def comparisons() -> list:
    """The impls.COMPARE pairs (e.g. Prodigal against pyrodigal), a sanity check."""
    out = []
    for gid in genomes():
        for a, b in impls.COMPARE:
            if runs_on(a, gid) and runs_on(b, gid):
                out.append(tasks.compare_runs(tool_run(a, gid), tool_run(b, gid), evaluate.VERSION))
    return out


@functools.cache
def checkm2_prodigal(collection: str) -> dict:
    """CheckM2 on its own Prodigal calls, by batch: the baseline, and the
    table CheckM2 chooses for each MAG."""
    return {name: mag_tasks.checkm2_prodigal(collection, checkm2_version(), name, ids)
            for name, ids in mag_batches(collection, CHECKM2_BATCH)}


def table_check_genomes() -> list[tuple[str, str]]:
    """(genome_id, source) of the genomes the table checks run on."""
    out = [(gid, 'reference') for gid in genomes()]
    for c in TABLE_CHECK_COLLECTIONS:
        if c in collections():
            out += [(gid, c) for gid in downloaded(c)]
    return out


@functools.cache
def codetta_runs() -> list:
    v = codetta.version()
    resources = codetta.prepare(v)
    return [codetta.run(v, resources, gid, source) for gid, source in table_check_genomes()]


@functools.cache
def kaci_runs() -> list:
    """kaci with each exclusion in KACI_EXCLUSIONS; the reference genomes in
    one batch, each collection's MAGs in batches of KACI_BATCH."""
    v = kaci.version()
    groups = [[(gid, 'reference') for gid in genomes()]]
    for c in (c for c in TABLE_CHECK_COLLECTIONS if c in collections()):
        groups += [[(gid, c) for gid in ids] for _, ids in mag_batches(c, KACI_BATCH)]
    return [kaci.run_batch(v, batch, kaci.MAX_QUERY_COUNT, kaci.TABLE, exclude)
            for exclude in KACI_EXCLUSIONS for batch in groups]


def tools() -> dict:
    """All tool tasks, and the tables they write (results/<collection>/
    checkm2_prodigal.tsv, results/genetic_code/{codetta,kaci}.tsv)."""
    out = {'runs': [tool_run(n, gid) for n in TOOLS for gid in genomes() if runs_on(n, gid)],
           'comparisons': comparisons()}
    for c in collections():
        out[f'{c}/checkm2_prodigal'] = tasks.write_table(list(checkm2_prodigal(c).values()), c, 'checkm2_prodigal')
    out['codetta'] = tasks.write_table([codetta_runs()], 'genetic_code', 'codetta')
    out['kaci'] = tasks.write_table(kaci_runs(), 'genetic_code', 'kaci')
    return out


# --- startle --------------------------------------------------------------

@functools.cache
def reference_of(genome_id: str):
    g = genomes()[genome_id]
    f = genome_files(genome_id)
    return tasks.load_reference(genome_id, genome_fna(genome_id), _input(f.reference), _input(f.verified),
                                _input(f.silver), g.translation_table, reference.VERSION)


@functools.cache
def stop_list(genome_id: str):
    """The oracle-stop list, only where there are starts to score (else None)."""
    f = genome_files(genome_id)
    if f.verified is None and f.silver is None:
        return None
    return tasks.write_stop_list(reference_of(genome_id), reference.VERSION)


def startle_reference() -> object:
    """Startle variants on the reference genomes, every run evaluated, and
    the summary (bench/report.py reads it as the jugfile's `summary`)."""
    metrics = []
    for gid, g in genomes().items():
        ref = reference_of(gid)
        for name in impls.BENCHMARKED:
            if not runs_on(name, gid):
                continue
            if impls.is_startle(name):
                run = tasks.run_startle(name, version(name), gid, genome_fna(gid), g.translation_table)
            else:
                run = tool_run(name, gid)
            metrics.append(tasks.evaluate_run(run, ref, evaluate.VERSION))
            if impls.get(name).oracle_stops and stop_list(gid) is not None:
                oracle = tasks.run_startle_oracle(name, version(name), gid, genome_fna(gid), g.translation_table,
                                                  stop_list(gid))
                metrics.append(tasks.evaluate_run(oracle, ref, evaluate.VERSION))
    return tasks.summarize([asdict(g) for g in genomes().values()], [reference_of(gid) for gid in genomes()],
                           metrics, comparisons())


def startle_mags(collection: str) -> dict:
    """Startle (MAG_STARTLE) on a collection's MAGs, with each of MAG_MODELS:
    its table choice (`-g 11,4`; results/<collection>/startle_auto.tsv), and
    CheckM2 on its proteins (results/<collection>/checkm2_startle.tsv), under
    the table CheckM2 chose in its Prodigal run (so only the gene calls
    differ) and with `-g 11,4` (startle as a user would run it)."""
    auto = [mag_tasks.startle_auto(collection, model, MAG_STARTLE, name, ids)
            for model in MAG_MODELS for name, ids in mag_batches(collection, AUTO_BATCH)]
    checkm2 = []
    for model in MAG_MODELS:
        for name, base in checkm2_prodigal(collection).items():
            checkm2.append(mag_tasks.checkm2_startle(collection, model, MAG_STARTLE, checkm2_version(), name, base))
        for name, ids in mag_batches(collection, CHECKM2_BATCH):
            checkm2.append(mag_tasks.checkm2_startle_auto(collection, model, MAG_STARTLE, checkm2_version(), name,
                                                          ids))
    return {'startle_auto': tasks.write_table(auto, collection, 'startle_auto'),
            'checkm2_startle': tasks.write_table(checkm2, collection, 'checkm2_startle')}


def startle() -> object:
    """All startle tasks (and the tool tasks they use); returns the summary."""
    summary = startle_reference()
    for c in collections():
        startle_mags(c)
    return summary
