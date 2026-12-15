"""Benchmark task graph. Run with `pixi run bench` (add workers by running it
again in other terminals); check progress with `pixi run status`.

Reads downloaded inputs from external/ (fill it with `pixi run fetch`);
writes everything to generated/.
"""

from dataclasses import asdict

from jug.utils import timed_path

from bench import datasets, evaluate, impls, reference, tasks

genomes = datasets.load_manifest()
datasets.require_downloaded(genomes)
sources = datasets.load_sources()
# Jug hashes task arguments, not code. Implementation versions and the
# VERSION constants of reference.py / evaluate.py are passed as arguments so
# that changing any of them recomputes exactly the affected results.
versions = {name: impls.get(name).version() for name in impls.BENCHMARKED}


def _timed(p):
    return None if p is None else timed_path(str(p))


refs = []
metrics = []
comparisons = []
for g in genomes:
    files = datasets.genome_files(g.genome_id, sources)
    fna = _timed(files.genome)
    ref = tasks.load_reference(g.genome_id, fna, _timed(files.reference), _timed(files.verified),
                               _timed(files.silver), g.translation_table, reference.VERSION)
    refs.append(ref)
    # Oracle-stop mode only where there are starts to score.
    stops = None
    if files.verified is not None or files.silver is not None:
        stops = tasks.write_stop_list(ref, reference.VERSION)
    runs = {}
    for name in impls.BENCHMARKED:
        impl = impls.get(name)
        if g.translation_table not in impl.tables:
            continue
        runs[name] = tasks.run_impl(name, versions[name], g.genome_id, fna, g.translation_table)
        metrics.append(tasks.evaluate_run(runs[name], ref, evaluate.VERSION))
        if stops is not None and impl.oracle_stops:
            oracle = tasks.run_impl_oracle(name, versions[name], g.genome_id, fna, g.translation_table, stops)
            metrics.append(tasks.evaluate_run(oracle, ref, evaluate.VERSION))
    for a, b in impls.COMPARE:
        if a in runs and b in runs:
            comparisons.append(tasks.compare_runs(runs[a], runs[b], evaluate.VERSION))

summary = tasks.summarize([asdict(g) for g in genomes], refs, metrics, comparisons)
