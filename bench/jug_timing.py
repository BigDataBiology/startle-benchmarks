"""Timing runs. Kept apart from jugfile.py because timings are noisy under
contention: run with a SINGLE worker (`pixi run time`), never in parallel.
"""

from jug.utils import timed_path

from bench import datasets, impls, tasks

genomes = datasets.load_manifest()
datasets.require_downloaded(genomes)
sources = datasets.load_sources()
versions = {name: impls.get(name).version() for name in impls.BENCHMARKED}

timings = []
for g in genomes:
    fna = timed_path(str(datasets.genome_files(g.genome_id, sources).genome))
    for name in impls.BENCHMARKED:
        if g.translation_table in impls.get(name).tables:
            timings.append(tasks.time_impl(name, versions[name], g.genome_id, fna, g.translation_table))
