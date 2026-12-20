"""Timing runs. Kept apart from the benchmark graph because timings are noisy
under contention: run with a SINGLE worker (`pixi run time`), never in
parallel, on an otherwise idle machine. Own Jug store (paths.TIMING_JUGDIR).
"""

from bench import graph, tasks
from bench.impls import BENCHMARKED

timings = [tasks.time_task(name, graph.version(name), gid, graph.genome_fna(gid), g.translation_table)
           for gid, g in graph.genomes().items() for name in BENCHMARKED if graph.runs_on(name, gid)]
