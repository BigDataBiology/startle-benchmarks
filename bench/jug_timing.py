"""Timing runs. Kept apart from the benchmark graph because timings are noisy
under contention: run with a SINGLE worker (`pixi run time`), never in
parallel, on an otherwise idle machine. Own Jug store (paths.TIMING_JUGDIR).
"""

from jug.utils import timed_path

from bench import graph, tasks
from bench.impls import BENCHMARKED

# Unlike bench/graph.py, inputs are absolute paths hashed with their mtime
# (`timed_path`): timings only compare on one machine, so this graph is never
# moved, and its hashes stay those of the timings already taken.
timings = [tasks.time_task(name, graph.version(name), gid, timed_path(str(graph.genome_files(gid).genome)),
                           g.translation_table)
           for gid, g in graph.genomes().items() for name in BENCHMARKED if graph.runs_on(name, gid)]
