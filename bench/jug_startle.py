"""The startle part of the benchmark (bench/graph.py, `graph.startle()`):
startle's variants on the reference genomes, the evaluation of every run
(the other tools' too) and the summary read by bench/report.py; and startle on
the MAGs of each collection (`-g 11,4`; CheckM2 on its calls). Run it again as
startle develops: a rebuild changes startle's version (its binary's hash),
which reruns the reference-genome tasks; the MAG tasks use the kept build
named in `graph.MAG_STARTLE`.

    pixi run bench     # jug execute (start it again in other terminals to add workers)
    pixi run status    # both parts

It shares its Jug store with bench/jug_tools.py and depends on tool tasks
(the other callers' runs, CheckM2's Prodigal runs), which it runs too if they
are not done. To run only startle's reference-genome tasks and their
evaluations: `--name 'bench.tasks.*'`.

Reads downloaded inputs from external/ (fill it with `pixi run fetch`);
writes everything to generated/.
"""

from bench import graph

summary = graph.startle()
