"""The tools part of the benchmark (bench/graph.py, `graph.tools()`): what does
not change as startle develops, so in principle runs once.

- Prodigal, pyrodigal, Balrog and deeprok on the reference genomes;
- CheckM2 on its own Prodigal calls, on each MAG collection's downloaded MAGs;
- Codetta and kaci (with and without the families Codetta leaves out) on the
  SPIRE MAGs and the reference genomes.

    pixi run tools     # jug execute; shares its Jug store with bench/jug_startle.py

The tasks need very different resources, so on a cluster run each kind with
its own workers (`--name`, exact task names; `*` wildcards):

    bench.tasks.run_impl              Balrog ~10 min, deeprok ~30 min per genome (1 thread)
    bench.mag_tasks.checkm2_prodigal  $CHECKM2_THREADS (default 14) threads, ~15 GB: one per machine
    bench.codetta.run                 ~3-6 min per Mb on two hmmscan threads
    bench.kaci.run_batch              $KACI_THREADS (default 8) threads, 15 GB: one per machine
"""

from bench import graph

tools = graph.tools()
