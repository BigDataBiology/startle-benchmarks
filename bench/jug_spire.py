"""SPIRE MAGs: startle's automatic translation-table choice (`-g auto`)
against CheckM2's call, and CheckM2's completeness and contamination from
its own Prodigal calls against those from startle's.

Runs on the selected MAGs that are downloaded (`pixi run spire-fetch`); MAGs
SPIRE does not serve are skipped. Results: generated/spire/*.tsv, read by
`python -m bench.spire_report`.

    pixi run spire-bench      # jug execute; CheckM2 tasks use $CHECKM2_THREADS (default 14) each

bench/jug_spire_auto.py is the parallel test with startle choosing the table.
"""

from bench import impls, spire_tasks
from bench.spire_tasks import batches

AUTO_MODELS = ['longest', 'coding-start-context-mix']
CHECKM2_MODELS = ['longest']
AUTO_BATCH = 100
CHECKM2_BATCH = 200

genome_ids = spire_tasks.downloaded_mags()

startle_version = impls.get('startle-longest').version()
checkm2_version = spire_tasks.checkm2_version()


auto = []
for model in AUTO_MODELS:
    for name, ids in batches(genome_ids, AUTO_BATCH):
        auto.append(spire_tasks.startle_auto(model, startle_version, name, ids))
auto_table = spire_tasks.write_table(auto, 'startle_auto')

baseline = {}
for name, ids in batches(genome_ids, CHECKM2_BATCH):
    baseline[name] = spire_tasks.checkm2_prodigal(checkm2_version, name, ids)
checkm2 = list(baseline.values())
for model in CHECKM2_MODELS:
    for name, base in baseline.items():
        checkm2.append(spire_tasks.checkm2_startle(model, startle_version, checkm2_version, name, base))
checkm2_table = spire_tasks.write_table(checkm2, 'checkm2')
