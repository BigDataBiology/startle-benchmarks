"""SPIRE MAGs: startle's automatic translation-table choice (`-g auto`)
against CheckM2's call, and CheckM2's completeness and contamination from
its own Prodigal calls against those from startle's.

Runs on the selected MAGs that are downloaded (`pixi run spire-fetch`); MAGs
SPIRE does not serve are skipped. Results: generated/spire/*.tsv, read by
`python -m bench.spire_report`.

    pixi run spire-bench      # jug execute; CheckM2 tasks use CHECKM2_THREADS each
"""

import os

from bench import impls, paths, spire, spire_tasks

AUTO_MODELS = ['longest', 'coding-start-context-mix']
CHECKM2_MODELS = ['longest']
AUTO_BATCH = 100
CHECKM2_BATCH = 200
CHECKM2_THREADS = int(os.environ.get('CHECKM2_THREADS', '14'))

pins = spire.load_pins()
genome_ids = sorted(g for g in pins if paths.spire_mag(g).exists())
if not genome_ids:
    raise SystemExit('No SPIRE MAGs downloaded: run `pixi run spire-fetch`')

startle_version = impls.get('startle-longest').version()
checkm2_version = spire_tasks.checkm2_version()


def batches(ids, size):
    for i in range(0, len(ids), size):
        yield f'{ids[i]}..{ids[min(i + size, len(ids)) - 1]}', ids[i:i + size]


auto = []
for model in AUTO_MODELS:
    for name, ids in batches(genome_ids, AUTO_BATCH):
        auto.append(spire_tasks.startle_auto(model, startle_version, name, ids))
auto_table = spire_tasks.write_table(auto, 'startle_auto')

baseline = {}
for name, ids in batches(genome_ids, CHECKM2_BATCH):
    baseline[name] = spire_tasks.checkm2_prodigal(checkm2_version, name, ids, CHECKM2_THREADS)
checkm2 = list(baseline.values())
for model in CHECKM2_MODELS:
    for name, base in baseline.items():
        checkm2.append(spire_tasks.checkm2_startle(model, startle_version, checkm2_version, name, base,
                                                   CHECKM2_THREADS))
checkm2_table = spire_tasks.write_table(checkm2, 'checkm2')
