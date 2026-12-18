"""MAG collections deposited at ENA (bench/ena_mags.py; for now `shdogs`, the
Shanghai dog gut MAGs): CheckM2's completeness and contamination from its own
Prodigal calls against those from startle's,
- under the table CheckM2 chose, so only the gene calls differ;
- with `-g auto`, startle choosing the table itself.

Runs on each collection's downloaded MAGs (`pixi run ena-fetch <collection>`).
Results: generated/ena/<collection>/checkm2.tsv, read by
`python -m bench.ena_report`.

    pixi run ena-bench    # jug execute; CheckM2 tasks use $CHECKM2_THREADS (default 14) each

Startle runs from a kept build (generated/startle-builds/), named by version.
"""

from bench import ena_mags, ena_tasks, spire_tasks
from bench.spire_tasks import batches

# startle 112567c (gene-length prior), as in bench/jug_spire.py.
STARTLE_112567C = '198b2ce27d6ad8aa'

CHECKM2_MODELS = ['coding-start-context-mix-length']        # under CheckM2's table
CHECKM2_AUTO_MODELS = ['coding-start-context-mix-length']   # -g auto
CHECKM2_BATCH = 200

checkm2_version = spire_tasks.checkm2_version()

for collection in sorted(ena_mags.STUDIES):
    genome_ids = list(ena_tasks.downloaded_mags(collection))
    baseline = {}
    for name, ids in batches(genome_ids, CHECKM2_BATCH):
        baseline[name] = ena_tasks.checkm2_prodigal(collection, checkm2_version, name, ids)
    checkm2 = list(baseline.values())
    for model in CHECKM2_MODELS:
        for name, base in baseline.items():
            checkm2.append(ena_tasks.checkm2_startle(collection, model, STARTLE_112567C, checkm2_version, name,
                                                     base))
    for model in CHECKM2_AUTO_MODELS:
        for name, ids in batches(genome_ids, CHECKM2_BATCH):
            checkm2.append(ena_tasks.checkm2_startle_auto(collection, model, STARTLE_112567C, checkm2_version,
                                                          name, ids))
    ena_tasks.write_table(collection, checkm2, 'checkm2')
