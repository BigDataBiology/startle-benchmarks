"""SPIRE MAGs: CheckM2 on startle's genes with startle run as a user would,
`-g auto` and its best model, choosing table and genes itself. The parallel
test to bench/jug_spire.py, which fixes the table to CheckM2's choice; the
report compares both with CheckM2 on its own Prodigal calls (from
bench/jug_spire.py).

Its own jugdir, so it can run alongside bench/jug_spire.py with another
startle binary ($STARTLE_BIN; startle's version is the binary's hash):

    pixi run jug execute --jugdir generated/spire_auto.jugdata bench/jug_spire_auto.py

Results: generated/spire/checkm2_startle_auto.tsv, read by
`python -m bench.spire_report`.
"""

from bench import impls, spire_tasks
from bench.spire_tasks import batches

MODELS = ['coding-start-context-mix-length']
CHECKM2_BATCH = 200

genome_ids = spire_tasks.downloaded_mags()
startle_version = impls.get('startle-longest').version()
checkm2_version = spire_tasks.checkm2_version()

runs = [spire_tasks.checkm2_startle_auto(model, startle_version, checkm2_version, name, ids)
        for model in MODELS
        for name, ids in batches(genome_ids, CHECKM2_BATCH)]
table = spire_tasks.write_table(runs, 'checkm2_startle_auto')
