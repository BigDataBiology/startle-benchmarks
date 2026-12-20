"""SPIRE MAGs: startle's automatic translation-table choice (`-g auto`)
against CheckM2's call, and CheckM2's completeness and contamination from
its own Prodigal calls against those from startle's:
- startle-longest under the table CheckM2 chose, so only the gene calls differ;
- startle as a user would run it, `-g auto` and its best model, choosing
  table and genes itself;
and Codetta (bench/codetta.py) on the MAGs where the table is in doubt, on
controls, and on the benchmark genomes.

Runs on the selected MAGs that are downloaded (`pixi run spire-fetch`); MAGs
SPIRE does not serve are skipped. Results: generated/spire/*.tsv, read by
`python -m bench.spire_report`. The MAGs of the lineage panels (alt_code,
near, checkm2_4_elsewhere; some are also in C or D) and those only in the
scale panels (C, D, D_HQ) are batched apart, into their own tables (`*_scale.tsv`
for the latter), so that downloading more scale-panel MAGs leaves the
lineage-panel batches, and the Codetta selection made from them, in place.

    pixi run spire-bench      # jug execute; CheckM2 tasks use $CHECKM2_THREADS (default 14) each

Each part names the startle build it uses, by version (the binary's hash);
the builds are kept in generated/startle-builds/ (`impls.keep_startle_build`
copies the current release build there). Moving a part to a newer startle
is a deliberate change here, and the other parts keep their results.
"""

from jug import barrier, value

from bench import codetta, spire_tasks
from bench.spire_tasks import batches

# startle 8f813e4 (-g auto): table choice; CheckM2 on longest.
STARTLE_8F813E4 = '0b5099eadc9f3299'
# startle 112567c (gene-length prior): CheckM2 on -g auto with the best model.
STARTLE_112567C = '198b2ce27d6ad8aa'

AUTO_MODELS = ['longest', 'coding-start-context-mix']
CHECKM2_MODELS = ['longest']                              # under CheckM2's table
CHECKM2_AUTO_MODELS = ['coding-start-context-mix-length']  # -g auto
AUTO_BATCH = 100
CHECKM2_BATCH = 200

LINEAGE_PANELS = ['alt_code', 'near', 'checkm2_4_elsewhere']
genome_ids = spire_tasks.downloaded_mags(panels=LINEAGE_PANELS)
scale_ids = spire_tasks.downloaded_mags(exclude=LINEAGE_PANELS)
checkm2_version = spire_tasks.checkm2_version()

auto = []
for model in AUTO_MODELS:
    for name, ids in batches(genome_ids, AUTO_BATCH):
        auto.append(spire_tasks.startle_auto(model, STARTLE_8F813E4, name, ids))
auto_table = spire_tasks.write_table(auto, 'startle_auto')

baseline = {}
for name, ids in batches(genome_ids, CHECKM2_BATCH):
    baseline[name] = spire_tasks.checkm2_prodigal(checkm2_version, name, ids)
checkm2 = list(baseline.values())
for model in CHECKM2_MODELS:
    for name, base in baseline.items():
        checkm2.append(spire_tasks.checkm2_startle(model, STARTLE_8F813E4, checkm2_version, name, base))
for model in CHECKM2_AUTO_MODELS:
    for name, ids in batches(genome_ids, CHECKM2_BATCH):
        checkm2.append(spire_tasks.checkm2_startle_auto(model, STARTLE_112567C, checkm2_version, name, ids))
checkm2_table = spire_tasks.write_table(checkm2, 'checkm2')

# Scale panels (C: uniform; D: one per species; D_HQ: best HQ MAG per species), the same parts and builds,
# for a representative comparison. The two sets of MAGs are disjoint, so
# their batch names (first..last ID) are too.
scale_auto = []
for model in AUTO_MODELS:
    for name, ids in batches(scale_ids, AUTO_BATCH):
        scale_auto.append(spire_tasks.startle_auto(model, STARTLE_8F813E4, name, ids))
spire_tasks.write_table(scale_auto, 'startle_auto_scale')

scale_baseline = {}
for name, ids in batches(scale_ids, CHECKM2_BATCH):
    scale_baseline[name] = spire_tasks.checkm2_prodigal(checkm2_version, name, ids)
scale_checkm2 = list(scale_baseline.values())
for model in CHECKM2_MODELS:
    for name, base in scale_baseline.items():
        scale_checkm2.append(spire_tasks.checkm2_startle(model, STARTLE_8F813E4, checkm2_version, name, base))
for model in CHECKM2_AUTO_MODELS:
    for name, ids in batches(scale_ids, CHECKM2_BATCH):
        scale_checkm2.append(spire_tasks.checkm2_startle_auto(model, STARTLE_112567C, checkm2_version, name, ids))
spire_tasks.write_table(scale_checkm2, 'checkm2_scale')

# Codetta: an independent check of the table, from Pfam alignments, on the
# MAGs where startle and CheckM2 disagree or the lineage is doubtful, on
# controls where they agree, and on the benchmark genomes (known tables).
# The MAG selection needs the CheckM2 results, hence the barrier (nothing
# else may sit before it: `jug execute --target` would wait on it forever).
CODETTA_AUTO_CALLER = 'startle-coding-start-context-mix-length-auto'
CODETTA_N_CONTROL = 30   # per table (11, 4, 25)

codetta_version = codetta.version()
codetta_resources = codetta.prepare(codetta_version)
codetta_mags = codetta.select_mags(checkm2_table, CODETTA_AUTO_CALLER, CODETTA_N_CONTROL)
barrier()
codetta_runs = [codetta.run(codetta_version, codetta_resources, gid, 'reference')
                for gid, _table in codetta.reference_genomes()]
codetta_runs += [codetta.run(codetta_version, codetta_resources, r['genome_id'], 'spire')
                 for r in value(codetta_mags)]
codetta_table = spire_tasks.write_table([codetta_runs], 'codetta')
