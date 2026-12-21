# startle-benchmarks

The benchmark for [startle](https://github.com/BigDataBiology/startle), a gene
predictor for microbial genomes. It compares startle with Prodigal, pyrodigal,
Balrog and deeprok: start-site accuracy against experimentally verified starts, 3′
accuracy against reference annotations, plus time and memory. A second part
runs on thousands of metagenome-assembled genomes (MAGs) from SPIRE: startle's
automatic choice of translation table, and CheckM2 run on startle's gene calls
instead of Prodigal's. `PLAN.md` has the plan and the results so far; `CLAUDE.md`
describes how the code is organised.

## Quick start

```bash
git clone --recurse-submodules https://github.com/BigDataBiology/startle-benchmarks.git
cd startle-benchmarks
pixi install -e balrog   # Balrog's own environment (PyTorch, MMseqs2)
pixi install -e deeprok  # deeprok's own environment (PyTorch)
pixi run build    # build startle (the startle/ submodule)
pixi run fetch    # download genomes and verified starts into external/
pixi run bench    # run the benchmark (run in several terminals for parallelism)
pixi run report   # print tables; also written to generated/reports/
pixi run test     # Python and Rust tests
```

## The startle submodule

`startle/` is a git submodule pinned to a specific startle commit, so every
commit here records exactly which version of startle it benchmarks. The
benchmark only uses startle's command-line interface and its GFF3 output (the
contract in `CLAUDE.md`). Jug results are keyed on a hash of the startle
binary, so rebuilding it invalidates startle's results, committed or not.
`pixi run report` prints the startle commit the results come from.

To work on startle and benchmark the changes:

```bash
cd startle
git switch main            # a submodule checkout starts on a detached HEAD
# ... edit, then:
pixi run bench && pixi run report
git commit -a && git push  # in startle
cd ..
git add startle
git commit                 # records the new startle commit; put the results table in the message
```

Recommended settings for this repository:

```bash
git config push.recurseSubmodules check   # refuse to push if startle's commit is not pushed
git config submodule.recurse true         # pull/checkout also update startle/
```

To move to the latest startle `main` without editing it:
`git submodule update --remote startle`.

## Where data lives

| Directory | What | In git? | Re-create with |
|---|---|---|---|
| `data/` | curated: genome manifest, pinned download sources (URL + SHA-256) for genomes, tool data and MAG collections; the MAG selections | yes | — |
| `external/` | downloaded from outside (genomes, model weights and databases, MAGs); read-only for the benchmark | no | `pixi run fetch`, `spire-fetch`, `ena-fetch` |
| `generated/` | everything the benchmark produces (Jug stores, gene calls, reports) | no | `pixi run tools`, `bench` |

Both `external/` and `generated/` can be deleted at any time, or replaced by
symlinks to another disk.

## License

The code in this repository is MIT licensed; see `LICENSE`. That does not
cover the genomes, annotations and verified-start tables the benchmark
downloads: they keep their sources' terms (listed in `data/sources.tsv`), and
are fetched from those sources, never redistributed here.
