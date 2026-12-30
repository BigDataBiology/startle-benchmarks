# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

The benchmark for **startle**, a microbial gene predictor (Rust), against Prodigal, pyrodigal, Balrog and deeprok. It measures start-site accuracy against experimentally verified starts, 3′ accuracy against reference annotations, and time and memory. The documents: `DATASETS.md` (the data in use, with sources and references), `RESULTS.md` (findings so far), `PLAN.md` (what is still to do, future datasets included) and `ChangeLog.md` (milestones). Keep each fact in one of them: a dataset moves from `PLAN.md` to `DATASETS.md` when it enters the benchmark, and a finding goes to `RESULTS.md`, not `PLAN.md`. Modelling work on startle itself happens in the `startle/` git submodule, which has its own docs (`GOALS.md`, `docs/roadmap.md`).

## Commands

Everything runs through pixi (linux-64; `PYTHONPATH` is set to the repository root, so `bench` imports as a package):

```bash
pixi install -e balrog   # Balrog's separate environment (PyTorch, MMseqs2)
pixi install -e deeprok  # deeprok's separate environment (PyTorch)
pixi run build           # cargo build --release in startle/
pixi run fetch           # download into external/ and verify checksums (python -m bench.datasets fetch [GENOME_ID ...] [--force])
pixi run python -m bench.datasets check   # re-verify downloads
pixi run tools           # jug execute on bench/jug_tools.py: the other tools (run once; on a cluster, each kind of task with its own workers)
pixi run bench           # jug execute on bench/jug_startle.py: startle (and any tool task it needs); start it again in other terminals to add workers
pixi run status          # jug status of both parts (bench/jug_all.py)
pixi run cleanup         # jug cleanup of the shared store, with both parts (never with one part alone)
pixi run report          # print tables (stdout only); their data also go to generated/reports/*.tsv
pixi run time            # timing runs (bench/jug_timing.py): a SINGLE worker only
pixi run spire-select   # choose SPIRE MAGs: data/spire_selection.tsv (needs the metadata from `fetch`)
pixi run spire-fetch [--panel P] [--limit N] [--dry-run]   # download them (~16 GB; ~0.4 MAGs/s, so ~16 h for all; resumable)
pixi run python -m bench.spire check     # re-hash downloaded MAGs against data/spire_mag_checksums.tsv
pixi install -e checkm2  # CheckM2's environment (its database comes from `fetch`, pinned in tool_sources.tsv)
pixi install -e codetta  # Codetta's environment (Python, numpy 1.26, HMMER 3.3.2; Codetta and its Pfam profiles come from `fetch`)
pixi install -e kaci     # kaci's environment (C compiler, zlib; our fork of kaci and its k-mer reference come from `fetch`)
pixi run kaci [--threads N] [--outdir DIR] [--exclude codetta] GENOME.fna[.gz] ...   # kaci (genetic-code inference) on FASTA files; prints a summary per genome
pixi run kaci --source reference mgen_g37 hsal_r1   # ... or on genomes by ID (source: reference, or a MAG collection: spire, shdogs), outputs in generated/kaci/
pixi run ena-list shdogs   # MAGs of an ENA study (bench/ena_mags.py; shdogs = Shanghai dog MAGs, PRJEB85799): data/shdogs_mags.tsv
pixi run ena-fetch shdogs [--from DIR] [--dry-run]   # download them (2.1 GB), or copy them from DIR when there; pins checksums
pixi run python -m bench.ena_mags check shdogs   # re-hash downloaded MAGs against data/shdogs_mag_checksums.tsv
pixi run ena-report      # tables of the ENA collections' results (also in generated/reports/ena_<collection>_*.tsv)
pixi run spire-report    # tables of the SPIRE results, with Codetta and kaci (also in generated/reports/spire_*.tsv)
pixi run code-report     # translation-table choice on the SPIRE MAGs: kaci (full and without Codetta's exclusions), CheckM2 and startle -g 11,4 against Codetta, by panel and quality (generated/reports/code_*.tsv)
pixi run quickscore BINARY [--model M] [--args '...'] [GENOME_ID ...]   # score any startle binary outside Jug (dev loop)
pixi run globdb-fetch    # download GlobDB r232 (python -m bench.globdb fetch; or set $GLOBDB_DIR to a mirror)
pixi run bank            # jug execute on bench/jug_bank.py: model banks from GlobDB, full and held-out (own store, generated/bank.jugdata)
pixi run bank-status     # jug status of the bank graph
pixi run python -m bench.fragments --meta --bank BANK [GENOME_ID ...]   # metagenomic fragment benchmark
pixi run test            # test-py (pytest bench/tests) and test-rs (cargo test in startle/)
pixi run pytest bench/tests/test_evaluate.py::test_name   # a single test
```

CI (`.github/workflows/ci.yml`) runs only `pixi run test`.

## Architecture

**Data separation is a hard rule.** All paths are defined in `bench/paths.py`, and no other module knows where data lives:
- `data/` is curated by hand and in git:
  - `manifest.tsv` lists the genomes, with translation table and initiation class;
  - `sources.tsv` gives the pinned URL, SHA-256 and provenance of each file, by role (`genome`, `reference`, `verified`, `silver`);
  - `tool_sources.tsv` does the same for tool data (a `.zip` or `.tar.gz` holding one directory), such as Balrog's model weights and CheckM2's DIAMOND database;
  - `collection_sources.tsv` does the same for the metadata tables of MAG collections (SPIRE), kept compressed as downloaded in `external/collections/<collection>/`;
  - `spire_lineages.tsv` lists, by hand, the lineages the SPIRE selection treats specially (`alt_code`: a code other than 11 in the literature; `near`: related table-11 lineages, the hard negatives);
  - two files in `data/` are written by scripts, and committed: `spire_selection.tsv`, by `pixi run spire-select` (`bench/spire.py`), which chooses the SPIRE MAGs from the pinned metadata, deterministically (hash of seed and ID), and downloads nothing (re-run it after changing the lineage table or the panel sizes); and `spire_mag_checksums.tsv`, by `pixi run spire-fetch`, which downloads the selected MAGs into `external/collections/spire/mags/` and, since SPIRE publishes no checksums, pins each MAG's SHA-256 on its first download (later downloads must match).
  - two more come from `bench/ena_mags.py`, for each MAG collection deposited at ENA (`STUDIES`; for now `shdogs`, the Shanghai dog MAGs): `<collection>_mags.tsv`, written by `pixi run ena-list <collection>` from the ENA Portal API (one row per MAG: its name, accessions, ENA's quality and taxonomy, and `file_id`, its WGS set or sequence accession); and `<collection>_mag_checksums.tsv`, by `pixi run ena-fetch <collection>`, which downloads the MAGs into `external/collections/<collection>/mags/<file_id>.fasta.gz` (or, with `--from DIR`, copies them from an earlier download) and pins the SHA-256 of each MAG's *uncompressed* FASTA on its first fetch (single-sequence MAGs come from ENA's Browser API uncompressed and are gzipped here, so their gzip bytes are not reproducible).
  Downloadable tables are pinned there, never copied into `data/`.
- `external/` holds the downloads (`genomes/<id>/`, `tools/<tool>/`, `archives/`). The benchmark only reads it, and `pixi run fetch` re-creates it. A source URL of the form `<archive>.zip#<member>` names one file inside a zip, and `<url>#extract=<name>` converts a downloaded supplementary file to GFF3 via `bench/extractors.py`; in both cases the downloaded file is verified by checksum and cached once in `archives/`.
- `generated/` holds all benchmark output (Jug stores, gene calls, result tables in `results/<group>/`, reports). Only the benchmark writes there, plus `bench/quickscore.py` in its own `generated/quickscore/`, and `pixi run tools` and `pixi run bench` re-create it. Run outputs go to `runs/<mode>/<impl>/<version>/<genome>.gff`, named from every task argument so that parallel workers never collide.
- `external/` and `generated/` can each be a symlink to another disk.
- Downloads are deliberately not Jug tasks. The graph passes reference-genome inputs to tasks as paths relative to the repository root, hashed with the file's content (`graph._input`), so a download that changes a file invalidates downstream tasks. MAG tasks take a collection and genome IDs (`bench/mags.py`), resolved to paths when they run; MAGs are pinned by checksum.

**Task graph** (`bench/graph.py`; tasks in `bench/tasks.py`, `bench/mag_tasks.py`, `bench/codetta.py`, `bench/kaci.py`). Two parts share one Jug store, `generated/bench.jugdata`:
- **tools** (`graph.tools()`, `bench/jug_tools.py`, `pixi run tools`): what does not change as startle develops, so in principle runs once. The other gene callers (`impls.BENCHMARKED` minus startle) on the reference genomes (`run_impl`; Balrog ~10 min per genome, deeprok ~30 min) and the `impls.COMPARE` pairs (prodigal vs pyrodigal, `compare_runs`, a sanity check); CheckM2 on its own Prodigal calls of each MAG collection (`mag_tasks.checkm2_prodigal`, batches of 200); and the table checks on the SPIRE MAGs and the reference genomes: Codetta, one task per genome, and kaci, in batches of 500, with the full reference and without the families Codetta leaves out (`graph.KACI_EXCLUSIONS`). Their tables: `results/<collection>/checkm2_prodigal.tsv`, `results/genetic_code/{codetta,kaci}.tsv`. The tasks need different resources, so on a cluster run each kind with its own workers (`--name`, listed in `bench/jug_tools.py`).
- **startle** (`graph.startle()`, `bench/jug_startle.py`, `pixi run bench`): on each reference genome, `load_reference` builds the reference; every startle variant runs (`run_startle`), and on genomes with a verified or silver set `write_stop_list` writes the oracle-stop list (stops of all included reference genes plus the verified and silver ones; `reference.stop_list`) and each variant with `oracle_stops=True` runs on it too (`run_startle_oracle`, mode `oracle`; the report shows oracle runs in their own table: only start accuracy means anything there). `evaluate_run` scores every run, the other tools' too, and `summarize` collects everything for `bench/report.py` (the jugfile's `summary`). On each MAG collection, with the kept startle build `graph.MAG_STARTLE` and each of `graph.MAG_MODELS`: `startle_auto` (`-g 11,4`: the choice, its TGA-readthrough evidence and Bayes factors, the `mixed_code` flag and the coding densities, batches of 100; `results/<collection>/startle_auto.tsv`) and CheckM2 with `--genes` on startle's proteins, translated by `bench/codes.py` as Prodigal writes them, under the table CheckM2 chose in its Prodigal run, so only the gene calls differ (`checkm2_startle`), and with startle choosing the table (`checkm2_startle_auto`, startle as a user would run it); `results/<collection>/checkm2_startle.tsv`.

The startle part uses the tool tasks it depends on (other callers' runs for evaluation, CheckM2's Prodigal runs for the table) as Jug dependencies, built by the same cached builders, so it runs them too if they are not done; it does not include Codetta and kaci (the reports join those). `bench/jug_all.py` builds both parts, for `pixi run status` and `pixi run cleanup`: `jug cleanup` with one part alone would delete the other's results. Rebuilding startle changes its version (its binary's hash) and reruns the reference-genome startle tasks and their evaluations; explicit invalidation (`pixi run jug invalidate --name 'bench.tasks.run_startle*' --jugdir generated/bench.jugdata bench/jug_startle.py`) is for anything else that changes their output. The MAG tasks run from a copy kept in `generated/startle-builds/startle-<version>` (`impls.keep_startle_build()` copies the current release build there; `impls.startle_build` checks the hash), so that rebuilding startle does not redo days of CheckM2: moving `graph.MAG_STARTLE` to a newer build is deliberate. Builds are not bit-reproducible across machines: to run the graph elsewhere, copy `generated/startle-builds/` with it, and `startle/target/release/startle` for the reference-genome startle tasks.

**Machine-independent store.** Paths go into and out of tasks relative to the repository root (`paths.relative`, resolved in the task by `paths.resolve`), and inputs are hashed by content, so a task hashes the same wherever the repository is, and its results (GFF, stop-list and table paths) are valid there too. So any part of the graph can run on a cluster: sync `external/`, the code and the startle binary there, run, and copy `generated/bench.jugdata` back with the outputs (`generated/runs/`, `generated/stops/`, `generated/results/`, ...; rsync without `--delete`, so both sides' results merge). The timing graph is the exception: its inputs are absolute paths with mtime (`timed_path`), as timings compare only on one machine.

MAG batches are cut by panel (`graph.mag_batches`, `mags.by_panel`): each SPIRE MAG is batched with the first panel of `mags.SPIRE_PANEL_ORDER` (the order panels were added) that has it, and an ENA collection is one panel. So a new panel, appended to that order (a panel missing from it is an error), batches only its own new MAGs and leaves the other batches in place; changing a panel's members changes its batches (and those of later panels sharing MAGs with it). Within a panel, batches run over the sorted IDs of its downloaded MAGs, so run a panel after its download finishes. Batch names start with the panel. Collections with no MAGs downloaded are skipped (with a warning), so the reference genomes need no MAG downloads. SPIRE MAGs are named by SPIRE ID; ENA MAGs by MAG name (`mag`, e.g. SHD1_0000), and linked as `<name>.fa.gz` for CheckM2, which names genomes after their files. A CheckM2 task uses `$CHECKM2_THREADS` (default 14) threads and DIAMOND's ~15 GB, and its temporary files go to `$TMPDIR` (the MAGs unpacked; on a cluster, node-local scratch); run one such worker per machine. `bench/spire_report.py` reads `results/spire/` and `results/genetic_code/` (panels, including the scale panels C, D, D_HQ: the best high-quality MAG of each of 10,000 species, come from `data/spire_selection.tsv`); `bench/ena_report.py` reads `results/<collection>/`. In the Jug of this environment, `--target` is `--name` (exact names, `*` wildcards); use `--pattern '/regex/'` for regexes.

**Codetta** (`bench/codetta.py`, through `bench/codetta_run.py` in its own environment): an independent check of the table, from the meaning of TGA in Pfam alignments (W: table 4, G: 25, none: 11), with its default exclusions. Our fork (github.com/luispedro/codetta, upstream `main` plus `--jobs`, `--seed` and `--hmmer_dir`; pinned in `tool_sources.tsv`, `codetta`) runs its hmmscan batches (~2 Mb of six-frame translation each) `$CODETTA_JOBS` at a time (default 2), one thread each, and fails on a failed batch, where upstream runs them one after another and ignores failures; results do not depend on the number of jobs. 6–12 CPU min per Mb, so hours for the largest bins. Codetta refuses paths with characters outside `[A-Za-z0-9_./~-]`, hence `paths.codetta_*`; its resource directory under `generated/codetta/` links into `external/` with absolute paths and is rebuilt when they do not resolve (as after copying to another machine).

**kaci** (`bench/kaci.py`): a fast alternative to Codetta for the table check, from amino-acid k-mers of Pfam families (Melnykov 2026). A C library, run through `src/kaci_run.py` of our fork of it (github.com/luispedro/lib-kaci, kept apart from this repository so it can be published and offered upstream on its own; its tests are there). The driver checks for the errors kaci's own wrapper ignores (reference structure, return codes, FASTA inputs, genomes without valid output, reported by name), names outputs as asked, and gives output identical to kaci's wrapper's. The fork and the k-mer reference are pinned in `tool_sources.tsv` (`kaci`, `kaci_ref`); to move to a newer fork commit, re-pin its GitHub archive. The library is built with the `kaci` environment's gcc into `generated/kaci/<version>/libkaci.so` on first use, and the driver runs in a subprocess with that environment's Python: the library keeps its state in globals, so one reference per process. Loading the published reference (k=11, 154 M k-mers) takes ~40 s and 15 GB (run one kaci process per machine), and a MAG then takes ~30 CPU s (Codetta: 6–12 CPU min per Mb), so genomes run in batches (`kaci.run_batch(v, [(genome_id, source), ...], kaci.MAX_QUERY_COUNT, kaci.TABLE, exclude)`, a Jug task; `kaci.run_genomes` without Jug), with `$KACI_THREADS` (default 8) threads sharing the reference; outputs go to `generated/kaci/<version>/<settings>/<genome>.json`, and a batch resumes from those already written. Queries use the paper's translation table, with stops read as placeholder amino acids (TAA A, TAG G, TGA S) so that k-mers span them and stops are scored; under the standard table TGA is never scored. Codon calls follow the paper (count > 3, probability > 0.9999), and the TGA call maps to a table as Codetta's does. An option (`exclude`; `kaci.CODETTA_EXCLUDE`, `--exclude codetta`) leaves out of the reference the families Codetta leaves out by default (its `resources/*_pfams.txt`: mitochondrial, mobile-element, viral, selenocysteine, pyrrolysine, bad), through the driver's `filter-ref`; the filtered copy (~8 GB) is built once under `generated/kaci/<version>/` and the exclusion is part of the output path. Without it, a mitochondrial contig in a bacterial bin can make kaci read TGA as W for the whole bin.

**Quick scoring** (`bench/quickscore.py`): runs any startle binary, such as a build in another worktree, with any arguments on the genomes, full and oracle mode, and prints the evaluator's main metrics per genome. Same evaluation code as the benchmark, but no Jug, no caching, no `impls.py` registration and single wall-clock times; it does not touch the benchmark's binary or Jug stores, so it can run alongside the benchmark. Use it to try a model variant before registering it; results for the record come from the benchmark.

**Metagenomic banks** (`bench/jug_bank.py`, graph in `bench/bank_graph.py`, tasks in `bench/bank_tasks.py`, stages in `bench/bank_build.py`): builds startle's model banks from GlobDB r232 (`bench/globdb.py`), in its own store `generated/bank.jugdata`, writing to `generated/bank_globdb_r232/`. Stages: select genomes, train one startle model each, verify every table-4 call with Codetta (at least 100 TGA columns), cluster (weighted PAM within domain and table) and pool with `startle bank build`. Every bank has a held-out twin without the GTDB families of the reference genomes (`bank.BENCHMARK_FAMILIES`): 23 genomes, 22 family names, as some have different names in GTDB and NCBI. Only held-out banks may be benchmarked. `$BANK_CONFIG` (JSON) overrides `k` and the output directory; the tasks need different resources (listed in `bench/bank_tasks.py`), so give each kind its own workers (`--name`). `bench/bank.py` is the first builder, on 1,120 SPIRE MAGs; its clustering code is still used. Banks are never committed here.

**Fragment benchmark** (`bench/fragments.py`): cuts the reference genomes into fixed-length contigs (0.5–200 kb) and evaluates `startle-oracle`, `startle-meta` / `startle-bank` / `startle-adapt`, `startle-self` and `pyrodigal-meta`, both against the reference (and the verified and silver starts) and against each caller's own calls on the whole genome ("Condition 1"), with throughput and bank-selection diagnostics.

**Jug invalidation.** Jug hashes task arguments, not code, so versions are passed in as explicit arguments:
- Each `Impl.version()` in `bench/impls.py`. Startle's version is a hash of its release binary, so rebuilding it invalidates startle's results. Conda packages use their package version.
- `reference.VERSION` and `evaluate.VERSION` are bumped by hand whenever those modules change.
- Pass versions explicitly: Jug ignores default argument values when hashing.
- `_run` refuses to run if an implementation's version changed after the graph was built.
- `bench/jug_timing.py` (own store, `generated/timing.jugdata`) passes absolute input paths through `timed_path` (not `graph._input`), so its tasks hash as they always have; it runs on one machine only.

**Measurement** (`bench/measure.py`): `Popen` plus `os.wait4` record wall time and user + system CPU time. Peak RSS (KiB) comes from GNU time (`time` in the pixi environment), which runs the command: our own `wait4` would count this Python process's memory at fork (a ~43 MB floor). Bump `measure.VERSION` when what is measured changes; the timing tasks take it as an argument (the run tasks do not, so Balrog is not rerun). Under contention, parallel runs inflate even CPU time by up to about 3×. Only the timing graph counts for speed: a single worker, 3 repeats, medians, on an otherwise idle machine (never alongside `pixi run bench`, quickscore or a cargo build).

**Implementation contract** (`bench/impls.py`):
- Each gene caller is a CLI that takes a FASTA file (possibly several contigs), a translation table and an output path, plus optionally `--stops` for oracle-stop mode.
- It writes GFF3 CDS features in 1-based inclusive coordinates that include the stop codon, with `partial` flags for genes running off contig edges.
- To add a caller, add an `Impl` to `IMPLS` and its name to `BENCHMARKED`.
- Startle variants are registered as `startle-<model>`, each passing its `--model` flag: two baselines (`startle-longest`, `startle-atg`) and a series of `startle-coding...` models, each adding one feature to the one before, for the ablation. The last, `-gen-stopfree`, is startle's default model.

**Evaluation** (`bench/reference.py`, `bench/evaluate.py`):
- Genes are identified by their 3′ key, `(seqid, strand, stop coordinate)`. On `+` that is the GFF `end`, on `−` the GFF `start`.
- Strand handling is where bugs happen. Unit-test evaluator changes on hand-made toy GFFs that cover both strands, contig edges and genes spanning the origin of a circular replicon.
- The reference annotation is used **only for 3′ ends; never evaluate starts against it**, because most annotation starts come from Prodigal or GeneMarkS-2 themselves. Starts are scored against the verified set and, separately, against the "silver" StartLink+ set (prefix `silver_`, never pooled with verified starts).
- The reference drops genes that no caller can be expected to predict (pseudogenes, partial or joined features, frameshifts, selenocysteine, non-clean ORFs) and counts each exclusion by reason.
- The evaluator also gives an error breakdown: misses and false positives are classified by what overlaps them by more than 60 bp, and wrong starts are split into too long and too short.

## The startle submodule

`startle/` is pinned to a startle commit, so each commit here records which startle it benchmarks.

The dependency runs one way only: this repository depends on startle, never the reverse. In the long run, almost all users will clone and use startle without caring about the benchmarks, so startle must stand alone. Startle's docs may link to this repository, for example to point to benchmark results. But startle's code, tests, build and CI must not need this repository, its paths (`bench/`, `data/`, `external/`, `generated/`) or its pixi environment. The benchmark talks to startle only through its command-line interface and GFF3 output. If the benchmark needs something from startle, add it to startle as a general feature, such as a CLI flag, and not as a benchmark-specific hook.

Submodule checkouts start on a detached HEAD. To change startle:
1. Inside `startle/`, `git switch main`, edit, commit and push.
2. Run the benchmark and report here.
3. `git add startle` and commit, with the results table in the commit message.

A new startle model: register it in `bench/impls.py` and `BENCHMARKED`, `pixi run bench` (only startle tasks rerun; to run it on MAGs, add it to `graph.MAG_MODELS`), `pixi run report`, then `pixi run time` (only the new or changed startle timing tasks run, in seconds). The report's text goes only to stdout; keep it as `generated/reports/report_startle-<commit>.txt` when it is a result to cite.

For tables the report does not print, read `generated/reports/metrics.tsv` (one row per `impl`, `genome_id` and `mode`; `start_acc`, `silver_start_acc`, `sens_3p`, `prec_3p`, …). Pool start accuracy over genomes as Σ `verified_start_correct` / Σ `verified_stop_found` (and the `silver_` columns likewise), not as a mean of rates.

## Gotchas

- Build startle only through `pixi run build` (pixi's rustc). A build with rustup's `cargo` gives a different binary, so a different startle version, and reruns every startle task; it can also be several times slower (rustc 1.98 vs 1.100). Cargo keeps both builds, so `pixi run build` restores the previous hash.
- The StartLink-exp annotations are old PTT-derived GFFs. They restart `id=` numbering on each replicon, so joined-feature detection must key on `(seqid, ID)`. Keying on the ID alone once excluded 887 *H. salinarum* genes.
- In the E. coli snapshot, every verified start equals the annotation's start. This is harmless, since annotation starts are never used.
- NCBI replaces an assembly's `_genomic.gff.gz` when it re-annotates the assembly, so the StartLink+ genomes' reference checksums can stop matching. `fetch` then fails; re-pin the checksum (coordinates are unchanged).
- Not every tool gives bit-identical output across runs and machines (checked 2026-12-21, rerun on the cluster vs the earlier local run): startle, Prodigal and pyrodigal do (identical GFFs and metrics); deeprok is deterministic on one machine but differs across CPUs (1–2% of genes; pooled metrics within 0.05 points); Balrog differs across machines on about half the genomes and even between local runs on some (hsal_r1, rden_och114, synech_6803; pooled sensitivity within 0.15 points); CheckM2 keeps tables, models and gene counts, but its completeness moves on <1% of MAGs (≤1.7 points). Compare such reruns by metrics, not by file.
- Balrog (run in its own pixi environment through `bench/balrog_run.py`):
  - It exits 0 when its PyTorch step fails and writes no output. Only the output check in `balrog_run.py` catches this.
  - `--temp ./x` is ignored; use `--temp=/abs/path`. It leaves empty MMseqs2 scratch directories in `/tmp/balrog_mmseqs_index` regardless.
  - `torch.hub` prompts for trust unless the hub directory already holds the repo, and importing `hubconf` writes `__pycache__` next to it.
  - bioconda's `balrog` package lacks its `mmseqs2` and `pytorch` dependencies, so `pixi.toml` lists them.
  - PyTorch 1.x needs `GLIBC_TUNABLES=glibc.rtld.execstack=2` on glibc ≥ 2.41.
- deeprok (its own pixi environment, called directly by `impls.py` through `env` to clear `PYTHONPATH`):
  - bioconda's `deeprok` package lacks its `pytorch` dependency, so `pixi.toml` lists it (CPU build, the versions of deeprok's `environment.yml`).
  - It has no translation-table option and assumes table 11, so it is not run on table-4 genomes.
  - It reports only complete genes (no partial genes at contig edges), and an input under 20 kb in all, or with < 100 confident first-pass genes, falls back to its `meta` mode (no start ranker).
  - It is trained on 666 GTDB r232 family representatives; some benchmark genomes or their relatives may be in its training data.

## Conventions

- Commit message prefixes: `ENH`, `DOC`, `BUG`, etc.
- StartLink-exp data has no licence: download it, never redistribute it.
