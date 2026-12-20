# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

The benchmark for **startle**, a microbial gene predictor (Rust), against Prodigal, pyrodigal, Balrog and deeprok. It measures start-site accuracy against experimentally verified starts, 3′ accuracy against reference annotations, and time and memory. `PLAN.md` is the benchmark plan: principles, datasets, phases and the planned downstream benchmark. Modelling work on startle itself happens in the `startle/` git submodule, which has its own docs (`GOALS.md`, `docs/roadmap.md`).

## Commands

Everything runs through pixi (linux-64; `PYTHONPATH` is set to the repository root, so `bench` imports as a package):

```bash
pixi install -e balrog   # Balrog's separate environment (PyTorch, MMseqs2)
pixi install -e deeprok  # deeprok's separate environment (PyTorch)
pixi run build           # cargo build --release in startle/
pixi run fetch           # download into external/ and verify checksums (python -m bench.datasets fetch [GENOME_ID ...] [--force])
pixi run python -m bench.datasets check   # re-verify downloads
pixi run bench           # jug execute on bench/jugfile.py; start it again in other terminals to add workers
pixi run status          # jug status
pixi run report          # print tables (stdout only); their data also go to generated/reports/*.tsv
pixi run time            # timing runs (bench/jug_timing.py): a SINGLE worker only
pixi run spire-select   # choose SPIRE MAGs: data/spire_selection.tsv (needs the metadata from `fetch`)
pixi run spire-fetch [--panel P] [--limit N] [--dry-run]   # download them (~16 GB; ~0.4 MAGs/s, so ~16 h for all; resumable)
pixi run python -m bench.spire check     # re-hash downloaded MAGs against data/spire_mag_checksums.tsv
pixi install -e checkm2  # CheckM2's environment (its database comes from `fetch`, pinned in tool_sources.tsv)
pixi install -e codetta  # Codetta's environment (Python, numpy 1.26, HMMER 3.3.2; Codetta and its Pfam profiles come from `fetch`)
pixi install -e kaci     # kaci's environment (C compiler, zlib; our fork of kaci and its k-mer reference come from `fetch`)
pixi run kaci [--threads N] [--outdir DIR] [--exclude codetta] GENOME.fna[.gz] ...   # kaci (genetic-code inference) on FASTA files; prints a summary per genome
pixi run kaci --source reference mgen_g37 hsal_r1   # ... or on genomes by ID (reference, spire, ena:<collection>), outputs in generated/kaci/
pixi run ena-list shdogs   # MAGs of an ENA study (bench/ena_mags.py; shdogs = Shanghai dog MAGs, PRJEB85799): data/shdogs_mags.tsv
pixi run ena-fetch shdogs [--from DIR] [--dry-run]   # download them (2.1 GB), or copy them from DIR when there; pins checksums
pixi run python -m bench.ena_mags check shdogs   # re-hash downloaded MAGs against data/shdogs_mag_checksums.tsv
pixi run ena-bench       # bench/jug_ena.py on the downloaded ENA MAGs: CheckM2 on Prodigal vs startle calls (one worker per machine)
pixi run ena-status      # its jug status
pixi run ena-report      # its tables (also in generated/reports/ena_<collection>_*.tsv)
pixi run spire-bench     # bench/jug_spire.py on the downloaded SPIRE MAGs: startle -g auto vs CheckM2's table; CheckM2 on Prodigal vs startle calls (pinned startle builds; no rebuild)
pixi run spire-status    # its jug status
pixi run spire-report    # its tables (also in generated/reports/spire_*.tsv)
pixi run quickscore BINARY [--model M] [--args '...'] [GENOME_ID ...]   # score any startle binary outside Jug (dev loop)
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
- `generated/` holds all benchmark output (Jug stores, gene calls, reports). Only the benchmark writes there, plus `bench/quickscore.py` in its own `generated/quickscore/`, and `pixi run bench` re-creates it. Run outputs go to `runs/<mode>/<impl>/<version>/<genome>.gff`, named from every task argument so that parallel workers never collide.
- `external/` and `generated/` can each be a symlink to another disk.
- Downloads are deliberately not Jug tasks. The jugfile reads inputs through `timed_path`, so a re-download invalidates downstream tasks.

**Task graph** (`bench/jugfile.py`, tasks in `bench/tasks.py`):
1. For each genome, `load_reference` builds the reference.
2. Each implementation in `impls.BENCHMARKED` that supports the genome's translation table is run, and `evaluate_run` scores the output.
   On genomes with a verified or silver set, `write_stop_list` writes the oracle-stop list (stops of all included reference genes plus the verified and silver ones; `reference.stop_list`), and each implementation with `oracle_stops=True` is also run on it (mode `oracle`). The report shows oracle runs in their own table: only start accuracy means anything there.
   Startle variants run as their own tasks (`run_startle`, `run_startle_oracle`, and `time_startle` for timing), and the other tools as `run_impl`, `run_impl_oracle` and `time_impl`. The jugfiles go through `tasks.run_task`, `tasks.run_oracle_task` and `tasks.time_task`, which pick the task. This lets startle results be redone without touching the slow tools (Balrog takes ~10 min per genome; deeprok, single-threaded, ~30 min): `pixi run jug invalidate --name 'run_startle*' --jugdir generated/bench.jugdata bench/jugfile.py`. Their evaluations and the summary follow as dependent tasks. Rebuilding the binary invalidates them anyway (its hash is the version); explicit invalidation is for anything else that changes their output.
3. The `impls.COMPARE` pairs (prodigal vs pyrodigal) go through `compare_runs` as a sanity check.
4. `summarize` collects everything, and `bench/report.py` reads the result.

**SPIRE MAGs** (`bench/jug_spire.py`, tasks in `bench/spire_tasks.py`, own jugdir `generated/spire.jugdata`): on the selected MAGs that are downloaded, in batches, (1) `startle -g auto` with two models, its choice and coding densities against CheckM2's table in SPIRE's metadata; (2) CheckM2 (its own environment) on its own Prodigal calls, and with `--genes` on startle's proteins, translated by `bench/codes.py` as Prodigal writes them, under the table CheckM2 chose in its Prodigal run, so only the gene calls differ. The MAGs of the lineage panels and those only in the scale panels (C, D, D_HQ: the best high-quality MAG of each of 10,000 species) are batched apart, the latter into `*_scale.tsv`, so downloading more scale-panel MAGs leaves the lineage batches and the Codetta selection in place. `bench/spire_report.py` reads `generated/spire/*.tsv`. A CheckM2 task uses `$CHECKM2_THREADS` (default 14) threads and DIAMOND's ~15 GB, and its temporary files go to `$TMPDIR` (the MAGs unpacked; on a cluster, node-local scratch); run one such worker per machine. The startle tasks can take several workers (`jug execute --target bench.spire_tasks.startle_auto ...`). A third part runs startle as a user would, `-g auto` with its best model, and CheckM2 on those proteins, with no dependency on the Prodigal batches; the report splits it by whether startle chose CheckM2's table. A fourth part runs Codetta (`bench/codetta.py`, through `bench/codetta_run.py` in its own environment; ~3–6 min per Mb on two hmmscan threads, so hours for the largest bins) as an independent check of the table, from the meaning of TGA in Pfam alignments: on the MAGs where startle and CheckM2 disagree, CheckM2's table-4 calls outside known lineages that startle keeps, UBA3375, deterministic controls of tables 11 (`near` panel), 4 and 25, and the benchmark genomes. Its MAG selection is a task on the CheckM2 results followed by a `barrier()`, so nothing else may sit before the barrier. Codetta refuses paths with characters outside `[A-Za-z0-9_./~-]`, hence `paths.codetta_*`; its resource directory under `generated/codetta/` links into `external/` with absolute paths and is rebuilt when they do not resolve (as after copying to another machine). In the Jug of this environment, `--target` is `--name` (exact names, `*` wildcards); use `--pattern '/regex/'` for regexes. A `--target` that matches nothing before the `barrier()` makes `jug execute` wait there forever.

**kaci** (`bench/kaci.py`): a fast alternative to Codetta for the table check, from amino-acid k-mers of Pfam families (Melnykov 2026). A C library, run through `src/kaci_run.py` of our fork of it (github.com/luispedro/lib-kaci, kept apart from this repository so it can be published and offered upstream on its own; its tests are there). The driver checks for the errors kaci's own wrapper ignores (reference structure, return codes, FASTA inputs, genomes without valid output, reported by name), names outputs as asked, and gives output identical to kaci's wrapper's. The fork and the k-mer reference are pinned in `tool_sources.tsv` (`kaci`, `kaci_ref`); to move to a newer fork commit, re-pin its GitHub archive. The library is built with the `kaci` environment's gcc into `generated/kaci/<version>/libkaci.so` on first use, and the driver runs in a subprocess with that environment's Python: the library keeps its state in globals, so one reference per process. Loading the published reference (k=11, 154 M k-mers) takes ~40 s and 15 GB (run one kaci process per machine), and a MAG then takes ~30 CPU s (Codetta: 6–12 CPU min per Mb), so genomes run in batches (`kaci.run_batch(v, [(genome_id, source), ...], kaci.MAX_QUERY_COUNT, kaci.TABLE)`, a Jug task; `kaci.run_genomes` without Jug), with `$KACI_THREADS` (default 8) threads sharing the reference; outputs go to `generated/kaci/<version>/<settings>/<genome>.json`, and a batch resumes from those already written. Queries use the paper's translation table, with stops read as placeholder amino acids (TAA A, TAG G, TGA S) so that k-mers span them and stops are scored; under the standard table TGA is never scored. Codon calls follow the paper (count > 3, probability > 0.9999), and the TGA call maps to a table as Codetta's does. An option (`exclude`; `kaci.CODETTA_EXCLUDE`, `--exclude codetta`) leaves out of the reference the families Codetta leaves out by default (its `resources/*_pfams.txt`: mitochondrial, mobile-element, viral, selenocysteine, pyrrolysine, bad), through the driver's `filter-ref`; the filtered copy (~8 GB) is built once under `generated/kaci/<version>/` and the exclusion is part of the output path. Without it, a mitochondrial contig in a bacterial bin can make kaci read TGA as W for the whole bin: so it called table 4 in 3 SPIRE MAGs where Codetta, right, called 11.

**ENA MAG collections** (`bench/jug_ena.py`, tasks in `bench/ena_tasks.py`, own jugdir `generated/ena.jugdata`): the CheckM2 comparison of the SPIRE graph (Prodigal; startle under CheckM2's table; startle `-g auto`), on each collection's downloaded MAGs, with the same task bodies (`spire_tasks.run_checkm2_*`). Genomes are named by MAG name (`mag`, e.g. SHD1_0000) and linked as `<name>.fa.gz` for CheckM2, which names genomes after their files. `bench/ena_report.py` reads `generated/ena/<collection>/checkm2.tsv`.

Each part of `bench/jug_spire.py` names the startle build it uses by version (the binary's hash), and runs it from a copy kept in `generated/startle-builds/startle-<version>` (`impls.keep_startle_build()` copies the current release build there; `impls.startle_build` checks the hash). So the graph can use several startle builds, and moving one part to a newer startle leaves the others' results in place. Builds are not bit-reproducible across machines: to run the graph elsewhere, copy `generated/startle-builds/` with it.

**Quick scoring** (`bench/quickscore.py`): runs any startle binary, such as a build in another worktree, with any arguments on the genomes, full and oracle mode, and prints the evaluator's main metrics per genome. Same evaluation code as the benchmark, but no Jug, no caching, no `impls.py` registration and single wall-clock times; it does not touch the benchmark's binary or Jug stores, so it can run alongside the benchmark. Use it to try a model variant before registering it; results for the record come from the benchmark.

**Jug invalidation.** Jug hashes task arguments, not code, so versions are passed in as explicit arguments:
- Each `Impl.version()` in `bench/impls.py`. Startle's version is a hash of its release binary, so rebuilding it invalidates startle's results. Conda packages use their package version.
- `reference.VERSION` and `evaluate.VERSION` are bumped by hand whenever those modules change.
- Pass versions explicitly: Jug ignores default argument values when hashing.
- `_run` refuses to run if an implementation's version changed after the graph was built.
- Keep `BENCHMARKED` in `impls.py`, not in the jugfile: `jug_timing.py` would otherwise import the whole benchmark graph.

**Measurement** (`bench/measure.py`): `Popen` plus `os.wait4` record wall time and user + system CPU time. Peak RSS (KiB) comes from GNU time (`time` in the pixi environment), which runs the command: our own `wait4` would count this Python process's memory at fork (a ~43 MB floor). Bump `measure.VERSION` when what is measured changes; the timing tasks take it as an argument (the run tasks do not, so Balrog is not rerun). Under contention, parallel runs inflate even CPU time by up to about 3×. Only the timing graph counts for speed: a single worker, 3 repeats, medians, on an otherwise idle machine (never alongside `pixi run bench`, quickscore or a cargo build).

**Implementation contract** (`bench/impls.py`):
- Each gene caller is a CLI that takes a FASTA file (possibly several contigs), a translation table and an output path, plus optionally `--stops` for oracle-stop mode.
- It writes GFF3 CDS features in 1-based inclusive coordinates that include the stop codon, with `partial` flags for genes running off contig edges.
- To add a caller, add an `Impl` to `IMPLS` and its name to `BENCHMARKED`.
- Startle variants are registered as `startle-<model>` (`startle-longest` and `startle-atg`, the Phase 2 baselines; `startle-coding`, `startle-coding-start`, `startle-coding-start-context`, `startle-coding-start-context-mix` and `startle-coding-start-context-mix-length`, Phase 3; `startle-coding-start-context-mix-length-beta`, `startle-coding-start-context-mix-length-beta-seed` and `startle-coding-start-context-mix-length-beta-seed-overlap`, Phase 4), each passing its `--model` flag.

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

A new startle model: register it in `bench/impls.py` and `BENCHMARKED`, `pixi run bench` (only startle tasks rerun), `pixi run report`, then `pixi run time` (only the new or changed startle timing tasks run, in seconds). The report's text goes only to stdout; keep it as `generated/reports/report_startle-<commit>.txt` when it is a result to cite.

For tables the report does not print, read `generated/reports/metrics.tsv` (one row per `impl`, `genome_id` and `mode`; `start_acc`, `silver_start_acc`, `sens_3p`, `prec_3p`, …). Pool start accuracy over genomes as Σ `verified_start_correct` / Σ `verified_stop_found` (and the `silver_` columns likewise), not as a mean of rates.

## Gotchas

- Build startle only through `pixi run build` (pixi's rustc). A build with rustup's `cargo` gives a different binary, so a different startle version, and reruns every startle task; it can also be several times slower (rustc 1.98 vs 1.100). Cargo keeps both builds, so `pixi run build` restores the previous hash.
- The StartLink-exp annotations are old PTT-derived GFFs. They restart `id=` numbering on each replicon, so joined-feature detection must key on `(seqid, ID)`. Keying on the ID alone once excluded 887 *H. salinarum* genes.
- In the E. coli snapshot, every verified start equals the annotation's start. This is harmless, since annotation starts are never used.
- NCBI replaces an assembly's `_genomic.gff.gz` when it re-annotates the assembly, so the StartLink+ genomes' reference checksums can stop matching. `fetch` then fails; re-pin the checksum (coordinates are unchanged).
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
