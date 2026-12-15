# Plan

*Written 2026-12-15. See `GOALS.md` for the aim and `design-notes.md` for the
modelling background.*

## Principles

1. **Benchmark first.** No modelling work before there is a reproducible way
   to score it against Prodigal on verified starts.
2. **Simplest thing first, then add one piece at a time.** Each step is
   compared with the previous one, so every bit of complexity has to earn its
   place.
3. **Separate start selection from gene calling** where possible: an
   "oracle-stop" task (stops given, choose starts) alongside full gene calling.
4. **Never evaluate starts against RefSeq.** Use RefSeq only for 3′ ends.

## Technology

| Part | Technology |
|---|---|
| Benchmarking framework | Python, Jug for job coordination |
| New gene caller | Rust (`startle`) |
| Environment | pixi (conda-forge + bioconda). Rust crates via cargo only |

Repository layout:

```
pixi.toml              # environment and tasks (build, fetch, bench, test, report)
startle/              # Rust crate (Cargo.toml, src/, tests/)
bench/                 # Python package
  paths.py             # the only place that knows where data lives
  jugfile.py           # task graph
  jug_timing.py        # timing runs (separate graph and jugdir; one worker)
  tasks.py             # Jug tasks
  impls.py             # registry of implementations (how to run, parse, version)
  datasets.py          # manifest handling and downloads (`pixi run fetch`)
  reference.py         # parse reference annotations and verified starts
  evaluate.py          # metrics
  measure.py           # run a subprocess, record wall/CPU time and peak RSS
  report.py            # aggregate results into tables
  tests/
data/                  # CURATED, in git, small
  manifest.tsv         # genomes: id, translation table, initiation class, ...
  sources.tsv          # for each genome file: URL (pinned) + SHA-256 + provenance
external/              # DOWNLOADED, gitignored; `pixi run fetch` re-creates it
  genomes/<id>/        # genome.fna, reference.gff, verified.gff (+ .sha256 stamps)
generated/             # PRODUCED by the benchmark, gitignored; `pixi run bench` re-creates it
  bench.jugdata/       # Jug store
  timing.jugdata/
  runs/<mode>/<impl>/<version>/<genome>.gff   # gene-caller outputs (+ .stderr)
  reports/             # TSV tables from `pixi run report`
```

Data rules:

- `data/` holds only what we curate by hand. Verified-start tables that can be
  downloaded are *not* copied there: they are pinned in `sources.tsv` (URL at
  a fixed commit + checksum) and downloaded to `external/`.
- `external/` is only ever read by the benchmark, never written. Downloading is
  an explicit step (`pixi run fetch`), not a Jug task; the jugfile wraps
  downloaded files in `timed_path`, so a re-download invalidates downstream
  tasks.
- `generated/` is only ever written by the benchmark. Deleting it loses nothing
  that cannot be recomputed.
- Either can be a symlink to another disk.

pixi dependencies to start with: `python`, `jug`, `pyrodigal`, `prodigal`,
`pandas`, `pytest`, `rust`. (`ncbi-datasets-cli` is not needed yet: downloads
are plain URLs pinned by checksum.) Rust crates to start with
(cargo): `clap`, `needletail` (FASTA/FASTQ, gz), `anyhow`.

pixi tasks:

- `pixi run build`: `cargo build --release` in `startle/`
- `pixi run fetch`: download into `external/` and verify checksums
  (`python -m bench.datasets check` re-verifies)
- `pixi run bench`: `jug execute bench/jugfile.py`; for N workers, run it in
  N terminals (or N background processes)
- `pixi run status`: `jug status`
- `pixi run time`: timing runs, single worker
- `pixi run report`: print tables and write them to `generated/reports/`
- `pixi run test`: `pytest bench/tests` and `cargo test`

## The implementation contract

Every gene caller under test is a command-line program that:

- **takes** a FASTA file (one genome, possibly several contigs), a translation
  table, and an output path. Optionally it also takes a stop list for
  oracle-stop mode;
- **writes** GFF3 with CDS features, 1-based inclusive coordinates **including
  the stop codon**, and `partial` flags for genes running off contig edges.

`bench/impls.py` holds one entry per implementation:

- `name`;
- `argv(genome, table, out, stops=None)`, which builds the command;
- `version()`: a string that changes whenever the implementation changes. For
  the Rust binary that is a hash of the binary. For conda packages it is the
  package version. It is passed into every Jug task as an argument, because Jug
  hashes arguments and not code, so rebuilding `startle` automatically
  invalidates its results. The same trick covers our own code: `reference.py`
  and `evaluate.py` each have a `VERSION` constant, passed explicitly to their
  tasks (Jug ignores default argument values); bump it when changing them;
- `supports`: oracle-stop mode, which translation tables, metagenomic mode.

Initial implementations:

| Name | What | Notes |
|---|---|---|
| `prodigal` | Prodigal binary, single mode | reference baseline |
| `pyrodigal` | pyrodigal CLI | should match `prodigal`; a sanity check |
| `startle-*` | Rust variants, selected by flag | one entry per model variant |
| `genemarks2` | GeneMarkS-2 | later; licence, manual install |
| `balrog` | Balrog 0.5.1 (bioconda) | own pixi env (PyTorch, MMseqs2); pinned models in `external/tools/`; run single-threaded via `bench/balrog_run.py`; tables 11 and 4 |

## Benchmark framework

### Measurement

`measure.py` runs each command with `subprocess.Popen` plus `os.wait4`, which
returns the child's `rusage`. It records wall time, user + system CPU time and
peak RSS (`ru_maxrss`, KiB on Linux). Exit status and stderr are kept.

Correctness runs execute in parallel. Timing runs are noisy under contention,
so they are a separate Jug target (`time_*`). They run with a single worker,
repeat 3×, and report the median. CPU time is reported alongside wall time
because it is less sensitive to load.

### Task graph (jugfile)

```
(pixi run fetch, outside Jug)        -> external/genomes/<id>/...
load_reference(genome, verified)     -> reference genes (stop key -> start, verified flag)
run_impl(impl, version, genome, tt)  -> GFF path + measurements
evaluate(prediction, reference)      -> metrics dict
aggregate(all metrics)               -> tables
```

- Output files are named from the task arguments (impl, version, genome), so
  parallel workers never collide.
- Downloaded inputs are wrapped in `timed_path` so re-downloading invalidates
  downstream tasks.
- Each genome-implementation pair is one task, which takes seconds to minutes:
  the right Jug granularity.

### Gene identity and coordinates

- A gene is keyed by its **3′ end**: `(seqid, strand, stop position)`. On `+`
  that is the GFF `end`, on `−` it is the GFF `start`. A start is then just the
  other coordinate.
- Strand conventions are where bugs happen. Unit-test the evaluator on
  hand-made toy GFFs that cover both strands, contig edges and genes spanning
  the origin of a circular replicon.
- Exclude from reference sets: pseudogenes, partial genes, genes with
  programmed frameshifts (e.g. `prfB`, `dnaX`), selenoprotein and
  pyrrolysine genes, and features with joined coordinates. Count them
  separately so the exclusions are visible.

### Metrics

Primary metrics:

- start accuracy on verified genes, conditional on the stop being predicted;
- 3′ sensitivity and specificity against RefSeq.

Secondary metrics:

- signed offset of wrong starts, in codons (upstream or downstream);
- number of predicted genes;
- wall time, CPU time, peak RSS.

Later: posterior calibration (reliability curve, Brier score), once
implementations output posteriors.

Every metric is reported per genome and stratified by GC content, initiation
class (SD / weak-SD / non-SD / leaderless) and translation table.

### Datasets, in order of arrival

1. **E. coli K-12 MG1655** with EcoGene-derived verified starts (769 genes).
2. **The GeneMarkS-2 / StartLink verified-start genomes.** *Done together with
   E. coli:* all five come from the StartLink experiments repository
   (`github.com/gatech-genemark/StartLink-exp`, `data/verified/`, pinned at
   commit 518b8f4), each as a self-consistent bundle of sequence, annotation
   and verified starts: E. coli (769), *M. tuberculosis* H37Rv (701),
   *R. denitrificans* OCh 114 (526), *H. salinarum* R1 (530), *N. pharaonis*
   (315). The repository has no licence, so the files are downloaded, never
   redistributed. The annotations are old snapshots (E. coli is the pre-2014
   NC_000913, PTT-derived); for the 3′ metrics, consider switching to current
   RefSeq once coordinates are checked against the verified sets.
3. **A diversity panel for 3′ accuracy and stress tests:**
   - high GC (*Streptomyces*, *M. tuberculosis* H37Rv GCF_000195955.2);
   - non-SD (*Bacteroides*);
   - weak SD (*Synechocystis*);
   - archaea (*Halobacterium*);
   - **translation table 4** (a *Mycoplasma* / *Spiroplasma* genome);
   - **translation table 25** (an SR1 / Gracilibacteria genome, if a good
     assembly exists).
4. **StartLink+ silver standard** for scale, used stratified only.
5. **Stress sets:**
   - simulated metagenomic fragments (500 bp–5 kb, sampled from the panel);
   - codon-preserving shuffled genomes, for false positives.

## Phases

Each phase ends with a results table compared against the previous phase.

### Phase 0: scaffolding — done 2026-12-15

- `pixi.toml` with dependencies and tasks.
- `cargo new --lib startle`, with a `src/bin/` CLI that reads FASTA and writes
  an empty GFF3.
- `.gitignore` for `data/genomes`, `*.jugdata` and `target/`.
- **Exit:** `pixi run build` and `pixi run test` pass on a clean checkout.

### Phase 1: benchmark MVP — done 2026-12-15

All five verified genomes are in, not only E. coli. Results: `prodigal` and
`pyrodigal` give identical predictions on all five genomes. Prodigal's start
accuracy on verified genes: E. coli 97.7%, *M. tuberculosis* 89.0%,
*R. denitrificans* 95.1%, *H. salinarum* 97.2%, *N. pharaonis* 98.4%.
`startle-stub` (no genes) runs through the same pipeline. Not yet done: a
timing run (`pixi run time`); stratified (rather than per-genome) tables, which
are only useful once there are more genomes.

Original plan:

- Manifest, download, reference parsing and verified-start loading for
  E. coli.
- `prodigal` and `pyrodigal` registered and run through Jug.
- Evaluator with unit tests on toy GFFs.
- `pixi run report` prints the metrics table.
- **Exit:** `prodigal` and `pyrodigal` agree with each other, and Prodigal's
  start accuracy on the EcoGene set is in the range reported in the literature
  (roughly 90%+). If it isn't, the evaluator is wrong.

### Phase 2: trivial Rust baselines

These set the floor that any real model has to beat.

- **ORF enumeration** in Rust, both strands, with the **translation table as
  data**: a stop set plus a start set with priors. Include tables 11, 4 and 25
  from the start, because this is cheap to design in now and painful to
  retrofit. Handle `N` runs, contig edges (partial ORFs) and circular
  replicons.
- **Baselines:**
  - `startle-longest`: for each stop, the most upstream start. Keep ORFs
    ≥ 90 bp, and resolve overlaps greedily by length.
  - `startle-atg`: as above, but take the most upstream ATG if any, else
    GTG/TTG.
- **Oracle-stop mode:** `--stops file`, so only the start choice is evaluated.
- Add the table-4 genome to the benchmark. A table-11 run on it should show
  fragmented genes, which is a cheap end-to-end check of table handling.
- **Exit:** baselines run on E. coli and the table-4 genome. Their numbers
  bracket the problem: how far "longest ORF" is from Prodigal.

### Phase 3: α-only model with self-training

Add features one at a time and benchmark each:

1. **Coding potential** for the start→stop stretch: codon or hexamer
   log-likelihood ratio against a background (e.g. a model of shuffled or
   non-coding sequence). Scored as an LLR, so weak ORFs fall below zero.
2. **Start-codon priors:** ATG/GTG/TTG frequencies, learned per genome.
3. **RBS:** first a fixed SD-motif scan with spacer-dependent scores, then a
   learned motif (Prodigal-style motif/spacer bins). Also a "no RBS" state for
   leaderless and non-SD genes.
4. **Hard EM (Viterbi training):** call genes, re-estimate α, repeat until
   stable.

Decoding:

- in oracle-stop mode, independent argmax per stop;
- in full mode, a weighted-interval DP with hard constraints only (β ∈ {0,
  −∞}). Per `design-notes.md` this is exact and has the same argmax as the
  original QUBO.

**Exit:** α-only results across the Phase 1–2 genomes, with an ablation showing
the contribution of each feature.

### Phase 4: first-order chain with soft β (the key experiment)

- A gene-level chain DP over (start, stop) candidates with a look-back window.
- Soft β:
  - intergenic distance by strand configuration;
  - small-overlap bonuses (1/4 bp coupling);
  - overlap penalties.
  Start with hand-set values that mimic Prodigal's `intergenic_mod`, then
  learn them in the EM loop.
- The rightmost-coverage feasibility check for "f r r"-type configurations
  (see `design-notes.md`), or at least a counter of violations.
- **Experiment:** (a) α-only vs (b) α + β vs (c) Prodigal, stratified by GC and
  initiation class.
- **Exit:**
  - If (a) ≈ (b), stop investing in β and go to α features (Phase 5).
  - If (b) > (a), keep β and consider second-order terms.

### Phase 5: broaden

- Bring in the full verified-start set, the diversity panel and StartLink+.
- **Translation tables in earnest:**
  - test 4 and 25 against references;
  - decide on **automatic table detection**, e.g. decode under 11 and 4 and
    compare coding density and gene-length distributions. Check what Prodigal
    does here (`main.c`) before designing our own;
  - check whether recoded phages (TAG/TGA reassigned, e.g. crAss-like phages)
    need to be supported.
- Non-canonical starts (CTG, ATT, ATC) as low-prior candidates. Measure
  whether they help or only add false starts.
- High-GC and non-SD genomes: this is where design-notes expects the remaining
  errors, so improve α here (better RBS models, leaderless state, upstream
  features).
- Metagenomic fragments: decide between Prodigal-style pre-trained model bins
  and training on pooled contigs.

### Phase 6: advanced

- Forward–backward posteriors per start, with a calibration metric.
- Soft EM, or CRF training on verified starts. Hold out whole genomes, ideally
  whole phyla.
- Second-order terms, if Phase 4 shows they could pay off.
- Performance work: memory layout, parallelism across contigs (rayon), and
  speed/memory comparison with Prodigal on large genomes and metagenomes.
- Python bindings (PyO3/maturin) if useful for the benchmark or for users.

## Complexity to handle, and when

| Issue | Phase | Notes |
|---|---|---|
| Translation tables 11 / 4 / 25 (stop and start sets as data) | 2 | design in from the start |
| Automatic table detection | 5 | compare with Prodigal's behaviour |
| Recoded phages | 5 | decide whether in scope |
| Selenocysteine / pyrrolysine readthrough | — | out of scope; excluded from references, counted |
| Programmed frameshifts, pseudogenes | — | out of scope; excluded from references |
| Circular replicons, genes spanning the origin | 2 | |
| Contig edges and partial genes | 2 | GFF `partial` attribute; needed for metagenomes |
| Ambiguous bases / N runs | 2 | no ORF may span a long N run |
| Multi-contig drafts: pooled training | 3 | |
| Minimum gene length; short genes | 2–3 | 90 bp to start; revisit for sORFs |
| Non-canonical start codons | 5 | |
| Leaderless / non-SD initiation | 3, 5 | "no RBS" state in α |
| rRNA/tRNA regions producing false ORFs | 5 | measure first; masking is optional |
| Metagenomic mode (no per-genome training) | 5 | |
| Posteriors / confidence output | 6 | |

## Open questions

- ~~Which paper supplement gives the most reliable EcoGene verified-start
  table?~~ and ~~the list of GeneMarkS-2 / StartLink verified genomes~~:
  resolved, see Datasets item 2 (StartLink-exp repository).
- Should the 3′ reference move from the StartLink-exp annotation snapshots to
  current RefSeq?
- Is GeneMarkS-2's licence compatible with including it in a published
  benchmark?
- Output: GFF3 only, or also protein FASTA and per-gene score tables?
