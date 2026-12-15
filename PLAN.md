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
  genomes/<id>/        # genome.fna, reference.gff, verified.gff, silver.gff (+ .sha256 stamps)
  archives/            # zip archives that sources point into (`<url>.zip#<member>`)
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
3. **A diversity panel for 3′ accuracy and stress tests.** *Started
   2026-12-15:* the ORForise genomes (Dimonaco et al., Bioinformatics 2022;
   `github.com/NickJD/ORForise`, `Genomes/original_ensembl_data/`, pinned at
   commit 4ad0b0d; GPL-3.0), with Ensembl Bacteria release 46 annotations:
   *B. subtilis* BEST7003, *C. crescentus* CB15, *M. genitalium* G37
   (**translation table 4**: the table-4 genome for Phase 2), *P. fluorescens*
   and *S. aureus* 502A. ORForise's sixth genome, *E. coli* K-12, is left out
   because E. coli is already in. ORForise publishes results for 15 gene
   callers on these genomes, so our numbers can be set beside theirs. Still
   missing:
   - weak SD (*Synechocystis*);
   - high GC (*Streptomyces*);
   - **translation table 25** (an SR1 / Gracilibacteria genome, if a good
     assembly exists). No benchmark found yet.
4. **StartLink+ silver standard**, used stratified only and reported separately
   from the verified starts (role `silver` in `sources.tsv`, metrics prefixed
   `silver_`). StartLink-exp ships `results.zip` (same pinned commit) with
   StartLink and StartLink+ predictions for 436 RefSeq genomes in four clades
   (Actinobacteria, Archaea, Enterobacterales, FCB group); `fetch` reads single
   members out of it. *Started 2026-12-15* with one genome for each gap in the
   verified set: *Bacteroides fragilis* 638R (non-SD), *Corynebacterium
   glutamicum* R (high GC, leaderless genes) and *Sulfolobus acidocaldarius*
   DSM 639 (crenarchaeon, leaderless). Their sequences and annotations come
   from NCBI. The NCBI annotation file of an assembly is replaced when NCBI
   re-annotates it, so its checksum can stop matching; `fetch` then fails
   loudly, and the fix is to re-pin it. Coordinates are unaffected (same
   assembly version). There are no cyanobacteria in the set.
5. **More experimental start sets** (gold standard; each needs extracting from
   a paper supplement or reprocessing raw data):
   - **UniProt/Swiss-Prot** proteins with an experimentally determined
     initiator-Met cleavage (`ft_init_met_exp`): 1,779 bacterial and 216
     archaeal entries, including *B. subtilis* (110), *T. thermophilus* (53),
     *M. smegmatis* (51) and *Synechocystis* (46). This covers only proteins
     whose Met is removed, and each protein has to be matched by exact sequence
     to a genome of the same strain.
   - ***Deinococcus deserti*** N-terminomics (Baudet et al. 2010): 278 starts
     validated, 63 corrected; plus 137 corrections for *D. radiodurans* /
     *D. geothermalis* (de Groot et al. 2014).
   - **Proteogenomics of 46 bacteria and archaea** (Venter et al., PLoS One
     2011): 1,336 new start sites. These are tryptic peptides, so they only
     bound the start ("at or upstream of here"). Use them as a constraint: a
     predicted start downstream of an observed peptide is wrong.
   - **Mycobacteria** (Shell et al., PLoS Genet 2015): N-terminal mass
     spectrometry for *M. tuberculosis*, plus ribosome profiling and TSS
     mapping for *M. smegmatis*.
   - **Initiation-stalling ribosome profiling** (Phase 5: needs a read-processing
     pipeline; also maps internal starts): *E. coli* with three independent
     drugs (retapamulin, Meydan et al. 2019; Onc112, Weaver et al. 2019;
     tetracycline, Nakahigashi et al. 2016), whose consensus would give a much
     larger *E. coli* set and a check of EcoGene; *Salmonella* (Giess et al.
     2017, validated by N-terminal proteomics; Ribo-RET, Fijalkowski et al.
     2023); *Haloferax volcanii* with harringtonine (Gelsinger et al. 2020,
     PRJNA577942; 70% leaderless).
   - Gap: no experimental start set for Bacteroidetes (non-SD). StartLink+ is
     the stand-in.
6. **Gene-level sets for expressed genes and sORFs (3′ only).** RiboReport
   (Gelhausen et al. 2022; `github.com/RickGelhausen/RiboReport`): *E. coli*,
   *Listeria monocytogenes*, *P. aeruginosa* and *Salmonella*, with every
   annotated gene hand-labelled translated or not from Ribo-seq, plus the genes
   seen by mass spectrometry. *M. pneumoniae* (table 4; ProTInSeq, 2024) as a
   second table-4 genome with many small proteins, if its annotation can be
   downloaded.
7. **Stress sets:**
   - simulated metagenomic fragments (500 bp–5 kb, sampled from the panel);
   - codon-preserving shuffled genomes, for false positives.

Reference points from other papers on the same five verified genomes (2,841
genes): GeneLM (2025) reports Prodigal, GeneMark-HMM, Glimmer3 and three
deep-learning start predictors. Not used: ProTISA (2008), whose start sites
are mostly inferred by similarity to other genomes.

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
- The table-4 genome (*M. genitalium* G37) is in the benchmark. A table-11
  run on it should show fragmented genes, which is a cheap end-to-end check of table handling.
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

- Bring in the full verified-start set, the rest of the diversity panel and
  more StartLink+ genomes (Datasets items 3–6).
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

## Downstream benchmark and `--fast` mode

*Added 2026-12-15. Not scheduled yet. It can start any time after Phase 2,
because the Phase 2 ORF enumeration is already a candidate fast mode.*

### Motivation

Many tools run Prodigal only to get proteins for a homology search, and on
large inputs gene calling can be a large share of their runtime. SemiBin2 does
not use Prodigal by default: it uses `--orf-finder fast-naive`
(`SemiBin/naive_orffinder.py`). That finder takes, for every stop, the most
upstream ATG/GTG/TTG and keeps ORFs over 90 bp. It searches all six frames,
does no overlap resolution and keeps partial ORFs at contig edges. It produces
many false positives, but the marker-HMM search filters them out, and it is
much faster than `prodigal -p meta`.

The question for each tool: **if we replace Prodigal with a fast gene caller,
do the tool's results change, and how much end-to-end time do we save?**

### What a downstream tool needs from a gene caller

These needs differ from what the main benchmark scores:

- **3′ recall matters most.** A missed gene is a lost hit, and nothing later in
  the pipeline can recover it.
- **Starts mostly do not matter.** An N-terminal extension or a short
  truncation rarely changes a DIAMOND or HMM hit. The exceptions are tools that
  score coverage of the reference protein (RGI reports the percentage of the
  reference length covered).
- **False positives cost time**, because every one is an extra query. They can
  also add spurious hits, which is a bigger risk with permissive thresholds
  (RGI's Loose hits).
- **Some tools use the gene calls as features, not only as queries.** CheckM2
  feeds genome-level statistics into its models (coding density, CDS count,
  protein lengths; check the exact list). Extra ORFs move those features even
  when no ORF gets a hit. CheckM1 also chose between tables 11 and 4 by
  comparing coding density.

So a fast mode should aim for high recall with a tolerable false-positive
rate, not for start accuracy. The existing 3′ sensitivity and specificity give
a cheap proxy before any downstream tool is run.

### Tools

| Tool | What it does with the genes | How to give it our calls | What could break |
|---|---|---|---|
| CheckM2 | DIAMOND vs a KO-annotated UniRef100 subset, plus genome features → ML models | `--genes` (protein input) | features computed from the gene calls; check what it computes without the genome |
| GUNC | DIAMOND vs proGenomes/GTDB; per-gene taxonomy combined with contig membership → CSS | `--gene_calls` | gene→contig mapping comes from `<contig>_<n>` headers |
| RGI | DIAMOND/BLAST vs CARD; Perfect/Strict/Loose; protein variant models (SNPs) | `--input_type protein` | spurious Loose hits; truncations lower % length of reference |
| eggNOG-mapper | DIAMOND/MMseqs2 vs eggNOG, then orthology transfer | `--itype proteins` | spurious annotations; the search probably dominates runtime and false positives make it longer |

Other candidates: CheckM1 and the GTDB-Tk `identify` step. Both run Prodigal
and then HMMER on marker genes, which is closest to the SemiBin2 case.

Before running anything, check for each tool: whether it calls the `prodigal`
binary or pyrodigal, in which mode (`single` or `meta`), and how it handles
translation tables.

### Step 0: is gene calling the bottleneck?

Run each tool with its defaults and record the time spent calling genes and
the total time. If gene calling is 20% of the runtime, the best possible
speedup is 1.25×. The share depends on the input, so measure it on one isolate
genome, a batch of MAGs and a large metagenomic assembly. The ceiling decides
how much effort a tool deserves, not whether it is included: an end-to-end
speedup of 10% is worth having when it comes (nearly) for free, i.e. when the
downstream results do not change. Speedups are always measured against
pyrodigal (see below).

### Gene callers compared

- `pyrodigal` (single and meta), **the baseline** for both speed and
  downstream results. It is already faster than Prodigal and gives identical
  predictions (Phase 1), and some tools have switched to it, so a speedup over
  the Prodigal binary alone does not count.
- `prodigal`, for reference: it is what most tools run today.
- `semibin-naive`: SemiBin2's `fast-naive`, run as is.
- `startle-longest` (Phase 2) and the `startle --fast` variants below.
- Possibly other fast finders (orfipy, FragGeneScanRs), if available on
  bioconda.

### `startle --fast`

This is not a separate program. It is a configuration of the same pipeline
that skips the expensive steps. Candidates, fastest first:

1. **naive**: as SemiBin2, i.e. all six frames and no overlap resolution. This
   is the Phase 2 ORF enumeration without the greedy step.
2. **naive + overlap resolution**: the same as `startle-longest`.
3. **naive + a cheap coding filter**: a fixed, pre-trained codon or hexamer
   model, possibly binned by GC like Prodigal's meta models, with no
   self-training. Its main job is to drop shadow-frame ORFs.
4. **one round of self-training** instead of EM to convergence.

Each candidate is registered as a `startle-fast-*` implementation. `--fast`
becomes whichever candidates are on the Pareto front (downstream discrepancy
against total time), possibly as levels (`--fast=1..3`).

Output requirements this adds:

- **protein FASTA with Prodigal-compatible headers**
  (`>contig_N # start # end # strand # ...`), because several tools parse
  them;
- probably a **Prodigal-compatible CLI** (`-i -a -d -o -f -p -g -q`). Then a
  `prodigal` wrapper placed first on `PATH` lets us run tools unmodified, which
  also measures how the tool really behaves when used normally.

### Datasets

- **Isolate genomes:** the existing panel, plus pathogen genomes with
  well-characterised resistance genes for RGI.
- **Simulated MAGs with known quality**, made as in the CheckM2 paper:
  subsample complete genomes to set levels of completeness, add contigs from
  other genomes for contamination, and fragment into contigs. The true values
  are known, so CheckM2 and GUNC can be scored against truth.
- **Real MAGs and assemblies**, e.g. from a SemiBin2 run on a public dataset.
  There is no truth here, only comparison with the Prodigal-based output.
- **One large metagenomic assembly**, to test eggNOG-mapper and RGI at scale.

### Metrics

There are two references. The output with pyrodigal gene calls tells us
whether the results change; the truth, where we have it, tells us whether the change makes
them worse. A fast caller can beat Prodigal where Prodigal misses genes.

- **CheckM2:** change in completeness and contamination for each MAG, and the
  number of MAGs that change quality class (HQ ≥90/<5, MQ ≥50/<10). The class
  changes are the headline number.
- **GUNC:** pass/fail flips; change in CSS and in contamination portion.
- **RGI:** for each genome, the set of AROs at each criterion (Perfect, Strict
  and Loose kept separate), with gains and losses; variant-model calls
  separately.
- **eggNOG-mapper:** for each gene, matched by 3′ end, whether the OG, KO and
  COG assignments agree; Jaccard similarity of each genome's KO profile;
  annotations on ORFs with no Prodigal counterpart, split into spurious ones
  and genes Prodigal missed.
- **Time:** gene calling, downstream and total time, plus peak RSS, all with a
  fixed thread count.

The report has one plot per tool: total time against discrepancy, with one
point per gene caller.

### Infrastructure

- Each tool gets its own pixi environment (feature), because their
  dependencies conflict.
- Databases go in `external/dbs/<tool>/<version>/`. They are downloaded by an
  explicit fetch step, and their versions are pinned and passed into Jug tasks
  as arguments.
- The downstream tasks get a separate jugfile (`bench/jug_downstream.py`) with
  its own jugdir. These tasks take hours rather than seconds, and the
  databases are tens of GB.
- Gene-caller outputs come from the existing `run_impl` tasks, and the
  downstream runs reuse `measure.py`.
- Suggested order: CheckM2 and RGI first (small databases, and CheckM2 has the
  most interesting failure mode), then GUNC, then eggNOG-mapper (largest
  database, slowest).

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
| Protein FASTA with Prodigal-compatible headers | downstream | needed by CheckM2/GUNC/RGI/eggNOG-mapper |
| Prodigal-compatible CLI (drop-in on `PATH`) | downstream | lets tools run unmodified |

## Open questions

- ~~Which paper supplement gives the most reliable EcoGene verified-start
  table?~~ and ~~the list of GeneMarkS-2 / StartLink verified genomes~~:
  resolved, see Datasets item 2 (StartLink-exp repository).
- Should the 3′ reference move from the StartLink-exp annotation snapshots to
  current RefSeq?
- Is GeneMarkS-2's licence compatible with including it in a published
  benchmark?
- Output: GFF3 only, or also protein FASTA and per-gene score tables?
  The downstream benchmark needs protein FASTA with Prodigal-compatible
  headers; per-gene scores are still open.
- Downstream: does each tool call the `prodigal` binary or pyrodigal, and
  in which mode? What does CheckM2 compute from `--genes` input when it has
  no nucleotide sequence (coding density needs the genome length)?
