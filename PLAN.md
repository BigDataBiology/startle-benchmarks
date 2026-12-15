# Plan

*Written 2026-12-15.* This is the plan for the benchmark. The gene caller,
[startle](https://github.com/luispedro/startle), has its own `GOALS.md`,
`docs/design-notes.md` (modelling background) and `docs/roadmap.md`
(modelling phases).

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
| New gene caller | Rust (`startle`, a separate repository, included as a git submodule) |
| Environment | pixi (conda-forge + bioconda). Rust crates via cargo only |

Repository layout:

```
pixi.toml              # environment and tasks (build, fetch, bench, test, report)
startle/               # git submodule: the startle repository (Rust crate)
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

- `pixi run build`: `cargo build --release` in the `startle/` submodule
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

### Phases 2–6: the model

The modelling phases (trivial Rust baselines, α-only model with self-training,
first-order chain with soft β, broadening, advanced) are in startle's
`docs/roadmap.md`. Each ends with a results table from this benchmark. The
benchmark work each one needs:

- **Phase 2:** oracle-stop mode, i.e. a `mode` argument to `run_impl`
  (`paths.run_output` already takes one) and a stop-list file per genome,
  written to `generated/`, built from the verified set's stops. Register
  `startle-longest` and `startle-atg`.
- **Phase 3:** one implementation per feature added, for the ablation table.
- **Phase 4:** tables stratified by GC and initiation class.
- **Phase 5:** Datasets items 3–6 below.
- **Phase 6:** a calibration metric (reliability curve, Brier score) once
  startle outputs posteriors.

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

The candidate fast configurations, and the output they need (protein FASTA
with Prodigal-compatible headers, a Prodigal-compatible CLI), are in
startle's `docs/roadmap.md`. Each candidate is registered here as a
`startle-fast-*` implementation, and `--fast` becomes whichever candidates are
on the Pareto front (downstream discrepancy against total time).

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

Moved to startle's `docs/roadmap.md`. On the benchmark side, the cases that
are out of scope for the gene caller (selenocysteine/pyrrolysine readthrough,
programmed frameshifts, pseudogenes, partial and joined features) are
excluded from the reference sets and counted, so the exclusions stay visible.

## Open questions

- ~~Which paper supplement gives the most reliable EcoGene verified-start
  table?~~ and ~~the list of GeneMarkS-2 / StartLink verified genomes~~:
  resolved, see Datasets item 2 (StartLink-exp repository).
- Should the 3′ reference move from the StartLink-exp annotation snapshots to
  current RefSeq?
- Is GeneMarkS-2's licence compatible with including it in a published
  benchmark?
- Downstream: does each tool call the `prodigal` binary or pyrodigal, and
  in which mode? What does CheckM2 compute from `--genes` input when it has
  no nucleotide sequence (coding density needs the genome length)?
