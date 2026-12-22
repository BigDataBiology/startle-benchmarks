# Plan

*Written 2026-12-15.* This is the plan for the benchmark. The gene caller,
[startle](https://github.com/BigDataBiology/startle), has its own `GOALS.md`,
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

How the code is organised (repository layout, data rules, Jug invalidation,
the implementation contract, gene coordinates, measurement) is described in
`CLAUDE.md`.

## Implementations

Each gene caller is an entry in `bench/impls.py`.

Initial implementations:

| Name | What | Notes |
|---|---|---|
| `prodigal` | Prodigal binary, single mode | reference baseline |
| `pyrodigal` | pyrodigal CLI | should match `prodigal`; a sanity check |
| `startle-*` | Rust variants, selected by flag | one entry per model variant |
| `genemarks2` | GeneMarkS-2 | later; licence, manual install |
| `balrog` | Balrog 0.5.1 (bioconda) | own pixi env (PyTorch, MMseqs2); pinned models in `external/tools/`; run single-threaded via `bench/balrog_run.py`; tables 11 and 4 |
| `deeprok` | deeprok 0.1.3 (bioconda; Xu, Li & Shaw, bioRxiv [10.64898/2026.11.21.768321](https://doi.org/10.64898/2026.11.21.768321)) | own pixi env (PyTorch CPU); weights ship in the package; `single` mode, CPU, one thread; table 11 only; trained on 666 GTDB family representatives, so possible overlap with benchmark genomes |

- Balrog's low start accuracy (71–81% on the verified genomes, against
  Prodigal's 89–98%; mostly too-long starts) is Balrog's own, not version
  drift: on *N. pharaonis*, PyTorch 1.13.1 / NumPy 1.26.4 and PyTorch 2.15 /
  NumPy 2.3 give identical output.
- deeprok's paper reports 21–41% fewer start errors than Prodigal and
  GeneMarkS-2 on 2,925 verified starts, likely largely the same five
  StartLink-exp genomes as ours (2,841 genes).

## Benchmark framework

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
   callers on these genomes, so our numbers can be set beside theirs.
   *Added 2026-12-17:* *Campylobacter jejuni* NCTC 11168 (low GC ~31%;
   Froschauer et al., *Nat. Commun.* 2025, `10.1038/s41467-025-58329-w`;
   RIBOBASE CampyBrowse Ribo-seq curated annotation).
   Weak SD (*Synechocystis*) is now covered by a verified-start genome (item 5),
   and very high GC (>70% Actinobacteria) by *Thermobispora bispora* (72.4% GC,
   item 4). Still missing:
   - **translation table 25** (an SR1 / Gracilibacteria genome, if a good
     assembly exists). No benchmark found yet. SPIRE's table-25 MAGs serve
     for table detection (below), but have no reference annotation.
4. **StartLink+ silver standard**, used stratified only and reported separately
   from the verified starts (role `silver` in `sources.tsv`, metrics prefixed
   `silver_`). StartLink-exp ships `results.zip` (same pinned commit) with
   StartLink and StartLink+ predictions for 436 RefSeq genomes in four clades
   (Actinobacteria, Archaea, Enterobacterales, FCB group); `fetch` reads single
   members out of it. *Started 2026-12-15* with three genomes (`bfra_638r`,
   `cglu_r`, `saci_dsm639`); *expanded 2026-12-17* to **11 complete genomes**
   across all four clades (~17,800 silver starts):
   - **FCB / non-SD (4):** *Bacteroides fragilis* 638R (43% GC),
     *Porphyromonas gingivalis* W83 (48% GC), *Gramella forsetii* KT0803
     (37% GC), *Flavobacterium psychrophilum* FPG3 (33% GC);
   - **Archaea (4):** *Sulfolobus acidocaldarius* DSM 639 (36% GC, leaderless),
     *Aeropyrum camini* SY1 (57% GC, crenarchaeon with ~41% TTG starts),
     *Pyrococcus abyssi* GE5 (45% GC, Thermococcales, SD),
     *Methanocella paludicola* SANAE (55% GC, methanogen, SD+leaderless);
   - **Actinobacteria (2):** *Corynebacterium glutamicum* R (54% GC),
     *Thermobispora bispora* DSM 43833 (72.4% GC, Streptosporangiales);
   - **Enterobacterales (1):** *Buchnera aphidicola* JF99 (26.3% GC,
     ultra-low-GC endosymbiont).
   Their sequences and annotations come from NCBI. The NCBI annotation file of
   an assembly is replaced when NCBI re-annotates it, so its checksum can stop
   matching; `fetch` then fails loudly, and the fix is to re-pin it.
   Coordinates are unaffected (same assembly version). There are no
   cyanobacteria in the set.
5. **More experimental start sets** (gold standard; each needs extracting from
   a paper supplement or reprocessing raw data):
   - ***Synechocystis* sp. PCC 6803** (*added 2026-12-17*, fills the weak-SD
     cyanobacterium gap): Hadjeras, Ahrens, Hess et al. (*Nat. Commun.* Nov
     2026, `10.1038/s41467-026-79174-5`, CC-BY), TIS/TTS-Ribo-seq and
     proteogenomics. Supplementary Data 1 (`Table S2`) marks 1,188 genes with
     MS-confirmed non-tryptic N-terminal peptides (excluding preceding K/R
     cleavage), yielding **1,182 clean verified starts** (including 81 start
     corrections relative to Kazusa), extracted deterministically at fetch time
     via `#extract=synech_6803_nterm` (`bench/extractors.py`); genome and
     RefSeq snapshot pinned from RIBOBASE (`synechocystisbrowsepublic`).
   - **TRAINSPOTTER (*E. coli*)** (Van Damme lab, *Nucleic Acids Res.* 2026,
     `10.1093/nar/gkag587`): deformylation-assisted N-terminomics (fMet-COFRADIC)
     profiling >1,000 nascent formylated N-termini — an orthogonal biochemical
     check on both EcoGene and Ribo-RET. (Supplement currently behind publisher
     / PMC web gates; add if mirrored on an open archive.)
   - **UniProt/Swiss-Prot** proteins with an experimentally determined
     initiator-Met cleavage (`ft_init_met_exp`): 1,779 bacterial and 216
     archaeal entries, including *B. subtilis* (107), *M. smegmatis* (51),
     *T. thermophilus* (46), *Synechocystis* (45) and *Haloarcula marismortui*
     (42). Covers only proteins whose Met is removed, and each protein has to be
     matched by exact sequence to a genome of the same strain; live UniProt REST
     queries drift between releases, so pin a versioned release snapshot.
   - ***Aeropyrum pernix* K1** N-terminal proteomics (Yamazaki et al., *MCP*
     2006): hyperthermophilic crenarchaeon with predominant TTG starts (used in
     Prodigal 2010 and GeneMarkS-2; absent from StartLink-exp).
   - ***Deinococcus deserti*** N-terminomics (Baudet et al., *MCP* 2010): 278
     starts validated, 63 corrected; plus 137 corrections for *D. radiodurans* /
     *D. geothermalis* (de Groot et al. 2014).
   - ***Mycobacterium smegmatis*** TMPP N-terminomics (Gallien et al., *Genome
     Res.* 2009: 443 N-termini, 19% start-correction rate) and Shell et al.
     (*PLoS Genet.* 2015: *M. tuberculosis* N-terminal MS, *M. smegmatis*
     Ribo-seq + TSS).
   - ***Listeria monocytogenes*** COFRADIC N-terminomics (Impens et al., *Nat.
     Microbiol.* 2017) and ***Haloferax volcanii*** ArcPP (Schulze et al., *Nat.
     Commun.* 2020: aggregated MS covering >75% of the proteome with N-terminal
     acetylation/processing).
   - **Proteogenomics of 46 bacteria and archaea** (Venter et al., *PLoS One*
     2011): 1,336 new start sites. These are tryptic peptides, so they only
     bound the start ("at or upstream of here"). Use them as a constraint: a
     predicted start downstream of an observed peptide is wrong.
   - **Initiation-stalling ribosome profiling** (Phase 5: needs a read-processing
     pipeline; also maps internal starts): *E. coli* with three independent
     drugs (retapamulin, Meydan et al. 2019; Onc112, Weaver et al. 2019;
     tetracycline, Nakahigashi et al. 2016), whose consensus would give a much
     larger *E. coli* set and a check of EcoGene; *Salmonella* (Giess et al.
     2017, validated by N-terminal proteomics; Ribo-RET, Fijalkowski et al. 2023,
     *mBio* 2024); *M. tuberculosis* Ribo-RET (Smith, Wade, Shell et al.,
     *eLife* 2022, `10.7554/eLife.73980`; `elife-73980-supp1-v3.xlsx` on eLife
     CDN); *S. aureus* Ribo-RET (Kohl, Marzi et al., *Nat. Commun.* 2026,
     `10.1038/s41467-026-69079-8`; supplement lists novel sORFs only, full TIS
     needs raw reads); *C. jejuni* TIS(Ret)/TIS(Onc) (Froschauer et al., *Nat.
     Commun.* 2025, GEO GSE208756); *Haloferax volcanii* with harringtonine
     (Gelsinger et al. 2020, PRJNA577942; 70% leaderless).
   - **Aggregators:** **RIBOBASE** (`bioinf.uni-freiburg.de/~ribobase/`, DFG SPP
     2002: *Synechocystis*, *C. jejuni*, *Salmonella*, *S. meliloti*, *E. coli*,
     *M. tuberculosis*, *H. volcanii*, *M. mazei*) and **RiboMicrobe** (38
     prokaryotic species with standardized Ribo-seq + RNA-seq + MS).
   - **Gap:** still no experimental TIS-Ribo-seq or large N-terminomics start
     set for Bacteroidota (non-SD; *Flavobacterium johnsoniae* Baez et al. 2019
     and *Bacteroides thetaiotaomicron* Sberro et al. 2019 have elongating
     Ribo-seq only). Four StartLink+ FCB genomes (item 4) and the population
     "bronze" constraints below are the stand-ins.
6. **Gene-level sets for expressed genes and sORFs (3′ recall only).** RiboReport
   (Gelhausen et al. 2022; `github.com/RickGelhausen/RiboReport`): *E. coli*,
   *Listeria monocytogenes*, *P. aeruginosa* and *Salmonella*, with every
   annotated gene hand-labelled `expr=+` or `expr=-` from Ribo-seq (plus MS
   GFFs); score sensitivity on `expr=+` rather than precision (unexpressed
   genes in one condition are not false positives). *Sinorhizobium meliloti*
   (Hadjeras et al., *microLife* 2023, RIBOBASE) and *M. pneumoniae* (table 4;
   ProTInSeq, 2024) as additional small-protein / table-4 sets.
7. **Stress sets:**
   - simulated metagenomic fragments (500 bp–5 kb, sampled from the panel);
   - codon-preserving shuffled genomes, for false positives.

Reference points from other papers on the same five verified genomes (2,841
genes): GeneLM (2025) reports Prodigal, GeneMark-HMM, Glimmer3 and three
deep-learning start predictors. Not used: ProTISA (2008), whose start sites
are mostly inferred by similarity to other genomes.

## Phases

Each phase ends with a results table compared against the previous phase.

### Phases 0 and 1: scaffolding and benchmark MVP — done 2026-12-15

The pixi environment, downloads, reference parsing, the evaluator (unit-tested
on toy GFFs), the Jug graph and the report, on all five verified genomes. The
exit check passed: `prodigal` and `pyrodigal` give identical predictions, and
Prodigal's start accuracy on the verified genes is in the range the
literature reports: E. coli 97.7%, *M. tuberculosis* 89.0%,
*R. denitrificans* 95.1%, *H. salinarum* 97.2%, *N. pharaonis* 98.4%.

### Phases 2–6: the model

The modelling phases (trivial Rust baselines, α-only model with self-training,
first-order chain with soft β, broadening, advanced) are in startle's
`docs/roadmap.md`. Each ends with a results table from this benchmark. The
benchmark work each one needs:

- **Phase 2 (done):** register `startle-longest` and `startle-atg`, and
  oracle-stop mode: `run_impl_oracle` gets a stop-list file per genome
  (`write_stop_list`, in `generated/stops/`). The list holds the stops of all
  included reference genes plus the verified and silver ones, not only the
  verified ones, so that a self-training model sees every real gene; only the
  verified and silver starts are scored. Oracle mode runs only on genomes
  with a verified or silver set, for implementations with `oracle_stops`.
- **Phase 3:** one implementation per feature added, for the ablation table
  (so far `startle-coding`, `startle-coding-start`,
  `startle-coding-start-context` and `startle-coding-start-context-mix`;
  `-mix-length` is still to be registered).
- **Phase 4:** tables stratified by GC and initiation class. *The report
  has them since 2026-12-15:* full-mode metrics pooled (summed counts, not
  mean rates) by GC bin (<40%, 40–55%, ≥55%; `report.GC_BIN_EDGES`),
  initiation class and translation table, one row per stratum and
  implementation; verified and silver starts pool only over genomes that have
  the set.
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
  feeds statistics of the gene calls into its models (from `--genes` input:
  CDS count, total protein length and amino-acid composition; see the first
  results below). Extra ORFs move those features even
  when no ORF gets a hit. CheckM1 also chose between tables 11 and 4 by
  comparing coding density.

So a fast mode should aim for high recall with a tolerable false-positive
rate, not for start accuracy. The existing 3′ sensitivity and specificity give
a cheap proxy before any downstream tool is run.

### Tools

| Tool | What it does with the genes | How to give it our calls | What could break |
|---|---|---|---|
| CheckM2 | DIAMOND vs a KO-annotated UniRef100 subset, plus genome features → ML models | `--genes` (protein input) | features computed from the gene calls (CDS count, protein length, amino-acid composition) |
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
- `startle --fast` (fast-optimistic) → GOODORFS, *idea added 2026-12-21*:
  GOODORFS (McNair et al. 2021, *Microorganisms* 9:129;
  github.com/deprekate/goodorfs) keeps the coding ORFs by clustering their
  amino-acid entropy profiles (plus stop-codon frequencies and length),
  with no training, and was tested only on phages. Its own ORF enumeration
  takes the most upstream start of each stop, so feeding it the
  fast-optimistic calls instead (high 3′ recall, starts long rather than
  short) makes startle the candidate generator and the entropy clustering
  the filter of false positives. Compare it with GOODORFS alone and with
  `startle --fast` alone, on the main benchmark's 3′ metrics as well as
  downstream; the same features as a term inside startle are a separate
  idea in startle's `docs/roadmap.md`.

### First results: CheckM2 on SPIRE MAGs (2026-12-18)

The 3,754 SPIRE MAGs of the table-detection sets (see "Translation-table
detection on MAGs" below; CheckM2 1.1.0, database v3; `bench/jug_spire.py`,
run on an HPC cluster). Baseline: CheckM2 on its own Prodigal calls. It matches SPIRE's
published estimates (median difference 0) and picks SPIRE's table for all
MAGs. Against it, CheckM2 `--genes` on startle's proteins:

| startle                                   | genes vs Prodigal | Δ completeness (median / mean) | \|Δ\| > 10 | Δ contamination (median) | tier changes |
|-------------------------------------------|-------------------|--------------------------------|-----------|--------------------------|--------------|
| longest, CheckM2's table (8f813e4)         | 1.40×             | −2.6 / −5.1                    | 14.7%     | +0.05                    | 795 (764 down) |
| -mix-length, `-g auto` (112567c)           | 1.00×             | 0.0 / −0.0                     | 1.2%      | 0.00                     | 112          |
| ... where startle picks CheckM2's table (3,679) | 1.00×        | 0.00 / −0.01 (r = 0.996)       | 0.4%      | 0.00                     | 78           |
| ... where it does not (75; CheckM2 4 → startle 11) | 2.08×     | +0.25 / −0.66                  | 41%       | +1.27                    |              |

- With a real gene model, CheckM2 does not notice the change of gene
  caller. Its estimates move only where the table differs: 72 of the 75 are
  CheckM2's table-4 calls outside known lineages, including 15
  Proteobacteria, which use table 11. There, CheckM2's estimates swing both
  ways (17 MAGs gain more than 10 points, 14 lose more than 10).
- `longest` over-calls genes and shifts the features CheckM2 takes from
  proteins. Completeness drops, most on table-25 lineages (median −5.1),
  and 588 of 1,509 high-quality MAGs drop a tier. Its few large gains are
  artefacts on the suspect table-4 MAGs (to 100% completeness, with
  contamination up to 16–31%).
- CheckM2 picks between two models, a general gradient boost and a
  specific neural network, from the input features. Gene calls that move
  the features flip that choice for some MAGs (10% with `longest`, 2.7%
  with the full model), and those MAGs change most.
- What CheckM2 takes from `--genes` input: CDS count, total protein length
  and amino-acid composition, plus the KO annotations. It reports no
  coding density, contig statistics or gene count then.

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
- Databases are pinned in `data/tool_sources.tsv` and downloaded by `fetch`
  into `external/tools/<tool>/` (so far CheckM2's DIAMOND database); their
  versions are passed into Jug tasks as arguments.
- Downstream tasks are part of the one task graph (`bench/graph.py`, since
  2026-12-20): the tools' runs (CheckM2 on Prodigal calls, Codetta, kaci) in
  its tools part, run once (on a cluster, each kind with its own workers),
  and startle's in its startle part, which depends on them through Jug.
- Gene-caller outputs come from the existing `run_impl` tasks, and the
  downstream runs reuse `measure.py`.
- Order: CheckM2 first (done on SPIRE MAGs, above), then RGI, GUNC and
  eggNOG-mapper (largest database, slowest).

## Population benchmarks (many genomes of one species)

*Added 2026-12-16. Not scheduled yet.*

### Idea

One genome gives little evidence about any single start, but hundreds or
thousands of genomes of the same species do. The evidence has to come from
the sequences, not from their annotations. A consensus of annotations across
1,000 genomes is mostly a consensus of Prodigal and PGAP calls, so it would
score agreement with Prodigal, not correctness (the same reason as Principle 4).

### Benchmarks

1. **Consistency (no truth needed).** Run each caller on every genome, group
   orthologs and check that the predicted starts and stops fall on the same
   alignment column.
   - Strongest form: orthologs whose gene plus ±200 bp is identical between
     two strains. A caller should give identical calls on identical local
     sequence, so any difference is an error by construction, and it can only
     come from genome-wide self-training. This measures how stable training is.
   - A caller that is wrong in the same way every time scores perfectly here.
     Consistency measures noise, not bias, so it is always reported next to
     verified-start accuracy, never alone.
   - It matters downstream: inconsistent starts split orthologs into separate
     clusters in pangenome tools (Panaroo, Roary).
   - Runs in full and oracle-stop mode.
2. **Population-genetic start evidence ("bronze" set).** For competing starts
   on the same stop, ask whether the extension region between them is coding,
   using within-species variation:
   - frameshifting indels (length not a multiple of 3) in the extension while
     the gene body stays intact, or in-frame stops in the extension in some
     strains: the extension is not coding;
   - start-codon loss: the candidate start mutates to a non-start codon in
     some strains while the gene stays intact;
   - codon-position structure of SNPs: in coding sequence, SNPs pile up at
     third positions and pN/pS < 1; in UTRs they are spread evenly.

   Most of this evidence is one-sided ("the start is downstream of here"), so
   it is scored as constraints, like the Venter et al. peptides in Datasets
   item 5: a predicted start upstream of a constraint is wrong.
   **Calibrate on gold first**: measure how often the bronze constraints
   contradict the verified *E. coli* starts. That gives the method's own error
   rate. Bronze is reported separately, never pooled with verified or silver
   starts.
3. **False positives from selection.** Take predicted ORFs that are not in
   the reference, especially short ones, and check whether they look selected
   across strains (pN/pS < 1, no frameshifts or premature stops). A spurious
   "shadow" ORF inside a real gene shows that gene's codon periodicity shifted
   by one or two positions. This gives a specificity metric that does not
   depend on RefSeq being complete (cf. Sberro et al. 2019, RNAcode over
   metagenomes for small proteins).
4. **Cross-species conservation** is already covered by the StartLink+ silver
   set (genus and family distance). Within-species data complements it:
   alignment is trivial and unambiguous, but divergence is low.

### Biases

- **Too rare:** accessory genes present in only a few genomes give little
  signal.
- **Too conserved:** core genes under very strong conservation have almost no
  SNPs, so benchmark 2 says little about them either. Coverage is best for
  moderately diverse genes.
- **Mitigation:** stratify every metric by gene frequency in the pangenome
  and by divergence, and report coverage per stratum, not only accuracy (as
  the reference already counts its exclusions).
- **Bias across species:** the well-sampled species are mostly mid-GC,
  SD-using pathogens, and *M. tuberculosis* is too clonal to give much signal.
  GTDB species clusters with ≥100 genomes, MAGs included, would help reach
  environmental taxa.

### Datasets

- **E. coli first:** the E. coli set of scale panel A (below). Anchor
  the orthologs of the 769 verified genes by their 3′ end, compute benchmarks
  1 and 2, and calibrate the bronze constraints against EcoGene (and the
  Ribo-seq consensus, once it exists).
- **Then *B. fragilis*** (non-SD), if the bronze constraints agree with
  EcoGene at roughly ≥98%. This fills the non-SD gap, where there is no
  experimental start set and StartLink+ is the only stand-in. Other
  well-sampled candidates: *Klebsiella*, *P. aeruginosa*, *Campylobacter*,
  *Streptococcus*.
- The genome lists are too long for `sources.tsv`. They are pinned like the
  scale panels (below).

### Related work

None of these are benchmarks; they correct or harmonise annotations.

- **ggCaller** (Horsfield et al., Genome Research 2023) calls genes on a
  population-wide de Bruijn graph and chooses starts partly by how often a
  start is chosen across the population, on top of Balrog's start score.
  It should be benchmarked as a caller, but it wins benchmark 1 almost by
  construction, which is one more reason benchmark 1 never stands alone.
- **ORFcor** (Klassen & Currie, PLoS ONE 2013) corrects starts and stops to
  the consensus of at least 5 orthologs at ≥90% identity, and reports
  inconsistencies in 53% of ortholog sets across five *Burkholderia* genomes.
  It votes over annotations, which is the circularity avoided here.
- **PEPPAN** (Zhou et al., Genome Research 2020) and **Panaroo**
  (Tonkin-Hill et al. 2020) produce consistent pangenome annotation and
  repair fragmented or missed genes.
- **GenePRIMP** (Pati et al., Nature Methods 2010) flags genes that are too
  long or too short compared with their homologs.
- No benchmark found (quick search) that uses within-species polymorphism
  (indels, stops, start loss, SNP codon position) to score starts:
  benchmark 2 looks new.

## Scale panels (thousands of genomes and MAGs)

*Added 2026-12-16. Not scheduled yet.*

### Why

The curated panel (Datasets above) has 23 genomes: enough to score starts,
too few to see how a caller behaves on what users actually give it. The scale
panels have no gene-level truth. They are for:

- **agreement with pyrodigal**, the baseline that matters in practice: 3′
  agreement (Jaccard over 3′ keys), start agreement on shared 3′ ends, gene
  counts and coding density. Disagreements are sampled and adjudicated with
  the population evidence (above) or homology to Swiss-Prot;
- **time and memory at scale**: throughput per Mb across genome sizes, GC
  and fragmentation, not a median over 23 genomes;
- **robustness**: every input runs to completion. Thousands of real inputs
  find the edge cases (tiny contigs, runs of N, unusual codes) that a curated
  panel does not;
- **the downstream benchmark** (CheckM2, GUNC, RGI, eggNOG-mapper), whose
  datasets these panels replace or extend;
- **the population benchmarks** (panel A).

### Panels

- **A. Deep single-species sets:** 1,000 dereplicated genomes each, mixing
  long-read (or hybrid) complete assemblies and Illumina drafts, with the
  sequencing technology recorded for each. Chosen to span GC and initiation class,
  and to overlap the verified and silver genomes where possible:
  - A1 *E. coli* (SD, 51% GC; verified starts);
  - A2 *B. subtilis* (strong SD, 43% GC);
  - A3 *B. fragilis* (non-SD; silver starts; the gap with no experimental
    set);
  - A4 *P. aeruginosa* (66% GC);
  - A5 *Campylobacter jejuni* (30% GC);
  - candidates: *M. tuberculosis* (leaderless, high GC, verified starts, but
    too clonal for the population benchmarks), *S. aureus* (low GC; in the
    curated panel), *K. pneumoniae*, *Prochlorococcus* (cyanobacterium, weak
    SD; several species, so count it as a genus set).

  Archaea are missing: no archaeal species has 1,000 good genomes.
- **B. 1,000 species-representative genomes** from proGenomes3 (or GTDB
  representatives). Sample **stratified** by phylum and GC bin, not
  uniformly: a uniform sample is mostly Pseudomonadota and Bacillota. Force
  in archaea and the table-4 clades (Mycoplasmatota). GTDB representatives
  include MAG-derived species, which reach CPR and DPANN; proGenomes is
  mostly isolates. Sequencing technology is recorded, not sampled on.
- **C. 10,000 random MAGs from SPIRE.** The distribution users actually see:
  dominated by common species, habitats and quality levels as they occur.
  SPIRE is almost all Illumina, so C has a long-read companion, **C-LR**:
  random MAGs from public PacBio HiFi and Oxford Nanopore metagenomes (studies
  to be chosen), as many as are available up to 10,000.
- **D. 10,000 SPIRE MAGs, at most 1 per species** (SPIRE's species-level
  clusters). Diversity instead of abundance. C against D separates "how well
  does it do on typical data" from "how well does it do across the tree".
  **D-LR** is the same for long-read MAGs; expect far fewer than 10,000.
  D takes one *random* MAG per species, so it has the quality there is:
  27% high quality (CheckM2 ≥ 90% complete, < 5% contaminated; C 32%),
  median 197 contigs; 56% of its species have a single MAG, and only 4,029
  of its 10,000 have a high-quality one.
- **D-HQ (`D_HQ`). 10,000 SPIRE MAGs, the best high-quality MAG of a
  species** (added 2026-12-20): species drawn in D's order, but only among
  the 43,000 of SPIRE's 107,008 that have a high-quality MAG, and of each
  the one with the highest completeness − 5 × contamination (the usual
  quality score), then the fewest contigs. Median 96.4% complete, 0.75%
  contaminated, 89 contigs; 399 archaea. The 4,029 species of D with a
  high-quality MAG are in D-HQ too (2,035 with the same MAG). D-HQ against D
  separates the gene caller from MAG quality: cleaner per-species
  comparisons, and CheckM2 differences with less noise from fragmentation
  and contamination.
  C, D and D-HQ are selected (`data/spire_selection.tsv`, see
  "Translation-table detection on MAGs" below); C and D are downloaded,
  D-HQ is downloading (7,860 new MAGs).
- **E. Whole metagenomic assemblies**, unbinned contigs included: a few dozen
  Illumina assemblies from SPIRE across habitats, and a matching number of
  HiFi, ONT and polished ONT assemblies. This is the input of `-p meta` and of RGI and
  eggNOG-mapper runs on assemblies. The unbinned fraction holds the phages,
  plasmids, eukaryotic contigs and short contigs that MAGs filter out.
  Include **mock communities sequenced with all three technologies**
  (e.g. ZymoBIOMICS standards, which have public Illumina, HiFi and ONT
  data): their member genomes are known, so the calls on the reference
  genomes serve as truth, and the same community compares the technologies
  directly. For these we assemble the ONT reads ourselves and polish them in
  steps (raw, long-read polished, short-read polished), so every polishing
  level is scored against the same truth.
- **F. Fragmented complete genomes**, made from panels A and B by cutting
  each genome at contig lengths drawn from real MAGs (panel C for Illumina,
  C-LR for long reads; kept separate, since the length distributions differ
  greatly).
  The complete genome's calls are the reference, so this measures exactly
  what fragmentation does (genes lost or truncated at contig edges, spurious
  calls on short contigs). The downstream benchmark's simulated MAGs are made
  the same way, adding contamination.
- **G. Mobile elements and unusual codes** (smaller, later):
  - phage genomes (INPHARED) and plasmids (PLSDB): callers are run on them
    as part of assemblies, and phages include stop-codon-recoded lineages
    (crAss-like);
  - MAGs with alternative codes: started, for table detection (see
    "Translation-table detection on MAGs" below).
- **Other MAG collections**, deposited at ENA (`bench/ena_mags.py`): so far
  the Shanghai dog gut MAGs (PRJEB85799; 2,676 MAGs, 7.2 Gbp), downloaded and
  pinned but not yet used by any graph. (ENA reports a `base_count` of 0 for
  SHD1_1760.)

### Sequencing technology

Short-read and long-read assemblies fail in different ways, and a gene caller
sees both:

- **Illumina:** fragmentation. Genes are cut at contig edges and short
  contigs carry few complete genes; the errors in the sequence itself are
  rare.
- **Long reads:** contiguity is high, but uncorrected or lightly polished
  ONT assemblies keep homopolymer indels. Each one is a frameshift that
  breaks a gene into a truncated call plus a spurious fragment, or makes it
  look like a pseudogene. HiFi assemblies have far fewer such errors.
- **ONT is split by polishing**, since polishing changes exactly the error
  that matters to a gene caller:
  - raw ONT: the assembler's output (e.g. metaFlye) with no polishing step;
  - ONT polished with long reads only (e.g. Medaka);
  - ONT polished with short reads (e.g. Polypolish, Pypolca), alone or after
    long-read polishing.

  Hybrid assemblies (built from both read types) are their own class.
  Polishing status is often missing from public metadata, so classify what
  can be told from the study and mark the rest unknown rather than guess.
- **Paired comparison:** where the raw and polished versions of the same
  assembly exist (published, or made by us from public reads), score them
  against each other. The sequence is the same apart from the corrected
  errors, so any change in the calls is due to polishing. This isolates the
  frameshift effect better than comparing unrelated assemblies.
- What to measure: gene counts and length distributions against those on
  the same species from the other technology (truncation shows up as an
  excess of short genes), agreement with pyrodigal, and, on the mock
  communities, error rates against the reference genomes.
- Record technology in detail: Illumina, PacBio HiFi, ONT raw, ONT
  long-read polished, ONT short-read polished, or hybrid; for ONT also
  chemistry and basecaller version when available (R9 against R10 matters).
  The assembler and polishers are recorded too.

### Stratification

Every scale-panel metric is stratified by GC bin, genome size, and, for MAGs,
by quality (CheckM2 completeness and contamination; HQ / MQ) and
fragmentation (N50, contig count). Every panel is stratified by sequencing
technology. SPIRE MAGs are also stratified by habitat.

### Practicalities

- **Pinning:** each panel is a TSV in `data/` (accession, URL, SHA-256,
  stratum), written once by a sampling script with a fixed seed and then
  committed: the list is the curated data, the script is its provenance.
  `fetch` reads these lists like `sources.tsv`. The downloads are tens of GB,
  so `external/` on another disk becomes the normal case.
- **Cost:** Prodigal, pyrodigal and startle on 10,000 MAGs is a few
  CPU-days at most, fine with Jug. **Balrog is not run on the scale panels**
  (~10 min per genome); it stays in the curated panel only.
- **One task graph** (`bench/graph.py`): the scale panels are batches of
  MAG tasks, and `jug status` on ~30,000 Codetta tasks still takes seconds.
- **Licences:** check redistribution terms for SPIRE and proGenomes before
  publishing any per-genome outputs; the accession lists can always be
  shared.

## Translation-table detection on MAGs

*Started 2026-12-18* (`bench/spire.py`; the graph was `bench/jug_spire.py`,
now part of `bench/graph.py`).

startle's `-g auto` applies CheckM's rule (table 4 only if its coding density
is more than 0.05 higher than table 11's, and above 0.70) to its own gene
calls; CheckM, CheckM2 and GTDB-Tk apply it to Prodigal's, and none considers
table 25. On the 23 benchmark genomes it is right everywhere (only
*M. genitalium* is table 4). This part tests it on MAGs, where the rule is
used in practice, against CheckM2's calls and, independently, Codetta.
Since startle 587c85c the option is `-g 11,4`, and its coding density counts
each covered base once: with `-overlap` (any overlap length), summing gene
lengths as CheckM does picked table 4 for 6,131 of 28,290 SPIRE MAGs that
CheckM2 calls 11, from the long overlaps called under the wrong table (the
results below with `-g auto` are from earlier models, where overlaps were
short).

### Selection and downloads

`pixi run spire-select` writes `data/spire_selection.tsv` from SPIRE v01's
metadata (pinned in `data/collection_sources.tsv`), deterministically: scale
panels C, D and D-HQ (above), plus three sets for table detection:

- `alt_code`: every MAG of the lineages `data/spire_lineages.tsv` marks:
  Mycoplasmatales (table 4), Absconditabacterales / SR1 and BD1-5 /
  Gracilibacteria (table 25); 2,206 MAGs;
- `checkm2_4_elsewhere`: every other MAG CheckM2 put in table 4 (112, e.g.
  Coriobacteriales, Enterobacterales, Asgard archaea: likely mistakes of its
  rule);
- `near`: up to 300 MAGs of each related table-11 lineage
  (Acholeplasmatales, RF39, Izemoplasmatales, the rest of Gracilibacteria,
  Paceibacteria, Saccharimonadia); 1,648.

Union with C and D: 23,236 MAGs, 50.9 Gbp; with D-HQ too, 31,091 MAGs,
73.3 Gbp. SPIRE's metadata gives CheckM2's
table for every MAG (85 rows have empty metadata and are never selected).
The truth for the alt-code lineages is by lineage only; CheckM2 calls 11 for
all 53 MAGs of Mycoplasmatales genus UBA3375.

MAG FASTA: `https://spire.embl.de/download_file/<genome_id>` gives
`<genome_id>.fa.gz` (a HEAD request gives Content-Length, Last-Modified and an
ETag, but SPIRE publishes no checksums, so `spire-fetch` pins SHA-256s on the
first download and checks that each MAG decompresses to FASTA of SPIRE's
`genome_size`). The API (`/api/v1`, OpenAPI spec at `/api/v1/openapi.json`)
serves only study and sample metadata (environment, platform, assembly and
binning statistics; `samples?has=mags&format=tsv`, 10,000 rows a page, 120
requests a minute), which can stratify the panels by habitat through the
MAGs' `derived_from_sample`. The three table-detection sets are downloaded:
3,754 of 3,963 MAGs (1.3 GB); the other 209 give a permanent HTTP 404 (158
of them from BioSamples SAMEA1074xxxx). At the measured 0.41 MAGs a second,
panels C and D (about 19,500 more) take about 13 h.

### First results (2026-12-18)

`startle -g auto` against CheckM2's call in SPIRE:

| model   | group                         |    n | CheckM2 → 4 | startle → 4 | agree |
|---------|-------------------------------|------|-------------|-------------|-------|
| `-mix`  | table 25 (Abscond., BD1-5)    | 1439 | 1439        | 1437        | 1437  |
| `-mix`  | table 4 (Mycoplasmatales)     |  634 |  577        |  577        |  634  |
| `-mix`  | related table-11 lineages     | 1572 |    0        |    0        | 1572  |
| `-mix`  | CheckM2 4 elsewhere           |  109 |  109        |   38        |   38  |
| longest | table 25                      | 1439 | 1439        | 1188        | 1188  |

With a real gene model, startle reproduces CheckM2 except on 71 of its 109
table-4 calls outside known lineages. Those are large, fragmented and
contaminated MAGs (median 3.8 Mb, 608 contigs, 7.4% contamination), whose
density does not rise under table 4 (median −0.04), and they include
Enterobacterales and Pseudomonadales: likely false positives of the rule on
Prodigal's calls. The 38 kept are Codetta candidates: Coriobacteriales,
Paceibacteria UBA6257 and UBA9983_A, and Gracilibacteria GCA-2401425 (gain
0.47). UBA3375's gain under table 4 is 0.000 ± 0.001, so it likely uses table 11.
`longest` separates the tables too weakly.

### Codetta (running)

Codetta (`bench/codetta.py`) infers the meaning of each codon from Pfam
alignments; here, whether TGA is read as W (table 4), G (table 25) or a stop
(table 11). It runs on the 75 MAGs where startle (`-mix-length -g auto`) and
CheckM2 disagree, the 37 table-4 calls outside known lineages that this
model keeps, the 53 UBA3375 MAGs, 30 controls each of tables 11 (`near` panel), 4
and 25, and the 23 benchmark genomes: 278 runs, at ~3–6 min per Mb. Smoke
tests: *M. genitalium* TGA = W; `spire_mag_02674468` (CheckM2 4, startle 11)
TGA = G, i.e. table 25, so both are wrong there. Results: pending.

## Metagenomic mode: fragment benchmark

*Implemented 2026-12-23 (`bench/fragments.py`, `bench/bank.py`).* The design of
the mode (model bank, joint semi-Markov log-likelihood selection, MAP-EM
adaptation, and how Prodigal's `-p meta` does it) is in startle's
`docs/roadmap.md`, "Metagenomic mode".

The question: as contigs get shorter, how close does the metagenomic mode come
to what self-training on the whole genome gives?

- **Fragments (`bench/fragments.py`).** Tiles each test genome into
  non-overlapping simulated contigs of fixed lengths (0.5, 1, 2, 5, 10, 20, 50,
  100 and 200 kb), projects reference genes, verified/silver starts, and
  Condition 1 (full-genome self-trained) calls onto each fragment (trimming cut
  ends inward to in-frame full codons, matching both startle and pyrodigal),
  and scores both agreement with Condition 1 and absolute accuracy against the
  reference + verified/silver starts, split by complete vs partial genes.
- **Clade-held-out bank (`bench/bank.py`).** Deterministically selects 1,120 HQ
  SPIRE genomes strictly excluding all 23 benchmark GTDB families (including
  `_A`/`_B` split suffixes), self-trains one `-gen-stopfree` model per genome,
  clusters within domain and genetic code (`34` Bacteria t11, `10` Archaea t11,
  `3` Mollicutes t4, `3` Patescibacteria t25 = 50 models) via PAM BUILD on
  coding hexamer JSD + GC-orthogonal upstream motif PWM RMS distance + start
  JSD, and pools each cluster via startle's `build_bank` into a deterministic
  `.bank.gz` (kept under `generated/banks/`, never committed to git).

### First results (2026-12-23, startle `86606a4`)

- **Condition 2 (oracle model) and partial-gene boundary fix:** before fixing
  `-gen`'s partial-gene length term, 500 bp oracle partial sensitivity was
  87.8% (over-penalized by `−ln E[L]` ≈ 5.6 nats). Switching single-edge
  partials to `ln P(L ≥ codons)` and contig-spanning partials to
  `ln E[(L − codons)_+]` lifted 500 bp oracle sensitivity from 87.5% to 95.6%
  (partial sensitivity 87.8% → 96.0%, precision 96.3%) with no change on
  complete genomes.
- **Single-contig self-training vs Empirical Bayes MAP adaptation:** pure
  single-contig self-training (`--self-train`) lagged even at 100–200 kb
  (100 kb: 97.3% sens / 91.1% prec / 85.8% ver; 200 kb: 97.7% / 94.1% / 91.0%)
  because 4,096 hexamers + 2-class 30-bp context are too data-hungry for
  ~100–200 genes. Threshold-free Empirical Bayes MAP-EM adaptation (estimating
  each cluster's conjugate prior strengths directly from within-cluster member
  dispersion in `TrainedModel::pool`, with no gene-count cutoff or fixed prior
  size, and counting all called genes' coding bodies including partials)
  matches or beats a manually tuned `10`/`100` prior across 0.5–200 kb and
  matches/beats Condition 2 on 3′ F1 at 100–200 kb.
- **Cluster-count (`k`) sweep (23 genomes, all 23 families held out):**
  swept `k = 15, 25, 35, 50, 75, 100, 150` from the 1,120-genome SPIRE pool.
  3′ F1 saturates quickly (500 bp: 95.53% at `k=15` to 95.72% at `k=100`;
  200 kb: 97.26% to 97.37%), while `k=100` (2.39 MB, 1.55 Mb/s single-thread on
  50 kb *E. coli* vs `pyrodigal -p meta` 0.42 Mb/s) beats `pyrodigal -p meta`
  on every metric at every length:

| Length | `k=50` EB (F1 / ver / sil) | `k=100` EB (F1 / ver / sil) | `pyrodigal -p meta` (F1 / ver / sil) |
|---:|---|---|---|
| 500 bp | **95.62** / 93.21 / **94.84** | **95.72** / **94.57** / **94.74** | 94.15 / 94.51 / 92.92 |
| 2 kb | **96.43** / 91.72 / **94.91** | **96.51** / **93.94** / **94.86** | 95.76 / 93.38 / 92.73 |
| 10 kb | **97.01** / 91.33 / **94.96** | **97.08** / **94.18** / **94.91** | 96.46 / 93.45 / 92.86 |
| 50 kb | **97.18** / 92.68 / **95.35** | **97.21** / **94.65** / **95.22** | 96.80 / 93.29 / 93.00 |
| 200 kb | **97.36** / **94.50** / **95.66** | **97.35** / **95.10** / **95.70** | 96.89 / 93.41 / 93.16 |

- **GC pre-filter diagnostics:** across all 23 genomes (unfiltered bank
  selection), 99% of winning models lie within `|model_gc − contig_gc| ≤ 0.094`
  at 500 bp, `≤ 0.081` at 2 kb, `≤ 0.074` at 10 kb, and `≤ 0.068` at 50 kb,
  justifying `--meta`'s default `--bank-gc-window 0.12`.

Still to do on the benchmark side: sweeping `k` on a large held-out MAG test
collection on HPC (to smooth out single-genome cluster-boundary variance),
realistic assembly contig-length distributions, Table-25 Patescibacteria /
mixed-community fragment stress tests, and (stretch goal) habitat-restricted
banks.

## Complexity to handle, and when

Moved to startle's `docs/roadmap.md`. On the benchmark side, the cases that
are out of scope for the gene caller (selenocysteine/pyrrolysine readthrough,
programmed frameshifts, pseudogenes, partial and joined features) are
excluded from the reference sets and counted, so the exclusions stay visible.

## Open questions

- Should the 3′ reference move from the StartLink-exp annotation snapshots to
  current RefSeq?
- Is GeneMarkS-2's licence compatible with including it in a published
  benchmark?
- Downstream: does each tool call the `prodigal` binary or pyrodigal, and
  in which mode? (CheckM2: the `prodigal` binary, `-p single`, or `-p meta`
  under 100 kb, with `-m`.)
