# Plan

What the benchmark still has to do. What exists already is described elsewhere:
the data in `DATASETS.md`, the findings in `RESULTS.md`, the history in
`ChangeLog.md`, and how the code is organised in `CLAUDE.md`. The gene caller,
[startle](https://github.com/BigDataBiology/startle), has its own `GOALS.md`,
`docs/design-notes.md` (modelling background) and `docs/roadmap.md` (modelling
plans).

## Principles

1. **Benchmark first.** No modelling work before there is a reproducible way
   to score it against Prodigal on verified starts.
2. **Simplest thing first, then add one piece at a time.** Each step is
   compared with the previous one, so every bit of complexity has to earn its
   place.
3. **Separate start selection from gene calling** where possible: an
   "oracle-stop" task (stops given, choose starts) alongside full gene calling.
4. **Never evaluate starts against RefSeq.** Use RefSeq only for 3′ ends.

## Metrics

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

## Future datasets

Candidates not used yet. A dataset moves to `DATASETS.md` when it enters the
benchmark.

### Experimental start sets

Each needs extracting from a paper supplement or reprocessing raw data.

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
- **Initiation-stalling ribosome profiling** (needs a read-processing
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
  Ribo-seq only). The four StartLink+ FCB genomes and the population
  "bronze" constraints below are the stand-ins.

### Other sets for complete genomes

- **Translation table 25** (an SR1 / Gracilibacteria genome, if a good assembly
  exists). No benchmark found yet: SPIRE's table-25 MAGs serve for table
  detection, but have no reference annotation.
- **Gene-level sets for expressed genes and sORFs (3′ recall only).** RiboReport
  (Gelhausen et al. 2022; `github.com/RickGelhausen/RiboReport`): *E. coli*,
  *Listeria monocytogenes*, *P. aeruginosa* and *Salmonella*, with every
  annotated gene hand-labelled `expr=+` or `expr=-` from Ribo-seq (plus MS
  GFFs); score sensitivity on `expr=+` rather than precision (unexpressed
  genes in one condition are not false positives). *Sinorhizobium meliloti*
  (Hadjeras et al., *microLife* 2023, RIBOBASE) and *M. pneumoniae* (table 4;
  ProTInSeq, 2024) as additional small-protein / table-4 sets.
- **Codon-preserving shuffled genomes**, for false positives.

Not used: ProTISA (2008), whose start sites are mostly inferred by similarity
to other genomes.

## Downstream benchmark and `--fast` mode

*CheckM2 is done (`RESULTS.md`); the rest is not scheduled.*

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
  CDS count, total protein length and amino-acid composition; see
  `RESULTS.md`). Extra ORFs move those features even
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
  predictions, and some tools have switched to it, so a speedup over
  the Prodigal binary alone does not count.
- `prodigal`, for reference: it is what most tools run today.
- `semibin-naive`: SemiBin2's `fast-naive`, run as is.
- `startle-longest` and the `startle --fast` variants below.
- Possibly other fast finders (orfipy, FragGeneScanRs), if available on
  bioconda.
- `startle --fast` (fast-optimistic) → GOODORFS (an idea):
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
- Downstream tasks are part of the one task graph (`bench/graph.py`): the tools' runs (CheckM2 on Prodigal calls, Codetta, kaci) in
  its tools part, run once (on a cluster, each kind with its own workers),
  and startle's in its startle part, which depends on them through Jug.
- Gene-caller outputs come from the existing `run_impl` tasks, and the
  downstream runs reuse `measure.py`.
- Order: RGI, GUNC and
  eggNOG-mapper (largest database, slowest).

## Population benchmarks (many genomes of one species)

*Not scheduled yet.*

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
   it is scored as constraints, like the Venter et al. peptides in Future
   datasets: a predicted start upstream of a constraint is wrong.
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

*Three SPIRE panels (C, D and D_HQ) are in use: see `DATASETS.md`. The others
are not scheduled yet.*

### Why

The curated panel (`DATASETS.md`) has 23 genomes: enough to score starts,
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

### Planned panels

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
- **C-LR and D-LR**, the long-read companions of SPIRE panels C (10,000 random
  MAGs) and D (one random MAG per species), as SPIRE is almost all Illumina:
  MAGs from public PacBio HiFi and Oxford Nanopore metagenomes (studies to be
  chosen), as many as are available up to 10,000; expect far fewer for D-LR.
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
- **Licences:** check redistribution terms for SPIRE and proGenomes before
  publishing any per-genome outputs; the accession lists can always be
  shared.

## Table detection and metagenomic mode: what is left

- **Table detection** (`-g 11,4`): a table per contig in mixed bins, and `-g
  11,25` (same genes as table 4, different proteins). Rerun startle and CheckM2
  on the MAGs with the released startle (`graph.MAG_STARTLE` is `a907587`; the
  CheckM2 table is still from an older build, see `RESULTS.md`).
- **Codetta's weak table-4 calls** (under 30 TGA columns): decide on an evidence
  threshold for the gold standard.
- **Metagenomic mode:** realistic contig-length distributions instead of fixed
  lengths, table-25 Patescibacteria fragments, mixed communities and phages, a
  large held-out MAG collection, and (stretch goal) habitat-restricted banks.

## Transcriptomics and metatranscriptomics mode (post-v0.2.0)

Revisit dedicated transcriptomic / metatranscriptomic support after v0.2.0:

- **5′ UTRs and open-5′ starts:** transcripts frequently carry short 5′ UTRs
  (10–60 bp) or are leaderless (0 bp), leaving no in-frame stop upstream of the
  true start. Emitting internal starts alongside the 5′-edge partial candidate
  (general fix, helpful on genomic contigs too) plus an RNA-specific prior
  against mid-gene 5′ cuts (since a transcript's 5′ end is usually a TSS rather
  than a random genomic shear point), and handling missing upstream RBS context
  on leaderless / very short 5′ UTRs (`pos < 30`).
- **Strandedness:** optional `--stranded` / `+`-strand-only mode for
  strand-specific RNA-seq / metatranscriptome assemblies (halves false-positive
  search space and avoids antisense over-calling).
- **Short contigs, operons, and model selection:** transcripts are often
  single-gene (300–2,000 bp) or polycistronic operons, with different effective
  intergenic spacing / coding density than genomic contigs and GC bias toward
  expressed CDSs + rRNA/tRNA contamination (watch for spurious calls on
  structured ncRNAs like rRNA/tRNA/tmRNA).
- **Benchmarking:** build a transcript / metatranscriptome evaluation panel
  (e.g., simulated transcripts with realistic bacterial 5′/3′ UTR lengths and
  polycistronic operons from the curated genomes, plus real bacterial RNA-seq
  and metatranscriptome assemblies).

## Open questions

- Should the 3′ reference move from the StartLink-exp annotation snapshots to
  current RefSeq, once coordinates are checked against the verified sets?
- Is GeneMarkS-2's licence compatible with including it in a published
  benchmark?
- Downstream: does each tool call the `prodigal` binary or pyrodigal, and
  in which mode? (CheckM2: the `prodigal` binary, `-p single`, or `-p meta`
  under 100 kb, with `-m`.)
