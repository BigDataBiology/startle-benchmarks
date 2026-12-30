# Datasets

The data the benchmark uses now. Datasets that are only planned are in
`PLAN.md`. The exact files, with pinned URLs, SHA-256 checksums and provenance,
are in `data/*.tsv`; `pixi run fetch` and the other fetch commands download them
into `external/`. Nothing here is redistributed: each source keeps its own
terms.

| Dataset | Used for | Listed in |
|---|---|---|
| [23 reference genomes](#reference-genomes) | start accuracy, 3′ accuracy, time and memory | `data/manifest.tsv`, `data/sources.tsv` |
| [Simulated fragments](#simulated-fragments) | metagenomic mode | made from the reference genomes |
| [SPIRE MAGs](#spire-mags) (30,415) | translation-table choice, CheckM2 on startle's genes | `data/spire_selection.tsv`, `data/spire_mag_checksums.tsv` |
| [Shanghai dog MAGs](#shanghai-dog-mags) (2,676) | CheckM2 on startle's genes, long-read MAGs | `data/shdogs_mags.tsv`, `data/shdogs_mag_checksums.tsv` |
| [GlobDB r232](#globdb-r232) (46,161 genomes selected) | training startle's metagenomic model banks | `bench/globdb.py` |
| [Tool data](#tool-data) | the other tools' models and databases | `data/tool_sources.tsv` |

## Reference genomes

23 complete genomes (72.9 Mb), all translation table 11 except *M. genitalium*
(table 4). "Genes" are the reference genes kept for 3′ ends; "verified" and
"silver" are the start sets, after the exclusions of `bench/reference.py`.

| ID | Organism | GC | Mb | Initiation | Genes | Verified | Silver | Source |
|---|---|---:|---:|---|---:|---:|---:|---|
| `ecoli_k12` | *Escherichia coli* K-12 MG1655 | 51% | 4.64 | SD | 4,134 | 769 | – | StartLink-exp |
| `mtb_h37rv` | *Mycobacterium tuberculosis* H37Rv | 66% | 4.41 | SD+leaderless | 3,906 | 701 | – | StartLink-exp |
| `rden_och114` | *Roseobacter denitrificans* OCh 114 | 59% | 4.33 | SD | 3,996 | 526 | – | StartLink-exp |
| `hsal_r1` | *Halobacterium salinarum* R1 | 66% | 2.67 | leaderless | 2,749 | 530 | – | StartLink-exp |
| `npha_dsm2160` | *Natronomonas pharaonis* DSM 2160 | 63% | 2.75 | leaderless | 2,820 | 315 | – | StartLink-exp |
| `synech_6803` | *Synechocystis* sp. PCC 6803 | 47% | 3.95 | weak-SD | 3,616 | 1,182 | – | RIBOBASE; Hadjeras et al. 2026 |
| `bsub_best7003` | *Bacillus subtilis* BEST7003 | 44% | 4.04 | SD | 4,011 | – | – | ORForise |
| `ccre_cb15` | *Caulobacter crescentus* CB15 | 67% | 4.02 | SD+leaderless | 3,737 | – | – | ORForise |
| `mgen_g37` | *Mycoplasma genitalium* G37 | 32% | 0.58 | SD | 476 | – | – | ORForise |
| `pflu_asm73042` | *Pseudomonas fluorescens* (ASM73042v1) | 60% | 6.06 | SD | 5,178 | – | – | ORForise |
| `saur_502a` | *Staphylococcus aureus* 502A | 33% | 2.79 | SD | 2,500 | – | – | ORForise |
| `cjej_nctc11168` | *Campylobacter jejuni* NCTC 11168 | 31% | 1.64 | SD | 1,609 | – | – | RIBOBASE; Froschauer et al. 2025 |
| `bfra_638r` | *Bacteroides fragilis* 638R | 43% | 5.37 | non-SD | 4,227 | – | 3,258 | NCBI; StartLink-exp (silver) |
| `pgin_w83` | *Porphyromonas gingivalis* W83 | 48% | 2.34 | non-SD | 1,926 | – | 1,300 | NCBI; StartLink-exp (silver) |
| `gfor_kt0803` | *Gramella forsetii* KT0803 | 37% | 3.80 | non-SD | 3,403 | – | 2,770 | NCBI; StartLink-exp (silver) |
| `fpsy_fpg3` | *Flavobacterium psychrophilum* FPG3 | 33% | 2.72 | non-SD | 2,318 | – | 1,966 | NCBI; StartLink-exp (silver) |
| `cglu_r` | *Corynebacterium glutamicum* R | 54% | 3.36 | SD+leaderless | 3,036 | – | 2,043 | NCBI; StartLink-exp (silver) |
| `tbis_dsm43833` | *Thermobispora bispora* DSM 43833 | 72% | 4.19 | SD+leaderless | 3,541 | – | 2,078 | NCBI; StartLink-exp (silver) |
| `baph_jf99` | *Buchnera aphidicola* JF99 | 26% | 0.64 | SD | 563 | – | 158 | NCBI; StartLink-exp (silver) |
| `saci_dsm639` | *Sulfolobus acidocaldarius* DSM 639 | 37% | 2.23 | leaderless | 2,290 | – | 1,236 | NCBI; StartLink-exp (silver) |
| `acam_sy1` | *Aeropyrum camini* SY1 | 57% | 1.60 | SD+leaderless | 1,628 | – | 975 | NCBI; StartLink-exp (silver) |
| `paby_ge5` | *Pyrococcus abyssi* GE5 | 45% | 1.77 | SD | 1,903 | – | 1,261 | NCBI; StartLink-exp (silver) |
| `mpal_sanae` | *Methanocella paludicola* SANAE | 55% | 2.96 | SD+leaderless | 3,036 | – | 1,585 | NCBI; StartLink-exp (silver) |
| total | | | 72.86 | | 66,603 | 4,023 | 18,630 | |

### Verified starts

Experimentally determined starts, the primary measure of start accuracy.

- **StartLink-exp** (five genomes, 2,841 genes): the sets behind GeneMarkS-2 and
  StartLink (Lomsadze et al. 2018; Gemayel et al. 2021), from `data/verified/` of
  the StartLink experiments repository, commit `518b8f4`. Each is a
  self-consistent bundle of sequence, annotation and starts; the *E. coli*
  starts derive from EcoGene (Zhou & Rudd 2013). The repository has **no
  licence**: download, never redistribute. The annotations are old PTT-derived
  snapshots (*E. coli* is the pre-2014 NC_000913) and restart their `id=`
  numbering on each replicon.
- ***Synechocystis*** (1,182 genes; Hadjeras et al. 2026, CC-BY): genes with
  MS-confirmed non-tryptic N-terminal peptides (Supplementary Data 1, `Table S2`:
  1,188 marked, peptides preceded by K/R left out), extracted when fetched by
  `#extract=synech_6803_nterm` (`bench/extractors.py`). Fills the weak-SD
  cyanobacterium gap. Genome and annotation from RIBOBASE.

N-terminal sequencing favours highly expressed proteins with strong ribosome
binding sites, i.e. the easier starts.

### Silver starts

StartLink+ predictions (Gemayel et al. 2021), which combine alignments of
homologs with GeneMarkS-2. They come from `results.zip` in the same StartLink-exp
commit, which covers 436 RefSeq genomes in four clades; we use 11, chosen for GC
and initiation class:

- **FCB, non-SD (4):** *B. fragilis*, *P. gingivalis*, *G. forsetii*,
  *F. psychrophilum*;
- **Archaea (4):** *S. acidocaldarius* (leaderless), *A. camini* (~41% TTG
  starts), *P. abyssi*, *M. paludicola*;
- **Actinobacteria (2):** *C. glutamicum*, *T. bispora* (72% GC);
- **Enterobacterales (1):** *B. aphidicola* (26% GC endosymbiont).

Part of this signal comes from a competing gene finder and only genes with
homologs are covered, so silver starts are always reported apart from the
verified ones. The clades include no cyanobacteria. Sequences and annotations
come from NCBI, which replaces an assembly's annotation file when it re-annotates:
`fetch` then fails on the checksum, and the fix is to re-pin it (coordinates do
not change).

### 3′ ends only

- **ORForise** (five genomes; Dimonaco et al. 2022; commit `4ad0b0d`, GPL-3.0),
  with Ensembl Bacteria release 46 annotations: *B. subtilis*, *C. crescentus*,
  *M. genitalium*, *P. fluorescens*, *S. aureus*. ORForise publishes results of 15
  gene callers on them. Its sixth genome, *E. coli* K-12, is already in.
- ***C. jejuni*** (Froschauer et al. 2025; RIBOBASE CampyBrowse): low GC, with an
  annotation curated from Ribo-seq.

Every genome's reference annotation is used for 3′ ends only, never for starts:
most annotated starts come from gene finders.

## Simulated fragments

`bench/fragments.py` cuts the 23 genomes into non-overlapping contigs of fixed
length (0.5, 1, 2, 5, 10, 20, 50, 100 and 200 kb) and projects the reference
genes and the verified and silver starts onto them. Genes cut by an edge are
trimmed to whole codons and scored as partial.

## SPIRE MAGs

SPIRE v01 (Schmidt et al. 2024) has 1,158,553 medium- and high-quality MAGs, with
CheckM2 quality and translation table, GTDB-Tk taxonomy and species clusters.
`pixi run spire-select` chooses from its metadata (pinned in
`data/collection_sources.tsv`), deterministically; `pixi run spire-fetch`
downloads.

| Panel | What | Selected | Downloaded |
|---|---|---:|---:|
| `C` | random MAGs: what users actually see | 10,000 | 9,652 |
| `D` | one random MAG per species: diversity | 10,000 | 9,904 |
| `D_HQ` | the best high-quality MAG of a species, species in D's order | 10,000 | 9,949 |
| `alt_code` | every MAG of Mycoplasmatales (table 4), Absconditabacterales and BD1-5 (table 25) | 2,206 | 2,073 |
| `near` | up to 300 MAGs from each related table-11 lineage: hard negatives | 1,648 | 1,575 |
| `checkm2_4_elsewhere` | every other MAG that CheckM2 puts in table 4 | 112 | 109 |
| any | | 31,091 | 30,415 |

- The panels overlap. The lineages are listed by hand in
  `data/spire_lineages.tsv`, with their sources (Campbell et al. 2013; Rinke et
  al. 2013; Hanke et al. 2014). Their codes come from the literature, not from
  each MAG: CheckM2 calls table 11 for all 53 MAGs of the Mycoplasmatales genus
  UBA3375.
- High quality is CheckM2 completeness ≥ 90% and contamination < 5%; "best" is
  the highest completeness − 5 × contamination, then the fewest contigs. C is 32%
  high quality and D 27% (median 197 contigs); `D_HQ` has a median completeness of
  96.4%, contamination of 0.75% and 89 contigs. C against D separates common
  species from the breadth of the tree; `D_HQ` against D separates the gene
  caller from MAG quality.
- The 676 MAGs not downloaded give a permanent HTTP 404. SPIRE publishes no
  checksums, so each MAG's SHA-256 is pinned on its first download.
- Almost all of SPIRE is assembled from Illumina reads.
- SPIRE's API (`/api/v1`) has sample metadata only, reachable through a MAG's
  `derived_from_sample`: enough to stratify by habitat.

## Shanghai dog MAGs

2,676 MAGs (7.24 Gbp) from the gut of 51 pet dogs in Shanghai (Cuscó et al. 2026;
ENA study PRJEB85799): assembled from Nanopore long reads and polished with
Illumina reads, most of them high quality. `pixi run ena-list shdogs` writes the list from ENA's metadata,
and `pixi run ena-fetch shdogs` downloads the MAGs and pins the SHA-256 of each
uncompressed FASTA. ENA reports a `base_count` of 0 for SHD1_1760.

## GlobDB r232

346,233 species-representative genomes (Speth et al. 2025), with GTDB r232
taxonomy (Parks et al. 2026) and CheckM2 quality: the training set of startle's
metagenomic model banks, not test data. `pixi run globdb-fetch` downloads it and
checks the published MD5s (or set `$GLOBDB_DIR` to a local mirror); `pixi run
bank` builds the banks (`bench/bank_build.py`).

- **Selected: 46,161 genomes.** Completeness ≥ 90% (≥ 85% for lineages that may
  be recoded) and contamination < 5%; one genome per GTDB genus, or per species in
  those lineages; RefSeq before GenBank before MAGs.
- **Used: 45,918**, after leaving out 230 that startle flags as chimeric or
  degenerate, and 3 table-4 calls with under 100 aligned TGA columns in Codetta.
  By stratum: 42,911 Bacteria and 2,104 Archaea (table 11), 475 table 4, 428
  table 25.
- **Held-out banks**, used for every benchmark number, are built the same way
  without the GTDB families of the 23 reference genomes
  (`BENCHMARK_FAMILIES` in `bench/bank.py`).
- The resulting banks: <https://doi.org/10.5281/zenodo.25732372>.
- GlobDB is licensed CC BY-SA 4.0 and passes on the licences of its sources.

The first banks were trained on 1,120 SPIRE MAGs instead (`bench/bank.py`).

## Tool data

| Tool | Data | Source |
|---|---|---|
| Balrog | gene and start models, commit `34d4683` (MIT) | Sommer & Salzberg 2021 |
| CheckM2 | DIAMOND database v3, UniRef100 with KO (GPL-3.0) | Chklovski et al. 2023; Zenodo 14897628 |
| Codetta | our fork, commit `1f5dc0e` (BSD-3-Clause), and Pfam 35.0 profiles (CC0) | Shulgina & Eddy 2021, 2023; Mistry et al. 2021 |
| kaci | our fork, commit `bf0205f` (MIT), and its k-mer reference (k = 11) | Melnykov 2026; Zenodo 19318166 |

deeprok's weights ship in its package. It was trained on 666 GTDB family
representatives, which may include relatives of the reference genomes.

## References

### Papers

- Campbell J.H. et al. (2013). UGA is an additional glycine codon in uncultured
  SR1 bacteria from the human microbiota. *PNAS* 110:5540–5545.
  <https://doi.org/10.1073/pnas.1303090110>
- Chklovski A. et al. (2023). CheckM2: a rapid, scalable and accurate tool for
  assessing microbial genome quality using machine learning. *Nature Methods*
  20:1203–1212. <https://doi.org/10.1038/s41592-023-01940-w>
- Cuscó A. et al. (2026). A long-read metagenomic catalog of near-finished
  bacterial genomes from Shanghai pet dogs captures gut microbial diversity
  across geographically distinct cohorts. *Genome Biology*.
  <https://doi.org/10.1186/s13059-026-04360-z>
- Dimonaco N.J. et al. (2022). No one tool to rule them all: prokaryotic gene
  prediction tool annotations are highly dependent on the organism of study.
  *Bioinformatics* 38:1198–1207. <https://doi.org/10.1093/bioinformatics/btab827>
- Froschauer K. et al. (2025). Complementary Ribo-seq approaches map the
  translatome and provide a small protein census in the foodborne pathogen
  *Campylobacter jejuni*. *Nature Communications* 16.
  <https://doi.org/10.1038/s41467-025-58329-w>
- Gemayel K., Lomsadze A., Borodovsky M. (2021). StartLink and StartLink+:
  prediction of gene starts in prokaryotic genomes. *Frontiers in Bioinformatics*
  1. <https://doi.org/10.3389/fbinf.2021.704157>
- Hadjeras L. et al. (2026). A revised genome annotation of the model
  cyanobacterium *Synechocystis* based on start and stop codon-enriched ribosome
  profiling and proteogenomics. *Nature Communications*.
  <https://doi.org/10.1038/s41467-026-79174-5>
- Hanke A. et al. (2014). Recoding of the stop codon UGA to glycine by a
  BD1-5/SN-2 bacterium and niche partitioning between Alpha- and
  Gammaproteobacteria in a tidal sediment microbial community naturally selected
  in a laboratory chemostat. *Frontiers in Microbiology* 5.
  <https://doi.org/10.3389/fmicb.2014.00231>
- Hyatt D. et al. (2010). Prodigal: prokaryotic gene recognition and translation
  initiation site identification. *BMC Bioinformatics* 11.
  <https://doi.org/10.1186/1471-2105-11-119>
- Hyatt D. et al. (2012). Gene and translation initiation site prediction in
  metagenomic sequences. *Bioinformatics* 28:2223–2230.
  <https://doi.org/10.1093/bioinformatics/bts429>
- Larralde M. (2022). Pyrodigal: Python bindings and interface to Prodigal, an
  efficient method for gene prediction in prokaryotes. *Journal of Open Source
  Software* 7:4296. <https://doi.org/10.21105/joss.04296>
- Lomsadze A. et al. (2018). Modeling leaderless transcription and atypical genes
  results in more accurate gene prediction in prokaryotes. *Genome Research*
  28:1079–1089. <https://doi.org/10.1101/gr.230615.117>
- Melnykov A.V. (2026). New genetic codes in bacteria and archaea identified with
  a fast k-mer based algorithm. *bioRxiv*.
  <https://doi.org/10.64898/2026.04.02.715157>
- Mistry J. et al. (2021). Pfam: the protein families database in 2021. *Nucleic
  Acids Research* 49:D412–D419. <https://doi.org/10.1093/nar/gkaa913>
- Parks D.H. et al. (2026). GTDB release 10: a complete and systematic taxonomy
  for 715 230 bacterial and 17 245 archaeal genomes. *Nucleic Acids Research*
  54:D743–D754. <https://doi.org/10.1093/nar/gkaf1040>
- Rinke C. et al. (2013). Insights into the phylogeny and coding potential of
  microbial dark matter. *Nature* 499:431–437.
  <https://doi.org/10.1038/nature12352>
- Schmidt T.S.B. et al. (2024). SPIRE: a Searchable, Planetary-scale mIcrobiome
  REsource. *Nucleic Acids Research* 52:D777–D783.
  <https://doi.org/10.1093/nar/gkad943>
- Shulgina Y., Eddy S.R. (2021). A computational screen for alternative genetic
  codes in over 250,000 genomes. *eLife* 10.
  <https://doi.org/10.7554/eLife.71402>
- Shulgina Y., Eddy S.R. (2023). Codetta: predicting the genetic code from
  nucleotide sequence. *Bioinformatics* 39.
  <https://doi.org/10.1093/bioinformatics/btac802>
- Sommer M.J., Salzberg S.L. (2021). Balrog: a universal protein model for
  prokaryotic gene prediction. *PLOS Computational Biology* 17:e1008727.
  <https://doi.org/10.1371/journal.pcbi.1008727>
- Speth D.R. et al. (2025). GlobDB: a comprehensive species-dereplicated
  microbial genome resource. *Bioinformatics Advances* 5.
  <https://doi.org/10.1093/bioadv/vbaf280>
- Xu Q., Li H., Shaw J. (2026). deeprok: highly accurate prokaryotic gene
  prediction through deep learning and overlap-aware decoding. *bioRxiv*.
  <https://doi.org/10.64898/2026.11.21.768321>
- Zhou J., Rudd K.E. (2013). EcoGene 3.0. *Nucleic Acids Research* 41:D613–D624.
  <https://doi.org/10.1093/nar/gks1235>

### Websites and repositories

- StartLink experiments: <https://github.com/gatech-genemark/StartLink-exp>
- ORForise: <https://github.com/NickJD/ORForise>
- Ensembl Bacteria: <https://bacteria.ensembl.org/>
- RIBOBASE: <https://www.bioinf.uni-freiburg.de/~ribobase/>
- NCBI genomes: <https://ftp.ncbi.nlm.nih.gov/genomes/all/>
- SPIRE: <https://spire.embl.de/>
- Shanghai dog MAGs: <https://www.ebi.ac.uk/ena/browser/view/PRJEB85799>
- GlobDB: <https://globdb.org/>
- GTDB: <https://gtdb.ecogenomic.org/>
- Balrog models: <https://github.com/Markusjsommer/balrog_models>
- CheckM2 database: <https://doi.org/10.5281/zenodo.14897628>
- Codetta: <https://github.com/kshulgina/codetta> (our fork:
  <https://github.com/luispedro/codetta>)
- kaci: <https://github.com/artmeln/lib-kaci> (our fork:
  <https://github.com/luispedro/lib-kaci>; reference:
  <https://doi.org/10.5281/zenodo.19318166>)
