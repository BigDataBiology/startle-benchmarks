# Results

What the benchmark has shown so far. The data are described in `DATASETS.md`.
`pixi run report`, `spire-report`, `ena-report` and `code-report` print the full
tables; this file keeps the conclusions, with the startle commit they come from.
Results of single modelling steps are in startle's `docs/model-history.md`.

*The numbers for startle v0.1 are not final: the full benchmark is rerun just
before the release.*

## Complete genomes

23 genomes (`72.86 Mb` total), pooled (sums of counts, not means of rates);
accuracy with startle at `fdd0236` (unchanged at `c5ae25a`), single-thread
timings measured on AMD EPYC 9684X (startle `ee08ece`, median of 3 runs per
genome):

| | 3′ sensitivity | 3′ precision | Verified starts | Silver starts | Wall (23 genomes) | Speed | Peak RSS |
|---|---:|---:|---:|---:|---:|---:|---:|
| `pyrodigal` 3.7.1 (= Prodigal) | 97.93% | 95.87% | 94.87% | 93.73% | 32.40 s | 2.25 Mb/s | 252 MB |
| Prodigal 2.6.3 | 97.93% | 95.87% | 94.87% | 93.73% | 101.20 s | 0.72 Mb/s | 171 MB |
| deeprok 0.1.3 (22 genomes) | 97.58% | 96.82% | 96.63% | 96.91% | 11,736 s | 0.006 Mb/s | 2,718 MB |
| Balrog 0.5.1 | | | 75.03% | 80.99% | 1,248 s | 0.06 Mb/s | 3,489 MB |
| **startle** (`-gen-stopfree`, per-contig adaptation) | 97.52% | 96.92% | 95.41% | 96.16% | **9.51 s** | **7.66 Mb/s** | **134 MB** |

- Prodigal and pyrodigal give identical predictions. pyrodigal is 1.5–4.1×
  faster (3.1× overall), so speed is compared with pyrodigal. startle is
  **3.4× faster** than pyrodigal overall (1.9–8.5× per genome, median 3.7×)
  and **10.6× faster** than Prodigal, at roughly half of pyrodigal's peak RSS.
- startle makes fewer errors in total than pyrodigal (3,718 missed or false genes
  against 4,190) and has better starts, but it still misses more genes: mostly
  short ones whose composition gives little evidence.
- deeprok has the best starts, at 207–579× pyrodigal's wall time (median 378×;
  over 1,200× slower than startle). It may have seen relatives of these genomes
  in training. It has no translation-table option, so it is not run on
  *M. genitalium*.
- Balrog's low start accuracy, mostly starts that are too long, is its own and
  not version drift: two PyTorch and NumPy versions give identical output on
  *N. pharaonis*.

## Fragments: metagenomic mode

startle `d3d6921`, `--meta` with the held-out GlobDB bank of 75 models and a GC
window of 0.08, against `pyrodigal -p meta`; no genome from the families of the 23
reference genomes is in the bank. F1 is of 3′ ends; speed is on one thread.

| Length | startle F1 / verified / silver | Mb/s | pyrodigal F1 / verified / silver | Mb/s |
|---:|---|---:|---|---:|
| 500 bp | 95.83 / 95.15 / 95.13 | 3.18 | 94.15 / 94.51 / 92.92 | 1.39 |
| 2 kb | 96.61 / 95.27 / 94.98 | 3.66 | 95.76 / 93.38 / 92.73 | 1.24 |
| 10 kb | 97.10 / 95.13 / 95.05 | 5.12 | 96.46 / 93.45 / 92.86 | 0.84 |
| 50 kb | 97.25 / 95.19 / 95.21 | 6.16 | 96.80 / 93.29 / 93.00 | 0.58 |
| 200 kb | 97.40 / 94.96 / 95.75 | 6.12 | 96.89 / 93.41 / 93.16 | 0.54 |

- startle has the better F1 and starts at all nine lengths. pyrodigal is slightly more
  sensitive up to 20 kb (equal from 50 kb), and less precise.
- The translation table is right on 98.0% of the 500 bp fragments and all of
  those of 50 kb or more.
- Accuracy saturates with the size of the bank: `k` = 75 and `k` = 100 differ by about
  0.1 points on average.
- Self-training on a single contig lags even at 100–200 kb, so contigs adapt a
  bank model instead of training their own.
- In `c5ae25a`, 5′-open ORFs (`open_5p`) also evaluate internal start codons
  alongside the 5′-edge partial candidate, cutting false 5′-partial extensions
  on complete genes by 56–62% across 500 bp–20 kb fragments (e.g. `15.08% → 6.61%`
  at 500 bp vs `9.06%` for `pyrodigal`), raising 3′ sensitivity at every length
  (e.g. `96.00% → 96.96%` at 500 bp), and lifting verified start accuracy across
  all found complete genes at 500 bp from `78.06%` to `86.94%` while preserving
  >99.1% of genuine 5′-partials.

## Parallel scaling (64 CPUs)

Measured on a 64-CPU allocation of an AMD EPYC 9684X node (`startle` `ee08ece`,
compact binary `k=75` bank `.bank.bin.zst`, outputs verified SHA-256 identical
across all thread counts):

| Workload | Size | `-j 1` | `-j 16` | `-j 32` | `-j 48` | `-j 64` / `auto` | Peak Mb/s | Peak RSS (`-j 64`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Dir: 1,024 metagenomes (`--meta`) | 2.37 Gb | 268.5 s | 17.05 s (15.8×) | 8.66 s (31.0×) | 6.17 s (43.5×) | **4.94 s** (54.3×) | 479.8 | 1.32 GB |
| Single metagenome (`--meta`, 128k contigs) | 1.00 Gb | 111.6 s | 7.52 s (14.9×) | 4.08 s (27.4×) | 3.04 s (36.8×) | **2.74 s** (40.7×) | 364.9 | 1.93 GB |
| `pyrodigal -p meta` (same 1 Gb) | 1.00 Gb | 1,681.5 s | 118.8 s (14.2×) | 64.6 s (26.0×) | 48.1 s (35.0×) | 37.88 s (44.4×) | 26.4 | 14.27 GB |
| Dir: 512 GlobDB genomes (`.fa.gz`, `gff+faa+reports`) | 1.93 Gb | 319.1 s | 20.62 s (15.5×) | 11.05 s (28.9×) | 8.13 s (39.3×) | **7.34 s** (43.5×) | 263.3 | 5.50 GB |
| Dir: 4 skewed metagenomes (`400/200/100/50 Mb`) | 750 Mb | 84.6 s | 5.68 s (14.9×) | 3.12 s (27.1×) | 2.62 s (32.2×) | **2.24 s** (37.7×) | 334.3 | 1.72 GB |

- On the 1 Gb metagenome, `startle --meta` is **15.1× faster** than
  `pyrodigal -p meta` on 1 thread (`8.96` vs `0.59 Mb/s`) and **13.8× faster
  with 7.4× less RAM** on 64 threads (`2.74 s` / `1.93 GB` vs `37.9 s` /
  `14.3 GB`).
- Node-local I/O ceilings on the same scratch disk were `13.9 GB/s` (1 Gb plain
  FASTA read) and `5.67–7.20 GB/s` (512 `.fa.gz` parallel zlib decompression),
  so all runs remain compute- rather than I/O-bound.

## Translation table on MAGs

startle's `-g 11,4` (`a907587`: evidence from TGA readthrough) against Codetta on
the 30,415 SPIRE MAGs, with CheckM2 and kaci. Of the 28,897 MAGs that Codetta
calls table 11 or 4:

| Method | Disagree | Missed table 4 | False table 4 |
|---|---:|---:|---:|
| **startle `-g 11,4`** | 38 | 38 | 0 |
| kaci, without Codetta's excluded families | 45 | 37 | 8 |
| CheckM2 | 112 | 38 | 74 |
| kaci, as published | 117 | 37 | 80 |

- The missed table-4 calls are almost the same MAGs for every method, and rest on
  under 30 TGA columns in Codetta, against 100 or more for the 604 that all agree
  on: probably Codetta's errors.
- Of the 1,462 MAGs that Codetta calls table 25, startle calls 1,442 table 4,
  which has the same stops; it does not offer 25 in automatic mode.
- 220 MAGs are flagged `mixed_code`, 136 of them on weak evidence. Later versions
  flag fewer.
- CheckM's rule (table 4 if its coding density is more than 0.05 higher) cannot
  be fixed by moving the margin: real and false table-4 calls overlap. CheckM2's
  false calls are mostly on large, fragmented, contaminated MAGs.
- As published, kaci takes mitochondrial contigs in a bacterial bin for table 4.
  Leaving out the Pfam families that Codetta excludes fixes this.
- Both dog MAGs that CheckM2 puts in table 4 are *Anaerobiospirillum*, where
  Codetta and startle say 11. About a third of that genome is non-coding, and
  Prodigal fills it with short genes; reading TGA through lengthens them. startle's
  gene count (2,462) agrees with NCBI's for the species (2,473), not with
  Prodigal's (3,000).
- Loose ends: Codetta reads CGA/CGG as Trp in most Absconditabacterales, and
  TAA/TAG as Gln in spire_mag_01777877 and spire_mag_02165821 (eukaryotic?).

## CheckM2 on startle's genes

CheckM2 with startle's proteins against CheckM2 on its own Prodigal calls, same
translation table (startle `2997b21`, `-overlap`):

| | MAGs | Genes vs Prodigal (median) | Δ completeness (median / mean) | \|Δ\| > 10 | Δ contamination (median) | Quality tier changes |
|---|---:|---:|---|---:|---:|---:|
| SPIRE | 30,415 | 0.987× | −0.04 / −0.44 | 0.8% | 0.00 | 976 |
| Shanghai dogs | 2,676 | 0.992× | 0.00 / −0.03 | 0.1% | 0.00 | 35 |

- With a real gene model, CheckM2 hardly notices the change of gene caller. The
  largest changes are MAGs where it switches between its general and specific
  models.
- 406 SPIRE MAGs with extreme GC had over 1.2× Prodigal's gene count, as startle
  trained on the wrong frame. This is fixed in `f4cee7d`, after this run (mean 3′
  recall on the 40 worst: 40.5% → 96.9%).
- With startle also choosing the table, the saved CheckM2 results
  (`...-auto` in `checkm2_startle.tsv`) come from a version whose choice
  differs from CheckM2's on 20% of the SPIRE MAGs, nearly always wrongly. **Do not use them**; the rerun is pending.
- A gene finder without a model (`startle-longest`, first 3,754 SPIRE MAGs) does
  change the results: 1.4× the genes, −5.1 completeness on average, and 764 MAGs
  drop a quality tier. This matters for a fast mode.
- On an earlier model, *Alloprevotella* dog MAGs had 13–15% fewer genes than with
  Prodigal and lost 1.5 points of completeness. Not checked since.
