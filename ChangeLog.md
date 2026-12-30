# ChangeLog

Milestones of the benchmark, newest first. startle has its own `ChangeLog.md`.

## Unreleased

- Documentation split into `DATASETS.md` (data in use, with references),
  `RESULTS.md` (findings), `PLAN.md` (what is left) and this file.

## 2026-12-28

- Model banks built from GlobDB r232 (`globdb-fetch`, `bank`, `bank-status`),
  with held-out twins for the benchmark; `k`, weighting, GC window and prior
  swept. Recommended for startle v0.1: 75 models, GC window 0.08.

## 2026-12-23

- Metagenomic mode: fragment benchmark (`bench/fragments.py`) and the first
  clade-held-out bank, from 1,120 SPIRE MAGs (`bench/bank.py`).

## 2026-12-22

- startle's `-g 11,4` chooses the table from TGA readthrough: no false table 4 on
  28,255 SPIRE MAGs that Codetta calls 11 (CheckM2: 74).
- Repositories moved to the BigDataBiology organization.

## 2026-12-21

- Clean rerun of every tool. Earlier timings of the other tools were 1.3–2.3×
  too slow (busy machine); earlier speed claims are void.
- Reference-genome tasks no longer depend on the machine, so any part of the
  graph can run on a cluster.
- Report on the choice of translation table (`code-report`).

## 2026-12-20

- One task graph in two parts, `tools` and `startle`, replacing separate graphs
  for the reference genomes, SPIRE and ENA.
- SPIRE panel `D_HQ`; Codetta and kaci on all SPIRE MAGs; kaci can leave out the
  families that Codetta excludes.

## 2026-12-18

- SPIRE MAGs (panels C and D and the table-detection sets), CheckM2 on startle's
  genes, Codetta; Shanghai dog MAGs from ENA.

## 2026-12-17

- 23 reference genomes: *Synechocystis* (verified starts), *C. jejuni*, and eight
  more genomes with silver starts.

## 2026-12-15

- First version: five genomes with verified starts, evaluator, Jug graph and
  report; Prodigal, pyrodigal and Balrog. ORForise genomes and the first three
  silver genomes the same day.
- Split from startle into its own repository.
