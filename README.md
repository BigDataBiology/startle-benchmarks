# orf

A gene predictor for microbial genomes that aims to improve on Prodigal, and
the benchmark to measure it. See `GOALS.md`, `PLAN.md` and `design-notes.md`.

## Quick start

```bash
pixi install -e balrog   # Balrog's own environment (PyTorch, MMseqs2)
pixi run build    # build the Rust gene caller (startle/)
pixi run fetch    # download genomes and verified starts into external/
pixi run bench    # run the benchmark (run in several terminals for parallelism)
pixi run report   # print tables; also written to generated/reports/
pixi run test     # Python and Rust tests
```

## Where data lives

| Directory | What | In git? | Re-create with |
|---|---|---|---|
| `data/` | curated: genome manifest, pinned download sources (URL + SHA-256) for genomes and tool data | yes | — |
| `external/` | downloaded from outside (genomes, Balrog model weights); read-only for the benchmark | no | `pixi run fetch` |
| `generated/` | everything the benchmark produces (Jug stores, gene calls, reports) | no | `pixi run bench` |

Both `external/` and `generated/` can be deleted at any time, or replaced by
symlinks to another disk.
