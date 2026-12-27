"""Jugfile for building full and held-out GlobDB r232 metagenomic model banks
(bench/bank_graph.py).

Reads GlobDB r232 from `$GLOBDB_DIR` (mirror escape hatch) or
`external/collections/globdb_r232` (populated by `pixi run globdb-fetch`), and
writes outputs to `generated/bank_globdb_r232/` with Jug store
`generated/bank.jugdata`:

    pixi run bank
    pixi run bank-status

Optional `$BANK_CONFIG` JSON file overrides defaults (e.g. custom `k` or output
directory under `generated/`). Tasks can be filtered by `--name` when running
workers with distinct resource profiles (see `bench/bank_tasks.py`).
"""

from bench import bank_graph

results = bank_graph.build_graph(bank_graph.load_config())
