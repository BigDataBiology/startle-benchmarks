"""Jug tasks on the reference genomes (bench/graph.py), and `write_table`.
Inputs are read from external/; outputs are written to generated/. Paths
come in and go out relative to the repository root (`paths.relative`), so
that results hold on any machine; inputs may also be absolute (the timing
graph's)."""

import os
from statistics import median

import polars as pl
from jug import TaskGenerator

from . import evaluate, gff, impls, measure, paths, reference


@TaskGenerator
def load_reference(genome_id, genome_fna, reference_gff, verified_gff, silver_gff, table, code_version):
    """`code_version` (reference.VERSION) is there so that changing reference.py invalidates results."""
    def resolve(p):
        return None if p is None else paths.resolve(p)
    return reference.load_reference(genome_id, resolve(genome_fna), resolve(reference_gff), resolve(verified_gff),
                                    table, resolve(silver_gff))


def _run(impl_name, version, genome_fna, table, out, stops=None):
    impl = impls.get(impl_name)
    current = impl.version()
    if current != version:
        raise RuntimeError(f'{impl_name} changed since the task graph was built '
                           f'({version} -> {current}); re-run jug')
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(out.name + '.tmp')
    if stops is not None:
        stops = str(paths.resolve(stops))
    m = measure.run(impl.argv(str(paths.resolve(genome_fna)), table, str(tmp), stops=stops),
                    stderr_path=out.with_name(out.stem + '.stderr'))
    if m['returncode'] != 0:
        raise RuntimeError(f'{impl_name} failed (exit {m["returncode"]}): {m["stderr_tail"]}')
    os.replace(tmp, out)
    return m


@TaskGenerator
def write_stop_list(ref, code_version):
    """The oracle-stop list of one genome; returns its path.

    `code_version` is reference.VERSION, so changing reference.py rewrites it.
    """
    out = paths.stop_list(ref.genome_id, code_version)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(out.name + '.tmp')
    reference.write_stop_list(ref, tmp)
    os.replace(tmp, out)
    return paths.relative(out)


def _run_full(impl_name, version, genome_id, genome_fna, table):
    out = paths.run_output(impl_name, version, genome_id)
    m = _run(impl_name, version, genome_fna, table, out)
    return {'impl': impl_name, 'version': version, 'genome_id': genome_id, 'mode': 'full',
            'gff': paths.relative(out), 'measure': m}


def _run_oracle(impl_name, version, genome_id, genome_fna, table, stops):
    """Oracle-stop mode: the caller gets the stops (from write_stop_list) and
    chooses only the starts."""
    out = paths.run_output(impl_name, version, genome_id, mode='oracle')
    m = _run(impl_name, version, genome_fna, table, out, stops=stops)
    return {'impl': impl_name, 'version': version, 'genome_id': genome_id, 'mode': 'oracle',
            'gff': paths.relative(out), 'measure': m}


# The other tools' runs (bench/jug_tools.py) and startle's (bench/jug_startle.py)
# are separate tasks (the same code, under another task name), so that each
# kind can be found and invalidated on its own, e.g. `jug invalidate --name
# 'bench.tasks.run_startle*'`. Their evaluations follow, as dependent tasks.
# No tool other than startle takes a stop list.

@TaskGenerator
def run_impl(impl_name, version, genome_id, genome_fna, table):
    return _run_full(impl_name, version, genome_id, genome_fna, table)


@TaskGenerator
def run_startle(impl_name, version, genome_id, genome_fna, table):
    return _run_full(impl_name, version, genome_id, genome_fna, table)


@TaskGenerator
def run_startle_oracle(impl_name, version, genome_id, genome_fna, table, stops):
    return _run_oracle(impl_name, version, genome_id, genome_fna, table, stops)


@TaskGenerator
def evaluate_run(run, ref, code_version):
    """`code_version` is evaluate.VERSION; see load_reference."""
    cds = gff.read_cds(paths.resolve(run['gff']))
    m = evaluate.evaluate(cds, ref)
    meas = run['measure']
    return {'impl': run['impl'], 'version': run['version'], 'genome_id': run['genome_id'],
            'mode': run['mode'], **m,
            'wall_s': meas['wall_s'], 'cpu_s': meas['cpu_s'], 'maxrss_kib': meas['maxrss_kib']}


@TaskGenerator
def compare_runs(run_a, run_b, code_version):
    c = evaluate.compare(gff.read_cds(paths.resolve(run_a['gff'])), gff.read_cds(paths.resolve(run_b['gff'])))
    return {'genome_id': run_a['genome_id'], 'impl_a': run_a['impl'], 'impl_b': run_b['impl'], **c}


@TaskGenerator
def summarize(genomes, refs, metrics, comparisons):
    genome_rows = []
    for g, ref in zip(genomes, refs):
        genome_rows.append({**g, 'gc': ref.gc, 'n_seqs': len(ref.seq_lengths),
                            'genome_bp': sum(ref.seq_lengths.values()), **ref.stats})
    return {'genomes': genome_rows, 'metrics': metrics, 'comparisons': comparisons}


def _time(impl_name, version, genome_id, genome_fna, table, reps):
    """Run `reps` times sequentially; report medians. Run with ONE worker only.

    The timing tasks take `measure_version` (measure.VERSION), so that a
    change in what is measured redoes them. The run tasks do not: their
    measurements are taken under contention and only informative, and
    redoing them would rerun Balrog."""
    out = paths.timing_output(impl_name, version, genome_id)
    runs = [_run(impl_name, version, genome_fna, table, out) for _ in range(reps)]
    return {'impl': impl_name, 'version': version, 'genome_id': genome_id, 'reps': reps,
            'wall_s': median(r['wall_s'] for r in runs),
            'cpu_s': median(r['cpu_s'] for r in runs),
            'maxrss_kib': median(r['maxrss_kib'] for r in runs),
            'wall_s_all': [r['wall_s'] for r in runs]}


@TaskGenerator
def time_impl(impl_name, version, genome_id, genome_fna, table, measure_version, reps=3):
    return _time(impl_name, version, genome_id, genome_fna, table, reps)


@TaskGenerator
def time_startle(impl_name, version, genome_id, genome_fna, table, measure_version, reps=3):
    return _time(impl_name, version, genome_id, genome_fna, table, reps)


def time_task(impl_name, version, genome_id, genome_fna, table):
    """The timing task of one implementation: `time_startle` for startle
    variants, `time_impl` for the other tools."""
    task = time_startle if impls.is_startle(impl_name) else time_impl
    return task(impl_name, version, genome_id, genome_fna, table, measure.VERSION)


@TaskGenerator
def write_table(rows: list[list[dict]], group: str, name: str) -> str:
    """Concatenate batch results into `paths.results_table(group, name)`; return its path (relative)."""
    out = paths.results_table(group, name)
    out.parent.mkdir(parents=True, exist_ok=True)
    # All rows' keys: callers report different columns (e.g. -g auto adds densities).
    pl.DataFrame([r for batch in rows for r in batch], infer_schema_length=None).write_csv(out, separator='\t')
    return paths.relative(out)
