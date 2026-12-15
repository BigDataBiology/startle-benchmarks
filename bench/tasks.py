"""Jug tasks. Inputs are read from external/; outputs are written to generated/."""

import os
from statistics import median

from jug import TaskGenerator

from . import evaluate, gff, impls, measure, paths, reference


@TaskGenerator
def load_reference(genome_id, genome_fna, reference_gff, verified_gff, silver_gff, table, code_version):
    """`code_version` (reference.VERSION) is there so that changing reference.py invalidates results."""
    return reference.load_reference(genome_id, genome_fna, reference_gff, verified_gff, table, silver_gff)


def _run(impl_name, version, genome_fna, table, out, stops=None):
    impl = impls.get(impl_name)
    current = impl.version()
    if current != version:
        raise RuntimeError(f'{impl_name} changed since the task graph was built '
                           f'({version} -> {current}); re-run jug')
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(out.name + '.tmp')
    m = measure.run(impl.argv(str(genome_fna), table, str(tmp), stops=stops),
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
    return str(out)


@TaskGenerator
def run_impl(impl_name, version, genome_id, genome_fna, table):
    out = paths.run_output(impl_name, version, genome_id)
    m = _run(impl_name, version, genome_fna, table, out)
    return {'impl': impl_name, 'version': version, 'genome_id': genome_id, 'mode': 'full',
            'gff': str(out), 'measure': m}


@TaskGenerator
def run_impl_oracle(impl_name, version, genome_id, genome_fna, table, stops):
    """Oracle-stop mode: the caller gets the stops (from write_stop_list) and
    chooses only the starts."""
    out = paths.run_output(impl_name, version, genome_id, mode='oracle')
    m = _run(impl_name, version, genome_fna, table, out, stops=stops)
    return {'impl': impl_name, 'version': version, 'genome_id': genome_id, 'mode': 'oracle',
            'gff': str(out), 'measure': m}


@TaskGenerator
def evaluate_run(run, ref, code_version):
    """`code_version` is evaluate.VERSION; see load_reference."""
    cds = gff.read_cds(run['gff'])
    m = evaluate.evaluate(cds, ref)
    meas = run['measure']
    return {'impl': run['impl'], 'version': run['version'], 'genome_id': run['genome_id'],
            'mode': run['mode'], **m,
            'wall_s': meas['wall_s'], 'cpu_s': meas['cpu_s'], 'maxrss_kib': meas['maxrss_kib']}


@TaskGenerator
def compare_runs(run_a, run_b, code_version):
    c = evaluate.compare(gff.read_cds(run_a['gff']), gff.read_cds(run_b['gff']))
    return {'genome_id': run_a['genome_id'], 'impl_a': run_a['impl'], 'impl_b': run_b['impl'], **c}


@TaskGenerator
def summarize(genomes, refs, metrics, comparisons):
    genome_rows = []
    for g, ref in zip(genomes, refs):
        genome_rows.append({**g, 'gc': ref.gc, 'n_seqs': len(ref.seq_lengths),
                            'genome_bp': sum(ref.seq_lengths.values()), **ref.stats})
    return {'genomes': genome_rows, 'metrics': metrics, 'comparisons': comparisons}


@TaskGenerator
def time_impl(impl_name, version, genome_id, genome_fna, table, reps=3):
    """Run `reps` times sequentially; report medians. Run with ONE worker only."""
    out = paths.timing_output(impl_name, version, genome_id)
    runs = [_run(impl_name, version, genome_fna, table, out) for _ in range(reps)]
    return {'impl': impl_name, 'version': version, 'genome_id': genome_id, 'reps': reps,
            'wall_s': median(r['wall_s'] for r in runs),
            'cpu_s': median(r['cpu_s'] for r in runs),
            'maxrss_kib': median(r['maxrss_kib'] for r in runs),
            'wall_s_all': [r['wall_s'] for r in runs]}
