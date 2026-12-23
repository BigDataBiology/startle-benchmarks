"""Score any startle binary on the benchmark genomes, outside Jug.

A development loop, not the benchmark: it runs a given binary (for example a
build in another worktree) with given arguments on each genome, in full mode
and, where there are verified or silver starts, in oracle-stop mode, and
prints the evaluator's main metrics as it goes. Nothing is cached, nothing
needs registering in `impls.py`, and the benchmark's binary and Jug stores
are not touched, so it can run while the benchmark does. The metrics are
the benchmark's own (`reference.load_reference`, `reference.write_stop_list`,
`evaluate.evaluate`); times are single wall-clock runs, not measurements.

    pixi run quickscore BINARY [--model MODEL] [--args '...'] [GENOME_ID ...]

Outputs go to generated/quickscore/.
"""

import argparse
import hashlib
import os
import shlex
import subprocess
import sys
import time

from . import datasets, evaluate, gff, paths, reference

COLUMNS = ['genome', 'mode', 'n_pred', 'sens3', 'prec3', 'start_acc', 'v:long', 'v:short', 'silver_acc', 'secs']


def _pct(x) -> str:
    return '-' if x is None or x != x else f'{100 * x:.1f}'


def row(genome_id: str, mode: str, m: dict, secs: float) -> list[str]:
    """One output line from `evaluate.evaluate`'s metrics."""
    return [genome_id, mode, str(m['n_pred']), _pct(m['sens_3p']), _pct(m['prec_3p']), _pct(m['start_acc']),
            str(m.get('verified_start_too_long', '-')) if m.get('n_verified') else '-',
            str(m.get('verified_start_too_short', '-')) if m.get('n_verified') else '-',
            _pct(m.get('silver_start_acc')), f'{secs:.1f}']


def label(binary: str, args: list[str]) -> str:
    """Output directory name: the arguments and a hash of the binary."""
    with open(binary, 'rb') as f:
        h = hashlib.sha256(f.read()).hexdigest()[:12]
    return '_'.join([*(a.lstrip('-') for a in args), h]) if args else h


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog='python -m bench.quickscore', description=__doc__.split('\n\n')[0])
    p.add_argument('binary', help='startle binary to run')
    p.add_argument('--model', help='passed as --model MODEL')
    p.add_argument('--args', default='', help='further arguments for the binary, as one shell-quoted string')
    p.add_argument('genomes', nargs='*', help='genome IDs (default: all in the manifest)')
    a = p.parse_args(argv)

    extra = (['--model', a.model] if a.model else []) + shlex.split(a.args)
    genomes = datasets.load_manifest()
    unknown = set(a.genomes) - {g.genome_id for g in genomes}
    if unknown:
        p.error(f'unknown genome(s): {", ".join(sorted(unknown))}')
    if a.genomes:
        genomes = [g for g in genomes if g.genome_id in a.genomes]
    datasets.require_downloaded(genomes)
    sources = datasets.load_sources()
    lab = label(a.binary, extra)

    print('\t'.join(COLUMNS), flush=True)
    for g in genomes:
        files = datasets.genome_files(g.genome_id, sources)
        ref = reference.load_reference(g.genome_id, files.genome, files.reference, files.verified,
                                       g.translation_table, files.silver)
        modes = {'full': []}
        if files.verified is not None or files.silver is not None:
            stops = paths.quickscore_stop_list(g.genome_id, reference.VERSION)
            stops.parent.mkdir(parents=True, exist_ok=True)
            tmp = stops.with_name(stops.name + f'.{os.getpid()}.tmp')
            reference.write_stop_list(ref, tmp)
            os.replace(tmp, stops)
            modes['oracle'] = ['--stops', str(stops)]
        for mode, mode_args in modes.items():
            out = paths.quickscore_output(lab, g.genome_id, mode)
            out.parent.mkdir(parents=True, exist_ok=True)
            argv_run = [a.binary, 'predict', '-i', str(files.genome), '-o', str(out), '-g', str(g.translation_table),
                        *extra, *mode_args]
            t = time.monotonic()
            r = subprocess.run(argv_run, stderr=subprocess.PIPE, text=True)
            secs = time.monotonic() - t
            if r.returncode != 0:
                print(f'{g.genome_id} {mode}: exit {r.returncode}: {r.stderr.strip()[-500:]}', file=sys.stderr)
                return 1
            m = evaluate.evaluate(gff.read_cds(out), ref)
            print('\t'.join(row(g.genome_id, mode, m, secs)), flush=True)
    return 0


if __name__ == '__main__':
    sys.exit(main())
