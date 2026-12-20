"""Run Codetta on one genome, reproducibly. Standalone: run with the `codetta`
pixi environment's Python (see bench/codetta.py), not the benchmark's.

Codetta is our fork (github.com/luispedro/codetta, pinned in
data/tool_sources.tsv), which adds `--hmmer_dir` (HMMER from the pixi
environment, not a build bundled with Codetta), `--seed` (Codetta shuffles
codon observations with `random`) and `--jobs` (hmmscan batches run in
parallel, one thread each; a failed batch is an error). Codetta writes a
cache into its resource directory, so that is prepared once
(`--prepare-resources`) under generated/.

    python codetta_run.py --codetta SRC --hmmer-bin BIN --resources DIR [--seed N] [--jobs N] GENOME OUTPUT WORKDIR
    python codetta_run.py --codetta SRC --hmmer-bin BIN --resources DIR --prepare-resources PFAM_DIR
"""

import argparse
import gzip
import os
import shutil
import subprocess
import sys
from pathlib import Path

PROFILES = 'Pfam-A_enone.hmm'


def prepare_resources(src: Path, hmmer_bin: Path, resources: Path, pfam: Path) -> None:
    """Resource directory: Codetta's exclusion lists and the Pfam profiles
    (linked), pressed if the download is not, and Codetta's emissions cache."""
    resources.mkdir(parents=True, exist_ok=True)
    for f in sorted((src / 'resources').iterdir()):
        _link(f, resources / f.name)
    hmm = sorted(pfam.rglob(PROFILES))
    if len(hmm) != 1:
        raise SystemExit(f'Expected one {PROFILES} under {pfam}, got {hmm}')
    for f in sorted(hmm[0].parent.glob(PROFILES + '*')):
        _link(f, resources / f.name)
    if not (resources / (PROFILES + '.h3m')).exists():
        subprocess.run([str(hmmer_bin / 'hmmpress'), str(resources / PROFILES)], check=True)
    sys.dont_write_bytecode = True   # nothing written into the source (external/)
    sys.path.insert(0, str(src))
    import codetta   # noqa: E402  (Codetta's own module)
    codetta.initialize_globals()
    codetta.initialize_emissions_dict(str(resources), PROFILES, None)


def run(src: Path, hmmer_bin: Path, resources: Path, seed: int, jobs: int, genome: Path, output: Path,
        workdir: Path) -> None:
    if workdir.exists():
        shutil.rmtree(workdir)
    workdir.mkdir(parents=True)
    # Codetta reads plain FASTA only.
    fna = workdir / 'genome.fna'
    opener = gzip.open if genome.name.endswith('.gz') else open
    with opener(genome, 'rb') as fin, open(fna, 'wb') as fout:
        shutil.copyfileobj(fin, fout)
    tmp = output.with_name(output.name + '.tmp')
    if tmp.exists():
        tmp.unlink()   # Codetta appends to its inference file
    subprocess.run([sys.executable, '-B', str(src / 'codetta.py'), str(fna),
                    '--align_output', str(workdir / 'genome'), '--inference_output', str(tmp),
                    '--resource_directory', str(resources), '--hmmer_dir', str(hmmer_bin),
                    '--seed', str(seed), '--jobs', str(jobs)], check=True)
    os.replace(tmp, output)
    shutil.rmtree(workdir)


def _link(target: Path, link: Path) -> None:
    if link.is_symlink() or link.exists():
        link.unlink()
    link.symlink_to(target.resolve())


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--codetta', type=Path, required=True, help="Codetta's source directory")
    p.add_argument('--hmmer-bin', type=Path, required=True)
    p.add_argument('--resources', type=Path, required=True)
    p.add_argument('--seed', type=int, default=0)
    p.add_argument('--jobs', type=int, default=1, help='hmmscan batches at once (results do not depend on it)')
    p.add_argument('--prepare-resources', type=Path, metavar='PFAM_DIR')
    p.add_argument('genome', type=Path, nargs='?')
    p.add_argument('output', type=Path, nargs='?')
    p.add_argument('workdir', type=Path, nargs='?')
    a = p.parse_args()
    if a.prepare_resources:
        prepare_resources(a.codetta, a.hmmer_bin, a.resources, a.prepare_resources)
        return
    if not (a.genome and a.output and a.workdir):
        p.error('GENOME, OUTPUT and WORKDIR are required')
    run(a.codetta, a.hmmer_bin, a.resources, a.seed, a.jobs, a.genome, a.output, a.workdir)


if __name__ == '__main__':
    main()
