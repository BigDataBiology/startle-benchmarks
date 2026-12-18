"""Run Codetta (v2.0) on one genome, reproducibly. Standalone: run with the
`codetta` pixi environment's Python (see bench/codetta.py), not the
benchmark's.

Codetta finds HMMER at `<its script dir>/hmmer-3.3.2/bin`, and writes a
cache into its resource directory. So each run uses a private copy of
Codetta's scripts in its work directory, with `hmmer-3.3.2/bin` linked to
the given HMMER, and a resource directory prepared once
(`--prepare-resources`) under generated/. Codetta shuffles codon lines with
an unseeded `random`; this seeds it.

    python codetta_run.py --codetta SRC --hmmer-bin BIN --resources DIR --seed N GENOME OUTPUT WORKDIR
    python codetta_run.py --codetta SRC --hmmer-bin BIN --resources DIR --prepare-resources PFAM_DIR
"""

import argparse
import gzip
import os
import random
import runpy
import shutil
import subprocess
import sys
from pathlib import Path

PROFILES = 'Pfam-A_enone.hmm'


def private_codetta(src: Path, hmmer_bin: Path, dest: Path) -> Path:
    """A copy of Codetta's scripts in ``dest`` whose `hmmer-3.3.2/bin` is ``hmmer_bin``."""
    dest.mkdir(parents=True, exist_ok=True)
    for f in src.glob('*.py'):
        shutil.copy2(f, dest / f.name)
    (dest / 'hmmer-3.3.2').mkdir(exist_ok=True)
    link = dest / 'hmmer-3.3.2' / 'bin'
    if link.is_symlink() or link.exists():
        link.unlink()
    link.symlink_to(hmmer_bin)
    return dest


def run_codetta(codetta_dir: Path, args: list[str], seed: int) -> None:
    sys.path.insert(0, str(codetta_dir))
    random.seed(seed)
    sys.argv = [str(codetta_dir / 'codetta.py'), *args]
    try:
        runpy.run_path(str(codetta_dir / 'codetta.py'), run_name='__main__')
    except SystemExit as e:   # codetta.py ends with sys.exit(main())
        if e.code not in (None, 0):
            raise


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
    codetta_dir = private_codetta(src, hmmer_bin, resources.parent / 'codetta-init')
    sys.path.insert(0, str(codetta_dir))
    import codetta   # noqa: E402  (Codetta's own module)
    codetta.initialize_globals()
    codetta.initialize_emissions_dict(str(resources), PROFILES)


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
    if a.workdir.exists():
        shutil.rmtree(a.workdir)
    a.workdir.mkdir(parents=True)
    codetta_dir = private_codetta(a.codetta, a.hmmer_bin, a.workdir / 'codetta')
    # Codetta reads plain FASTA only.
    fna = a.workdir / 'genome.fna'
    opener = gzip.open if a.genome.name.endswith('.gz') else open
    with opener(a.genome, 'rb') as fin, open(fna, 'wb') as fout:
        shutil.copyfileobj(fin, fout)
    tmp = a.output.with_name(a.output.name + '.tmp')
    if tmp.exists():
        tmp.unlink()   # Codetta appends to its inference file
    run_codetta(codetta_dir, [str(fna), '--align_output', str(a.workdir / 'genome'),
                              '--inference_output', str(tmp),
                              '--resource_directory', str(a.resources)], a.seed)
    os.replace(tmp, a.output)
    shutil.rmtree(a.workdir)


if __name__ == '__main__':
    main()
