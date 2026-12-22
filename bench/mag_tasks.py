"""Jug tasks on the MAGs of a collection (bench/mags.py: SPIRE, ENA studies):
CheckM2 on its own Prodigal calls (bench/jug_tools.py), and startle's
automatic translation-table choice and CheckM2 on startle's calls
(bench/jug_startle.py).

Each task takes a batch of MAGs, by collection and IDs (paths are resolved
when it runs): one process start per MAG is cheap for startle, but CheckM2
should see many genomes at once, since its DIAMOND search runs on all of them
together. Working files go to `paths.mag_batch_dir`, named from every task
argument; versions are explicit arguments, as in bench/tasks.py. Startle runs
from kept builds (`impls.startle_build`), chosen by the version each task
takes.
"""

import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import polars as pl
from jug import TaskGenerator

from . import codes, datasets, gff, impls, mags, paths, seqio

# startle choosing the table itself (`-g 11,4`; `-g auto` before startle 587c85c).
# Since startle eb51adb it chooses from the TGA readthrough of its table-11
# call (Bayes factors; table 4 called only if chosen), and flags genomes where
# only part of the contigs read TGA through (`mixed_code`).
CHOOSE_TABLE = '11,4'
AUTO_COMMENT = re.compile(r'^# startle: translation table (\d+) chosen from 11,4: (.*)$')
AUTO_STRETCHES = ['tga', 'taa_tag', 'tgg']
AUTO_FLOAT_FIELDS = ['ln_bf_4', 'ln_bf_mixed', 'mixed_share_4', 'taa_tag_kappa', 'tgg_kappa', 'density_11', 'density_4']

# The columns of CheckM2's quality_report.tsv that are kept (those that exist:
# with --genes, it reports no table, coding density or contig statistics).
CHECKM2_COLUMNS = ['Name', 'Completeness', 'Contamination', 'Completeness_Model_Used',
                   'Translation_Table_Used', 'Coding_Density', 'Average_Gene_Length',
                   'Total_Coding_Sequences']


def parse_auto_comment(gff_path) -> dict:
    """startle's `-g 11,4` choice from the comments after the GFF header: the
    table; in its table-11 call, the stretches after TGA ends, after TAA/TAG
    ends and after internal TGG codons, and how many coding continues past
    (`tga_n`, `tga_continues`, `taa_tag_n`, ..., `tgg_continues`); the Bayes
    factors against table 11 (`ln_bf_4`, `ln_bf_mixed`), `mixed_share_4`,
    the concentrations of the two controls' rates across contigs
    (`taa_tag_kappa`, `tgg_kappa`: smaller, more spread; None before startle
    a907587), both coding densities (`density_4` None if table 4 was not called) and
    whether the genome was flagged `mixed_code`."""
    out = None
    with open(gff_path) as f:
        for line in f:
            if not line.startswith('#'):
                break
            if line.startswith('# startle: flag mixed_code:') and out is not None:
                out['mixed_code'] = True
            m = AUTO_COMMENT.match(line)
            if m:
                fields = dict(kv.split('=', 1) for kv in m.group(2).split())
                out = {'table': int(m.group(1)), 'mixed_code': False}
                for k in AUTO_STRETCHES:
                    cont, n = fields[f'{k}_continues'].split('/')
                    out[f'{k}_n'], out[f'{k}_continues'] = int(n), int(cont)
                for k in AUTO_FLOAT_FIELDS:
                    # The kappas are absent before startle a907587.
                    v = fields.get(k, 'NA')
                    out[k] = None if v == 'NA' else float(v)
    if out is None:
        raise ValueError(f'No automatic-table comment in {gff_path}')
    return out


def _startle(mag: Path, out: Path, table, model: str, version: str) -> None:
    argv = [str(impls.startle_build(version)), '-i', str(mag), '-o', str(out), '-g', str(table), '--model', model]
    p = subprocess.run(argv, capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(f'startle failed on {mag.name} (exit {p.returncode}): {p.stderr[-2000:]}')


def _mags(collection: str, genome_ids) -> dict[str, Path]:
    have = mags.downloaded(collection)
    return {g: have[g] for g in genome_ids}


@TaskGenerator
def startle_auto(collection: str, model: str, version: str, batch: str, genome_ids: list[str]) -> list[dict]:
    """Run `startle -g 11,4 --model <model>` on each MAG; return its choice and
    its evidence (`parse_auto_comment`). The GFFs are not kept."""
    d = paths.mag_batch_dir(collection, f'auto-{model}', version, batch)
    d.mkdir(parents=True, exist_ok=True)
    rows = []
    for gid, mag in _mags(collection, genome_ids).items():
        out = d / f'{gid}.gff'
        _startle(mag, out, CHOOSE_TABLE, model, version)
        rows.append({'genome_id': gid, 'model': model, **parse_auto_comment(out)})
        out.unlink()
    return rows


def write_proteins(fna: Path, gff_path: Path, table: int, out: Path) -> int:
    """Translate the CDS of a GFF into a protein FASTA as Prodigal writes it
    (complete genes start with M, a stop is written as '*'); return the
    number of proteins."""
    seqs = seqio.read_fasta(fna)
    n = 0
    tmp = out.with_name(out.name + '.tmp')
    with open(tmp, 'w') as f:
        for i, c in enumerate(gff.read_cds(gff_path)):
            nt = seqio.extract(seqs[c.seqid], c.left, c.right, c.strand)
            aa = codes.translate(nt, table, complete_start=not c.start_partial)
            f.write(f'>{c.seqid}_{i + 1} # {c.left} # {c.right} # {c.strand}\n{aa}\n')
            n += 1
    os.replace(tmp, out)
    return n


def checkm2_version() -> str:
    prefix = impls._pixi_env_prefix('checkm2')
    v = {pkg: impls._conda_version(prefix, pkg) for pkg in ('checkm2', 'scikit-learn', 'diamond', 'prodigal')}
    return (f'{v["checkm2"]}+db.{datasets.tool_source("checkm2_db").sha256[:8]}'
            f'+sklearn.{v["scikit-learn"]}+diamond.{v["diamond"]}+prodigal.{v["prodigal"]}')


def _checkm2_database() -> Path:
    dmnd = sorted(datasets.tool_repo('checkm2_db').rglob('*.dmnd'))
    if len(dmnd) != 1:
        raise RuntimeError(f'Expected one .dmnd file in the CheckM2 database, got {dmnd}')
    return dmnd[0]


def checkm2_threads() -> int:
    """Threads per CheckM2 run: $CHECKM2_THREADS, else 14. Read when the
    task runs, not passed as an argument, so that it does not change task
    hashes (results are the same on any number of threads)."""
    return int(os.environ.get('CHECKM2_THREADS', '14'))


def _checkm2(inputs: list[str], workdir: Path, genes: bool, threads: int | None = None) -> pl.DataFrame:
    if threads is None:
        threads = checkm2_threads()
    prefix = Path(impls._pixi_env_prefix('checkm2'))
    out = workdir / 'checkm2'
    shutil.rmtree(out, ignore_errors=True)
    # A short temporary directory (system default, or $TMPDIR): CheckM2's
    # multiprocessing manager puts a socket there, and a path under
    # generated/ is too long for AF_UNIX. CheckM2 also unpacks the MAGs there.
    with tempfile.TemporaryDirectory(prefix='checkm2-') as tmp:
        report = _run_checkm2(prefix, inputs, out, tmp, workdir, genes, threads)
    return report.select([c for c in CHECKM2_COLUMNS if c in report.columns])


def _run_checkm2(prefix: Path, inputs: list[str], out: Path, tmp: str, workdir: Path, genes: bool,
                 threads: int) -> pl.DataFrame:
    argv = ['env', f'PATH={prefix / "bin"}:{os.environ["PATH"]}', 'PYTHONPATH=', 'PYTHONNOUSERSITE=1',
            str(prefix / 'bin' / 'checkm2'), 'predict', '--threads', str(threads),
            '--database_path', str(_checkm2_database()), '--tmpdir', str(tmp),
            '--remove_intermediates', '--force', '-o', str(out)]
    if genes:
        argv += ['--genes', '-x', 'faa']
    argv += ['-i', *inputs]
    with open(workdir / 'checkm2.log', 'w') as log:
        p = subprocess.run(argv, stdout=log, stderr=subprocess.STDOUT)
    if p.returncode != 0:
        raise RuntimeError(f'checkm2 failed (exit {p.returncode}); see {workdir / "checkm2.log"}')
    return pl.read_csv(out / 'quality_report.tsv', separator='\t', infer_schema_length=None)


def _report_rows(report: pl.DataFrame, genome_ids: list[str], caller: str) -> list[dict]:
    names = set(report['Name'])
    missing = [g for g in genome_ids if g not in names]
    if missing:
        raise RuntimeError(f'CheckM2 reported no result for {len(missing)} MAGs, e.g. {missing[:3]}')
    return report.rename({'Name': 'genome_id'}).with_columns(caller=pl.lit(caller)).to_dicts()


def _check_checkm2(version: str) -> None:
    if checkm2_version() != version:
        raise RuntimeError('CheckM2 changed since the task graph was built; re-run jug')


def _named_inputs(mags: dict[str, Path], d: Path) -> list[str]:
    """CheckM2 names each genome after its file, so a MAG whose file is not
    `<genome_id>.fa.gz` is linked under that name in `d/mags/`."""
    if all(path.name == f'{gid}.fa.gz' for gid, path in mags.items()):
        return [str(path) for path in mags.values()]
    links = d / 'mags'
    shutil.rmtree(links, ignore_errors=True)
    links.mkdir(parents=True)
    for gid, path in mags.items():
        (links / f'{gid}.fa.gz').symlink_to(path.resolve())
    return [str(links / f'{gid}.fa.gz') for gid in mags]


def run_checkm2_prodigal(mags: dict[str, Path], d: Path) -> list[dict]:
    """CheckM2 on its own Prodigal calls of ``mags`` (genome ID -> gzipped
    FASTA), working in ``d``."""
    d.mkdir(parents=True, exist_ok=True)
    report = _checkm2(_named_inputs(mags, d), d, genes=False)
    shutil.rmtree(d / 'mags', ignore_errors=True)
    return _report_rows(report, list(mags), 'prodigal')


def run_checkm2_startle(mags: dict[str, Path], model: str, startle_version: str, d: Path,
                        baseline: list[dict]) -> list[dict]:
    """CheckM2 on startle's proteins, each MAG under the table CheckM2 chose
    for it in ``baseline``."""
    faa_dir = d / 'proteins'
    shutil.rmtree(faa_dir, ignore_errors=True)
    faa_dir.mkdir(parents=True)
    tables = {}
    for r in baseline:
        gid, table = r['genome_id'], int(r['Translation_Table_Used'])
        gff_path = d / f'{gid}.gff'
        _startle(mags[gid], gff_path, table, model, startle_version)
        n = write_proteins(mags[gid], gff_path, table, faa_dir / f'{gid}.faa')
        gff_path.unlink()
        tables[gid] = (table, n)
    report = _checkm2([str(faa_dir)], d, genes=True)
    rows = _report_rows(report, list(tables), f'startle-{model}')
    for r in rows:
        # With --genes CheckM2 reports no gene count: ours.
        r['Translation_Table_Used'], r['Total_Coding_Sequences'] = tables[r['genome_id']]
    shutil.rmtree(faa_dir)
    return rows


def run_checkm2_startle_auto(mags: dict[str, Path], model: str, startle_version: str, d: Path) -> list[dict]:
    """CheckM2 on startle's proteins, startle choosing the table (`-g 11,4`)."""
    faa_dir = d / 'proteins'
    shutil.rmtree(faa_dir, ignore_errors=True)
    faa_dir.mkdir(parents=True)
    auto = {}
    for gid, mag in mags.items():
        gff_path = d / f'{gid}.gff'
        _startle(mag, gff_path, CHOOSE_TABLE, model, startle_version)
        choice = parse_auto_comment(gff_path)
        n = write_proteins(mag, gff_path, choice['table'], faa_dir / f'{gid}.faa')
        gff_path.unlink()
        # With --genes CheckM2 reports no gene count: ours.
        auto[gid] = {'Translation_Table_Used': choice['table'], 'Total_Coding_Sequences': n,
                     **{k: choice[k] for k in ('mixed_code', 'ln_bf_4', 'ln_bf_mixed', 'density_11', 'density_4')}}
    report = _checkm2([str(faa_dir)], d, genes=True)
    rows = _report_rows(report, list(mags), f'startle-{model}-auto')
    for r in rows:
        r.update(auto[r['genome_id']])
    shutil.rmtree(faa_dir)
    return rows


@TaskGenerator
def checkm2_prodigal(collection: str, version: str, batch: str, genome_ids: list[str]) -> list[dict]:
    """CheckM2 as everyone runs it: its own Prodigal calls, table chosen by its rule."""
    _check_checkm2(version)
    d = paths.mag_batch_dir(collection, 'checkm2-prodigal', version, batch)
    return run_checkm2_prodigal(_mags(collection, genome_ids), d)


@TaskGenerator
def checkm2_startle(collection: str, model: str, startle_version: str, version: str, batch: str,
                    baseline: list[dict]) -> list[dict]:
    """CheckM2 on startle's proteins (`--genes`), each MAG called and translated
    under the table CheckM2 chose for it in `baseline` (its Prodigal run), so
    that only the gene calls differ."""
    _check_checkm2(version)
    d = paths.mag_batch_dir(collection, f'checkm2-startle-{model}', f'{version}+startle.{startle_version}', batch)
    return run_checkm2_startle(_mags(collection, [r['genome_id'] for r in baseline]), model, startle_version, d,
                               baseline)


@TaskGenerator
def checkm2_startle_auto(collection: str, model: str, startle_version: str, version: str, batch: str,
                         genome_ids: list[str]) -> list[dict]:
    """CheckM2 on startle's proteins (`--genes`) with startle choosing the
    table itself (`-g 11,4`): startle as a user would run it, table choice
    and gene calls together. Independent of the Prodigal run. Each row also
    has startle's choice and coding densities."""
    _check_checkm2(version)
    d = paths.mag_batch_dir(collection, f'checkm2-startle-auto-{model}', f'{version}+startle.{startle_version}',
                            batch)
    return run_checkm2_startle_auto(_mags(collection, genome_ids), model, startle_version, d)
