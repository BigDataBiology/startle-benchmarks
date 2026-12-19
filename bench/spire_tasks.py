"""Jug tasks of bench/jug_spire.py: startle's automatic translation-table
choice and CheckM2 on the downloaded SPIRE MAGs.

Startle runs from kept builds (`impls.startle_build`), chosen by the version
each task takes, so one graph can use several startle builds.

Each task takes a batch of MAGs (one process start per MAG is cheap for
startle, but CheckM2 should see many genomes at once: its DIAMOND search runs
on all of them together). Outputs go to `paths.spire_batch_dir`, named from
every task argument; versions are explicit arguments, as in bench/tasks.py.
"""

import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import polars as pl
from jug import TaskGenerator

from . import codes, datasets, gff, impls, paths, seqio

AUTO_COMMENT = re.compile(r'^# startle: translation table (\d+) chosen automatically '
                          r'\(coding density: table 11 ([0-9.]+), table 4 ([0-9.]+)\)')

# The columns of CheckM2's quality_report.tsv that are kept (those that exist:
# with --genes, it reports no table, coding density or contig statistics).
CHECKM2_COLUMNS = ['Name', 'Completeness', 'Contamination', 'Completeness_Model_Used',
                   'Translation_Table_Used', 'Coding_Density', 'Average_Gene_Length',
                   'Total_Coding_Sequences']


def downloaded_mags(panels=None, exclude=None) -> list[str]:
    """The selected MAGs that are downloaded (pinned and present), sorted;
    with ``panels``, only those in any of these panels, and with ``exclude``,
    none in any of those."""
    from . import spire
    ids = sorted(g for g in spire.load_pins() if paths.spire_mag(g).exists())
    if not ids:
        raise SystemExit('No SPIRE MAGs downloaded: run `pixi run spire-fetch`')
    if panels is None and exclude is None:
        return ids
    sel = pl.read_csv(paths.SPIRE_SELECTION, separator='\t', columns=['genome_id', 'panels'])
    tags = {g: set(p.split(',')) for g, p in sel.iter_rows()}
    return [g for g in ids
            if (panels is None or tags[g] & set(panels))
            and (exclude is None or not tags[g] & set(exclude))]


def batches(ids: list[str], size: int):
    """(name, ids) per batch of ``size``; the name spans the batch's first and last IDs."""
    for i in range(0, len(ids), size):
        yield f'{ids[i]}..{ids[min(i + size, len(ids)) - 1]}', ids[i:i + size]


def parse_auto_comment(gff_path) -> tuple[int, float, float]:
    """(table, density under 11, density under 4) from startle's `-g auto` comment."""
    with open(gff_path) as f:
        for line in f:
            m = AUTO_COMMENT.match(line)
            if m:
                return int(m.group(1)), float(m.group(2)), float(m.group(3))
            if not line.startswith('#'):
                break
    raise ValueError(f'No automatic-table comment in {gff_path}')


def _check_startle(version):
    """The kept build of this version exists and hashes to it."""
    impls.startle_build(version)


def _startle(mag: Path, out: Path, table, model: str, version: str) -> None:
    argv = [str(impls.startle_build(version)), '-i', str(mag), '-o', str(out), '-g', str(table), '--model', model]
    p = subprocess.run(argv, capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(f'startle failed on {mag.name} (exit {p.returncode}): {p.stderr[-2000:]}')


@TaskGenerator
def startle_auto(model: str, version: str, batch: str, genome_ids: list[str]) -> list[dict]:
    """Run `startle -g auto --model <model>` on each MAG; return its choice and
    both coding densities. The GFFs are not kept."""
    _check_startle(version)
    d = paths.spire_batch_dir(f'auto-{model}', version, batch)
    d.mkdir(parents=True, exist_ok=True)
    rows = []
    for gid in genome_ids:
        out = d / f'{gid}.gff'
        _startle(paths.spire_mag(gid), out, 'auto', model, version)
        table, d11, d4 = parse_auto_comment(out)
        rows.append({'genome_id': gid, 'model': model, 'table': table, 'density_11': d11, 'density_4': d4})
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
    """CheckM2 on startle's proteins, startle choosing the table (`-g auto`)."""
    faa_dir = d / 'proteins'
    shutil.rmtree(faa_dir, ignore_errors=True)
    faa_dir.mkdir(parents=True)
    auto = {}
    for gid, mag in mags.items():
        gff_path = d / f'{gid}.gff'
        _startle(mag, gff_path, 'auto', model, startle_version)
        table, d11, d4 = parse_auto_comment(gff_path)
        n = write_proteins(mag, gff_path, table, faa_dir / f'{gid}.faa')
        gff_path.unlink()
        # With --genes CheckM2 reports no gene count: ours.
        auto[gid] = {'Translation_Table_Used': table, 'density_11': d11, 'density_4': d4,
                     'Total_Coding_Sequences': n}
    report = _checkm2([str(faa_dir)], d, genes=True)
    rows = _report_rows(report, list(mags), f'startle-{model}-auto')
    for r in rows:
        r.update(auto[r['genome_id']])
    shutil.rmtree(faa_dir)
    return rows


def _spire_mags(genome_ids) -> dict[str, Path]:
    return {g: paths.spire_mag(g) for g in genome_ids}


@TaskGenerator
def checkm2_prodigal(version: str, batch: str, genome_ids: list[str]) -> list[dict]:
    """CheckM2 as everyone runs it: its own Prodigal calls, table chosen by its rule."""
    _check_checkm2(version)
    return run_checkm2_prodigal(_spire_mags(genome_ids), paths.spire_batch_dir('checkm2-prodigal', version, batch))


@TaskGenerator
def checkm2_startle(model: str, startle_version: str, version: str, batch: str, baseline: list[dict]) -> list[dict]:
    """CheckM2 on startle's proteins (`--genes`), each MAG called and translated
    under the table CheckM2 chose for it in `baseline` (its Prodigal run), so
    that only the gene calls differ."""
    _check_startle(startle_version)
    _check_checkm2(version)
    d = paths.spire_batch_dir(f'checkm2-startle-{model}', f'{version}+startle.{startle_version}', batch)
    return run_checkm2_startle(_spire_mags(r['genome_id'] for r in baseline), model, startle_version, d, baseline)


@TaskGenerator
def checkm2_startle_auto(model: str, startle_version: str, version: str, batch: str,
                         genome_ids: list[str]) -> list[dict]:
    """CheckM2 on startle's proteins (`--genes`) with startle choosing the
    table itself (`-g auto`): startle as a user would run it, table choice
    and gene calls together. Independent of the Prodigal run. Each row also
    has startle's choice and coding densities."""
    _check_startle(startle_version)
    _check_checkm2(version)
    d = paths.spire_batch_dir(f'checkm2-startle-auto-{model}', f'{version}+startle.{startle_version}', batch)
    return run_checkm2_startle_auto(_spire_mags(genome_ids), model, startle_version, d)


@TaskGenerator
def write_table(rows: list[list[dict]], name: str) -> str:
    """Concatenate batch results into generated/spire/<name>.tsv; return its path."""
    out = paths.SPIRE_OUTPUT_DIR / f'{name}.tsv'
    out.parent.mkdir(parents=True, exist_ok=True)
    # All rows' keys: callers report different columns (e.g. -g auto adds densities).
    pl.DataFrame([r for batch in rows for r in batch], infer_schema_length=None).write_csv(out, separator='\t')
    return str(out)
