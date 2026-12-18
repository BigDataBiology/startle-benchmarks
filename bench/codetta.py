"""Codetta (Shulgina & Eddy 2023) as an independent check of the
translation table: it infers each codon's meaning from Pfam alignments, so
a TGA read as W means table 4, as G table 25, and no call (a stop, or too
little evidence) table 11.

Jug tasks for bench/jug_spire.py. Codetta runs in the `codetta` pixi
environment through bench/codetta_run.py; its source and Pfam database are
pinned in data/tool_sources.tsv (`codetta`, `codetta_pfam`).
"""

import subprocess
from pathlib import Path

import polars as pl
from jug import TaskGenerator

from . import datasets, impls, paths, spire

SEED = 0
TGA = 14   # index in Codetta's 64-codon string: TCAG order, first base slowest
STANDARD = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
TGA_TABLE = {'W': 4, 'G': 25}


def version() -> str:
    prefix = impls._pixi_env_prefix('codetta')
    v = {pkg: impls._conda_version(prefix, pkg) for pkg in ('hmmer', 'numpy', 'scipy')}
    return (f'{datasets.tool_source("codetta").sha256[:8]}+pfam.{datasets.tool_source("codetta_pfam").sha256[:8]}'
            f'+hmmer.{v["hmmer"]}+numpy.{v["numpy"]}+scipy.{v["scipy"]}+seed.{SEED}')


def _argv(*args) -> list[str]:
    prefix = Path(impls._pixi_env_prefix('codetta'))
    return ['env', 'PYTHONPATH=', 'PYTHONNOUSERSITE=1', str(prefix / 'bin' / 'python'),
            str(Path(__file__).with_name('codetta_run.py')),
            '--codetta', str(datasets.tool_repo('codetta')), '--hmmer-bin', str(prefix / 'bin'), *args]


def _check(v):
    if version() != v:
        raise RuntimeError('Codetta changed since the task graph was built; re-run jug')


PROFILES = 'Pfam-A_enone.hmm'


def _resources_ready(res: Path) -> bool:
    """Links resolve (they are absolute: a directory copied from another
    machine does not) and Codetta's cache is there."""
    return all((res / f).exists() for f in (PROFILES, PROFILES + '.h3m', PROFILES + '.emissions_dict.p',
                                            'bad_pfams.txt'))


def ensure_resources(v: str) -> Path:
    """The resource directory of version ``v``, (re)built if not ready, under
    a lock: Codetta writes its emissions cache there on first use, and runs
    that start together would race to write it."""
    import fcntl
    res = paths.codetta_resources(v)
    res.parent.mkdir(parents=True, exist_ok=True)
    with open(res.parent / 'resources.lock', 'w') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if not _resources_ready(res):
            subprocess.run(_argv('--resources', str(res), '--prepare-resources',
                                 str(datasets.tool_repo('codetta_pfam'))), check=True)
    return res


@TaskGenerator
def prepare(v: str) -> str:
    """Build the resource directory once, before the runs (each run also
    checks it: see `ensure_resources`)."""
    _check(v)
    return str(ensure_resources(v))


def genome_fasta(genome_id: str, source: str) -> Path:
    """A genome's FASTA: `spire` (a downloaded SPIRE MAG), `reference`
    (a benchmark genome) or `ena:<collection>` (a MAG of an ENA collection,
    by MAG name; see bench/ena_mags.py). Resolved when a task runs, so that task hashes do
    not hold machine-specific paths."""
    if source == 'spire':
        return paths.spire_mag(genome_id)
    if source == 'reference':
        return datasets.genome_files(genome_id).genome
    if source.startswith('ena:'):
        from . import ena_tasks
        return ena_tasks.downloaded_mags(source[len('ena:'):])[genome_id]
    raise ValueError(f'Unknown genome source {source!r}')


@TaskGenerator
def run(v: str, resources, genome_id: str, source: str) -> dict:
    """Codetta on one genome; returns `parse`'s summary. ``resources`` is
    `prepare`'s task, for the dependency only (its path is recomputed here)."""
    _check(v)
    res = ensure_resources(v)
    out = paths.codetta_output(v, genome_id)
    out.parent.mkdir(parents=True, exist_ok=True)
    log = out.with_name(out.name + '.log')
    with open(log, 'w') as f:
        p = subprocess.run(_argv('--resources', str(res), '--seed', str(SEED), str(genome_fasta(genome_id, source)),
                                 str(out), str(paths.codetta_workdir(v, genome_id))),
                           stdout=f, stderr=subprocess.STDOUT)
    if p.returncode != 0:
        raise RuntimeError(f'Codetta failed on {genome_id} (exit {p.returncode}); see {log}')
    return {'genome_id': genome_id, 'source': source, **parse(out)}


def parse(path) -> dict:
    """Codetta's inference file: the 64-codon code, the TGA call and its
    evidence (consensus columns aligned and used, log decoding
    probabilities), the table it implies, and the other codons it reads
    differently from the standard code."""
    lines = Path(path).read_text().splitlines()
    code = lines[lines.index('# Final genetic code inference') + 1].strip()
    if len(code) != 64:
        raise ValueError(f'{path}: genetic code string of length {len(code)}')
    rows = {}
    i = lines.index('# codon   inference  std code  diff?    N aligned  N used') + 1
    while not lines[i].startswith('#'):
        codon, inference, std, diff, n_aligned, n_used = lines[i].split()
        rows[codon] = (inference, int(n_aligned), int(n_used))
        i += 1
    header_at = next(k for k, line in enumerate(lines) if line.startswith('# codon      logP('))
    aas = [h[5:-1] for h in lines[header_at][len('# codon'):].split()]
    logp = {}
    for line in lines[header_at + 1:header_at + 65]:
        f = line.split()
        logp[f[0]] = dict(zip(aas, map(float, f[1:])))
    tga, n_aligned, n_used = rows['TGA']
    other = [f'{c}:{STANDARD[k]}>{code[k]}' for k, c in enumerate(_codons())
             if k != TGA and code[k] != '?' and code[k] != STANDARD[k]]
    return {'code': code, 'tga': tga, 'tga_n_aligned': n_aligned, 'tga_n_used': n_used,
            'tga_logp_W': logp['TGA']['W'], 'tga_logp_G': logp['TGA']['G'],
            'codetta_table': TGA_TABLE.get(tga, 11 if tga == '?' else None),
            'other_reassigned': ','.join(other)}


def _codons():
    b = 'TCAG'
    return [x + y + z for x in b for y in b for z in b]


def select(checkm2: pl.DataFrame, selection: pl.DataFrame, genomes: pl.DataFrame, auto_caller: str,
           n_control: int, seed: str = 'codetta') -> pl.DataFrame:
    """The SPIRE MAGs to run Codetta on, with the reason (`set`):

    - `disagree`: startle's -g auto (``auto_caller``) and CheckM2's
      Prodigal run chose different tables;
    - `checkm2_4_kept`: CheckM2's table-4 calls outside known lineages
      that startle agrees with;
    - `uba3375`: Mycoplasmatales genus UBA3375 (both say 11; the lineage 4);
    - `control_11`, `control_4`, `control_25`: ``n_control`` MAGs each, drawn
      deterministically, where Prodigal and startle agree with each other and
      with the lineage's expected table (CheckM2 calls 25 as 4); table-11
      controls come from the `near` panel (relatives of alternative-code
      lineages), the hardest negatives.
    """
    base = checkm2.filter(pl.col('caller') == 'prodigal').select('genome_id', prodigal=pl.col('Translation_Table_Used'))
    auto = checkm2.filter(pl.col('caller') == auto_caller).select('genome_id', startle=pl.col('Translation_Table_Used'))
    if auto.height == 0:
        raise ValueError(f'No CheckM2 rows for {auto_caller}')
    df = (base.join(auto, on='genome_id')
          .join(selection.select('genome_id', 'panels', pl.col('expected_table').cast(pl.Int64)), on='genome_id')
          # the selection gives a table only for alternative codes; `near` lineages are table 11
          .with_columns(expected_table=pl.when(pl.col('panels').str.contains('near'))
                        .then(pl.col('expected_table').fill_null(11)).otherwise(pl.col('expected_table')))
          .join(genomes.select('genome_id', 'genus'), on='genome_id', how='left'))
    agree = pl.col('prodigal') == pl.col('startle')
    sets = {
        'disagree': ~agree,
        'checkm2_4_kept': agree & (pl.col('prodigal') == 4) & pl.col('panels').str.contains('checkm2_4_elsewhere'),
        'uba3375': pl.col('genus') == 'UBA3375',
    }
    out = [df.filter(cond).with_columns(set=pl.lit(name)) for name, cond in sets.items()]
    taken = pl.concat(out)['genome_id'].implode()
    for table in (11, 4, 25):
        expected = 4 if table == 25 else table
        pool = df.filter(agree, pl.col('startle') == expected, pl.col('expected_table') == table,
                         ~pl.col('genome_id').is_in(taken), pl.col('genus').fill_null('') != 'UBA3375')
        pool = pool.with_columns(key=spire.draw_order(pool['genome_id'], f'{seed}/{table}')).sort('key').head(n_control)
        out.append(pool.drop('key').with_columns(set=pl.lit(f'control_{table}')))
    res = pl.concat(out).select('genome_id', 'set', 'expected_table', 'prodigal', 'startle')
    if res['genome_id'].is_duplicated().any():
        raise AssertionError('a MAG in two Codetta sets')
    return res.sort('set', 'genome_id')


def reference_genomes() -> list[tuple[str, int]]:
    """The benchmark's genomes (complete; table known, and Prodigal and
    startle agree on it): Codetta's positive controls. (id, table)"""
    genomes = datasets.load_manifest()
    datasets.require_downloaded(genomes)
    return [(g.genome_id, g.translation_table) for g in genomes]


@TaskGenerator
def select_mags(checkm2_table, auto_caller: str, n_control: int) -> list[dict]:
    """`select` on the finished CheckM2 table, generated/spire/checkm2.tsv
    (``checkm2_table`` is the task that writes it, for the dependency);
    writes generated/spire/codetta_selection.tsv and returns its rows."""
    checkm2 = pl.read_csv(paths.SPIRE_OUTPUT_DIR / 'checkm2.tsv', separator='\t', infer_schema_length=None)
    selection = pl.read_csv(paths.SPIRE_SELECTION, separator='\t')
    out = select(checkm2, selection, spire.load_genomes(), auto_caller, n_control)
    out.write_csv(paths.SPIRE_OUTPUT_DIR / 'codetta_selection.tsv', separator='\t')
    return out.to_dicts()
