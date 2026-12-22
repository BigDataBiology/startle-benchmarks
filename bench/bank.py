"""Build a clade-held-out metagenomic model bank from downloaded HQ SPIRE MAGs.

1. Samples one best high-quality MAG per GTDB genus (strictly holding out the
   GTDB families of all 23 benchmark genomes), stratified across Bacteria
   (table 11), Archaea (table 11) and recoded lineages (tables 4 / 25).
2. Self-trains one `startle` model (`--save-model`) per sampled genome.
3. Clusters models *within each translation table* by Jensen-Shannon divergence
   of coding hexamers + upstream start context + start-codon usage using
   k-medoids (PAM).
4. Pools each cluster's members via `startle`'s `build_bank` example into a
   single `startle-bank v1` file.

    pixi run python -m bench.bank --out generated/banks/spire_k50.bank --k11 45 --k4 5
"""

from __future__ import annotations

import argparse
import concurrent.futures
import gzip
import math
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import polars as pl

from . import mags, paths

# Base GTDB families (without _A/_B split suffixes) of all 23 reference
# benchmark genomes (held out strictly so no genome from the same family enters
# the bank).
BENCHMARK_FAMILIES = frozenset({
    'Enterobacteriaceae',     # ecoli_k12, baph_jf99 (Enterobacteriaceae_A)
    'Mycobacteriaceae',       # mtb_h37rv, cglu_r
    'Rhodobacteraceae',       # rden_och114
    'Halobacteriaceae',       # hsal_r1
    'Haloarculaceae',         # npha_dsm2160 (Natronomonas in GTDB)
    'Natrialbaceae',          # npha_dsm2160 (NCBI)
    'Synechocystaceae',       # synech_6803
    'Microcystaceae',         # synech_6803 (Microcystaceae_A in GTDB)
    'Bacillaceae',            # bsub_best7003
    'Caulobacteraceae',       # ccre_cb15
    'Mycoplasmoidaceae',      # mgen_g37 (GTDB family of Mycoplasmoides genitalium)
    'Pseudomonadaceae',       # pflu_asm73042
    'Staphylococcaceae',      # saur_502a
    'Campylobacteraceae',     # cjej_nctc11168
    'Bacteroidaceae',         # bfra_638r
    'Porphyromonadaceae',     # pgin_w83
    'Flavobacteriaceae',      # gfor_kt0803, fpsy_fpg3
    'Streptosporangiaceae',   # tbis_dsm43833
    'Sulfolobaceae',          # saci_dsm639
    'Desulfurococcaceae',     # acam_sy1
    'Thermococcaceae',        # paby_ge5
    'Methanocellaceae',       # mpal_sanae
})


def select_hq_genera(n_bact: int = 350, n_arch: int = 100, n_t4: int = 30, n_t25: int = 30) -> list[dict]:
    """Select clade-diverse HQ SPIRE MAGs (1 per GTDB genus for table 11 and
    table 25, 1 per species for rarer table 4 lineages; strictly holding out all
    benchmark families)."""
    dl = set(mags.downloaded('spire'))
    gm = (pl.read_csv(paths.external_collection_dir('spire') / 'spire_v1_genome_metadata.tsv.gz',
                      separator='\t',
                      columns=['genome_id', 'spire_cluster', 'genome_size', 'n_contigs', 'translation_table',
                               'completeness', 'contamination', 'gunc_pass',
                               'domain', 'phylum', 'family', 'genus'],
                      infer_schema_length=10000)
          .filter(pl.col('genome_id').is_in(dl))
          .filter(pl.col('family').is_not_null() & (pl.col('family') != ''))
          .filter(~pl.col('family').str.replace(r'_[A-Z]+$', '').is_in(BENCHMARK_FAMILIES))
          .filter(pl.col('genus').is_not_null() & (pl.col('genus') != '')))
    cod = (pl.read_csv(paths.RESULTS_DIR / 'genetic_code' / 'codetta.tsv', separator='\t')
           .filter(pl.col('source') == 'spire')
           .select('genome_id', codetta='codetta_table', tga_n='tga_n_used'))
    j = gm.join(cod, on='genome_id', how='inner').with_columns(
        qscore=pl.col('completeness') - 5.0 * pl.col('contamination')
    )

    def best_per(df: pl.DataFrame, col: str) -> pl.DataFrame:
        return (df.sort(['qscore', 'n_contigs', 'genome_id'], descending=[True, False, False])
                .unique(col, keep='first', maintain_order=True))

    def pick_balanced(df: pl.DataFrame, limit: int, by: str = 'phylum') -> pl.DataFrame:
        # Round-robin across `by` so rare clades are represented before taking
        # additional members from common clades.
        df = df.sort([by, 'qscore', 'genome_id'], descending=[False, True, False])
        df = df.with_columns(rank_in=pl.int_range(pl.len()).over(by))
        return df.sort(['rank_in', by, 'genome_id']).head(limit).drop('rank_in')

    bact = best_per(j.filter(
        (pl.col('domain') == 'Bacteria') & (pl.col('completeness') >= 95) & (pl.col('contamination') < 2)
        & (pl.col('n_contigs') <= 100) & (pl.col('gunc_pass') == True)  # noqa: E712
        & (pl.col('translation_table') == 11) & (pl.col('codetta') == 11)
    ), 'genus')
    bact = pick_balanced(bact, n_bact).with_columns(train_table=pl.lit(11), cluster_group=pl.lit('b11'))

    arch = best_per(j.filter(
        (pl.col('domain') == 'Archaea') & (pl.col('completeness') >= 90) & (pl.col('contamination') < 3)
        & (pl.col('n_contigs') <= 150) & (pl.col('codetta') == 11)
    ), 'genus')
    arch = pick_balanced(arch, n_arch).with_columns(train_table=pl.lit(11), cluster_group=pl.lit('a11'))

    # Separate table 4 (TGA=Trp, Mollicutes) from table 25 (TGA=Gly,
    # Patescibacteria): both use stop set {TAA, TAG} (startle table 4) but have
    # very different TGA frequencies and codon/hexamer usage.
    t4_src = j.filter(
        (pl.col('completeness') >= 85) & (pl.col('contamination') < 3)
        & (pl.col('n_contigs') <= 150) & (pl.col('codetta') == 4) & (pl.col('tga_n') >= 100)
        & pl.col('spire_cluster').is_not_null() & (pl.col('spire_cluster') != '')
    )
    t4 = pick_balanced(best_per(t4_src, 'spire_cluster'), n_t4, by='genus').with_columns(
        train_table=pl.lit(4), cluster_group=pl.lit('t4')
    )

    t25_src = j.filter(
        (pl.col('completeness') >= 85) & (pl.col('contamination') < 3)
        & (pl.col('n_contigs') <= 150) & (pl.col('codetta') == 25) & (pl.col('tga_n') >= 100)
    )
    t25 = pick_balanced(best_per(t25_src, 'genus'), n_t25, by='family').with_columns(
        train_table=pl.lit(4), cluster_group=pl.lit('t25')
    )

    combined = pl.concat([bact, arch, t4, t25])
    return combined.to_dicts()


def _train_one(args):
    row, binary, model_name, out_dir = args
    gid = row['genome_id']
    tbl = int(row['train_table'])
    fa = paths.spire_mag(gid)
    mpath = out_dir / f'{gid}.t{tbl}.model'
    if not mpath.exists():
        gff_out = out_dir / f'{gid}.t{tbl}.gff'
        subprocess.run([binary, '-i', str(fa), '-o', str(gff_out), '-g', str(tbl),
                        '--model', model_name, '--save-model', str(mpath)],
                       check=True, capture_output=True)
        gff_out.unlink(missing_ok=True)
    return gid, tbl, mpath, row


def parse_model_signature(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Extract `(coding_hexamers[4096], motif_pwm[120], starts[3], gc)` from a
    `startle-model v1` file for clustering.

    `motif_pwm` is the flattened 30x4 upstream log-odds matrix
    `ln P(base | chosen) - ln Q(base | rival)` (orthogonal to genomic GC,
    directly separating SD, non-SD, leaderless, and Archaeal TATA initiation).
    """
    lines = path.read_text().splitlines()
    i = 0
    hex_c = None
    bg_bases = None
    starts = None
    motif = None
    while i < len(lines):
        ln = lines[i].strip()
        if ln.startswith('hexamers_coding '):
            vals = []
            i += 1
            while len(vals) < 4096:
                vals.extend(float(x) for x in lines[i].split())
                i += 1
            hex_c = np.array(vals, dtype=np.float64) + 1.0
            hex_c /= hex_c.sum()
            continue
        if ln.startswith('bg_bases '):
            b = [float(x) for x in ln.split()[1:]]
            bg_bases = np.array(b, dtype=np.float64)
        elif ln.startswith('starts '):
            s = np.array([float(x) for x in ln.split()[1:4]], dtype=np.float64) + 1.0
            starts = s / s.sum()
        elif ln.startswith('context ') and ln != 'context none':
            # Read UP=30 rows of chosen(0..45), upstream(45..90), downstream(90..135).
            ch = np.array([[float(x) for x in lines[i + 1 + k].split()] for k in range(30)], dtype=np.float64) + 1.0
            up = np.array([[float(x) for x in lines[i + 46 + k].split()] for k in range(30)], dtype=np.float64) + 1.0
            dn = np.array([[float(x) for x in lines[i + 91 + k].split()] for k in range(30)], dtype=np.float64) + 1.0
            pc = ch / ch.sum(axis=1, keepdims=True)
            po = 0.5 * (up / up.sum(axis=1, keepdims=True)) + 0.5 * (dn / dn.sum(axis=1, keepdims=True))
            motif = (np.log(pc) - np.log(po)).ravel()
            i += 1 + 135
            continue
        i += 1
    assert hex_c is not None and bg_bases is not None and starts is not None
    if motif is None:
        motif = np.zeros(120, dtype=np.float64)
    gc = float((bg_bases[1] + bg_bases[2]) / max(1.0, bg_bases.sum()))
    return hex_c, motif, starts, gc


def jsd_matrix(probs: np.ndarray) -> np.ndarray:
    """Pairwise Jensen-Shannon divergence for rows of `probs` (shape [N, D])."""
    n = probs.shape[0]
    log_p = np.log(probs)
    d = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        m = 0.5 * (probs[i] + probs[i + 1:])
        log_m = np.log(m)
        kl1 = np.sum(probs[i] * (log_p[i] - log_m), axis=1)
        kl2 = np.sum(probs[i + 1:] * (log_p[i + 1:] - log_m), axis=1)
        js = 0.5 * (kl1 + kl2)
        d[i, i + 1:] = js
        d[i + 1:, i] = js
    return d


def k_medoids(dist: np.ndarray, k: int) -> tuple[list[int], np.ndarray]:
    """Deterministic PAM k-medoids: greedy BUILD (each new medoid maximizes
    total cost reduction, avoiding outlier singletons) + alternating update."""
    n = dist.shape[0]
    k = min(k, n)
    # PAM BUILD: first medoid minimizes total distance; each subsequent medoid
    # maximizes sum_i max(0, cur_min_d[i] - dist[i, cand]).
    first = int(np.argmin(dist.sum(axis=1)))
    medoids = [first]
    cur_min = dist[:, first].copy()
    while len(medoids) < k:
        gains = np.maximum(0.0, cur_min[:, None] - dist).sum(axis=0)
        gains[medoids] = -1.0
        nxt = int(np.argmax(gains))
        medoids.append(nxt)
        cur_min = np.minimum(cur_min, dist[:, nxt])

    for _ in range(50):
        assign = np.argmin(dist[:, medoids], axis=1)
        changed = False
        for c in range(k):
            members = np.where(assign == c)[0]
            if len(members) == 0:
                continue
            sub = dist[np.ix_(members, members)]
            best_local = members[int(np.argmin(sub.sum(axis=1)))]
            if best_local != medoids[c]:
                medoids[c] = int(best_local)
                changed = True
        if not changed:
            break
    assign = np.argmin(dist[:, medoids], axis=1)
    return medoids, assign


def cluster_table(entries: list[tuple[str, int, Path, dict]], k: int, prefix: str) -> list[tuple[str, list[Path]]]:
    if not entries:
        return []
    sigs = [parse_model_signature(e[2]) for e in entries]
    hex_m = np.stack([s[0] for s in sigs])
    motif_m = np.stack([s[1] for s in sigs])  # [N, 120]
    st_m = np.stack([s[2] for s in sigs])     # [N, 3]
    gcs = [s[3] for s in sigs]

    d_hex = jsd_matrix(hex_m)
    # Pairwise RMS Euclidean distance on the 30x4 upstream log-odds PWM.
    sq = np.sum(motif_m * motif_m, axis=1)
    d2 = np.maximum(0.0, sq[:, None] + sq[None, :] - 2.0 * (motif_m @ motif_m.T))
    d_motif = np.sqrt(d2 / motif_m.shape[1])
    d_st = jsd_matrix(st_m)
    # Balanced coding hexamers (p50 ~0.14) + GC-orthogonal motif PWM (0.5 * p50 ~0.19) + starts.
    dist = d_hex + 0.5 * d_motif + 0.5 * d_st

    medoids, assign = k_medoids(dist, k)
    clusters = []
    # Sort clusters by medoid GC (tie-broken by genome_id) for deterministic output.
    order = sorted(range(len(medoids)), key=lambda c: (gcs[medoids[c]], entries[medoids[c]][0]))
    for rank, c in enumerate(order):
        members = [entries[i][2] for i in range(len(entries)) if assign[i] == c]
        if not members:
            continue
        med_row = entries[medoids[c]][3]
        gc_pct = int(round(100 * gcs[medoids[c]]))
        phylum = (med_row.get('phylum') or 'unk').replace(' ', '_')
        name = f'{prefix}_{rank:02d}_gc{gc_pct}_{phylum}_n{len(members)}'
        clusters.append((name, members))
    return clusters


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog='python -m bench.bank', description=__doc__.split('\n\n')[0])
    p.add_argument('--out', required=True, help='output startle-bank path')
    p.add_argument('--k-bact', type=int, default=34, help='number of Bacterial table-11 clusters')
    p.add_argument('--k-arch', type=int, default=10, help='number of Archaeal table-11 clusters')
    p.add_argument('--k4', type=int, default=3, help='number of table-4 (TGA=Trp) clusters')
    p.add_argument('--k25', type=int, default=3, help='number of table-25 (TGA=Gly) clusters')
    p.add_argument('--n-bact', type=int, default=900)
    p.add_argument('--n-arch', type=int, default=170)
    p.add_argument('--n-t4', type=int, default=30)
    p.add_argument('--n-t25', type=int, default=30)
    p.add_argument('--model', default='coding-start-context-mix-length-beta-seed-overlap-gen-stopfree')
    p.add_argument('--models-dir', default=str(paths.GENERATED_DIR / 'bank_models'))
    p.add_argument('--binary', default=str(paths.STARTLE_BIN))
    p.add_argument('--build-bank-bin', default=str(paths.STARTLE_DIR / 'target' / 'release' / 'examples' / 'build_bank'))
    p.add_argument('--workers', type=int, default=8)
    a = p.parse_args(argv)

    t0 = time.monotonic()
    rows = select_hq_genera(a.n_bact, a.n_arch, a.n_t4, a.n_t25)
    nb = sum(r['cluster_group'] == 'b11' for r in rows)
    na = sum(r['cluster_group'] == 'a11' for r in rows)
    n4 = sum(r['cluster_group'] == 't4' for r in rows)
    n25 = sum(r['cluster_group'] == 't25' for r in rows)
    print(f'Selected {len(rows)} HQ genomes (b11: {nb}; a11: {na}; t4: {n4}; t25: {n25}; 0 benchmark families)', flush=True)

    models_dir = Path(a.models_dir)
    models_dir.mkdir(parents=True, exist_ok=True)
    with concurrent.futures.ProcessPoolExecutor(max_workers=a.workers) as ex:
        trained = list(ex.map(_train_one, [(r, a.binary, a.model, models_dir) for r in rows]))
    print(f'Trained/loaded {len(trained)} models in {time.monotonic() - t0:.1f}s', flush=True)

    b11 = [e for e in trained if e[3]['cluster_group'] == 'b11']
    a11 = [e for e in trained if e[3]['cluster_group'] == 'a11']
    t4 = [e for e in trained if e[3]['cluster_group'] == 't4']
    t25 = [e for e in trained if e[3]['cluster_group'] == 't25']
    clusters = (cluster_table(b11, a.k_bact, 'b11')
                + cluster_table(a11, a.k_arch, 'a11')
                + cluster_table(t4, a.k4, 't4')
                + cluster_table(t25, a.k25, 't25'))

    out_path = Path(a.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    is_gz = out_path.name.endswith('.gz')
    plain_path = out_path.with_suffix('') if is_gz else out_path
    spec_path = plain_path.with_suffix('.spec.tsv')
    with open(spec_path, 'w') as f:
        for name, mpaths in clusters:
            for mp in mpaths:
                f.write(f'{name}\t{mp}\n')
    subprocess.run([a.build_bank_bin, str(plain_path), str(spec_path)], check=True)
    if is_gz:
        with open(plain_path, 'rb') as src, open(out_path, 'wb') as raw:
            with gzip.GzipFile(filename='', mode='wb', compresslevel=9, fileobj=raw, mtime=0) as gz:
                gz.write(src.read())
        plain_path.unlink()
    print(f'Built {out_path} ({len(clusters)} models, {out_path.stat().st_size / 1e6:.2f} MB) in {time.monotonic() - t0:.1f}s', flush=True)
    return 0


if __name__ == '__main__':
    sys.exit(main())
