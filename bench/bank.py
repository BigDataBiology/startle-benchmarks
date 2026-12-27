"""Build a clade-held-out metagenomic model bank from downloaded HQ SPIRE MAGs.

1. Samples one best high-quality MAG per GTDB genus (strictly holding out the
   GTDB families of all 23 benchmark genomes), stratified across Bacteria
   (table 11), Archaea (table 11) and recoded lineages (tables 4 / 25).
2. Self-trains one `startle` model (`--save-model`) per sampled genome.
3. Clusters models *within each translation table* by Jensen-Shannon divergence
   of coding hexamers + upstream start context + start-codon usage using
   k-medoids (PAM).
4. Pools each cluster's members via `startle bank build` into a single
   `startle-bank v1` file (optionally `.gz`).

    pixi run python -m bench.bank --out generated/banks/spire_k50.bank.gz
"""

from __future__ import annotations

import argparse
import concurrent.futures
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


def select_hq_genera(
    n_bact: int = 350,
    n_arch: int = 100,
    n_t4: int = 30,
    n_t25: int = 30,
    hq_tier: str = 'strict',
    include_no_genus: bool = False,
) -> list[dict]:
    """Select clade-diverse HQ SPIRE MAGs (1 per GTDB genus for table 11,
    optionally plus 1 per lowest-rank fallback clade for `genus == null`, and
    1 per species/genus for rarer recoded lineages; strictly holding out all
    benchmark families). Passing `0` for any `n_*` limit keeps all eligible
    clades."""
    dl = set(mags.downloaded('spire'))
    gm = (pl.read_csv(paths.external_collection_dir('spire') / 'spire_v1_genome_metadata.tsv.gz',
                      separator='\t',
                      columns=['genome_id', 'spire_cluster', 'genome_size', 'n_contigs', 'translation_table',
                               'completeness', 'contamination', 'gunc_pass',
                               'domain', 'phylum', 'order', 'family', 'genus'],
                      infer_schema_length=None, null_values=[''])
          .filter(pl.col('genome_id').is_in(dl)))
    if include_no_genus:
        gm = gm.filter(
            pl.col('family').is_null()
            | ~pl.col('family').str.replace(r'_[A-Z]+$', '').is_in(BENCHMARK_FAMILIES)
        )
    else:
        gm = (gm
              .filter(pl.col('family').is_not_null() & (pl.col('family') != ''))
              .filter(~pl.col('family').str.replace(r'_[A-Z]+$', '').is_in(BENCHMARK_FAMILIES))
              .filter(pl.col('genus').is_not_null() & (pl.col('genus') != '')))
    cod = (pl.read_csv(paths.RESULTS_DIR / 'genetic_code' / 'codetta.tsv', separator='\t')
           .filter(pl.col('source') == 'spire')
           .select('genome_id', codetta='codetta_table', tga_n='tga_n_used'))
    j = gm.join(cod, on='genome_id', how='inner').with_columns(
        qscore=pl.col('completeness') - 5.0 * pl.col('contamination'),
        clade_key=pl.coalesce([pl.col('genus'), pl.col('family'), pl.col('order'), pl.col('spire_cluster')]),
    )

    def best_per(df: pl.DataFrame, col: str) -> pl.DataFrame:
        return (df.sort(['qscore', 'n_contigs', 'genome_id'], descending=[True, False, False])
                .unique(col, keep='first', maintain_order=True))

    def pick_balanced(df: pl.DataFrame, limit: int, by: str = 'phylum') -> pl.DataFrame:
        if limit <= 0 or df.height <= limit:
            return df.sort(['genome_id'])
        # Round-robin across `by` so rare clades are represented before taking
        # additional members from common clades.
        key = pl.col(by).fill_null('__unknown__')
        df = df.with_columns(_by=key).sort(['_by', 'qscore', 'genome_id'], descending=[False, True, False])
        df = df.with_columns(rank_in=pl.int_range(pl.len()).over('_by'))
        return df.sort(['rank_in', '_by', 'genome_id']).head(limit).drop(['rank_in', '_by'])

    group_col = 'clade_key' if include_no_genus else 'genus'
    if hq_tier == 'mimag':
        bact_src = j.filter(
            (pl.col('domain') == 'Bacteria') & (pl.col('completeness') >= 90) & (pl.col('contamination') < 5)
            & (pl.col('gunc_pass') == True) & (pl.col('codetta') == 11)  # noqa: E712
        )
        arch_src = j.filter(
            (pl.col('domain') == 'Archaea') & (pl.col('completeness') >= 90) & (pl.col('contamination') < 5)
            & (pl.col('gunc_pass') == True) & (pl.col('codetta') == 11)  # noqa: E712
        )
        t4_src = j.filter(
            (pl.col('completeness') >= 85) & (pl.col('contamination') < 5)
            & (pl.col('codetta') == 4) & (pl.col('tga_n') >= 100)
            & pl.col('spire_cluster').is_not_null() & (pl.col('spire_cluster') != '')
        )
        t25_src = j.filter(
            (pl.col('completeness') >= 85) & (pl.col('contamination') < 5)
            & (pl.col('codetta') == 25) & (pl.col('tga_n') >= 100)
            & pl.col('spire_cluster').is_not_null() & (pl.col('spire_cluster') != '')
        )
        t25_key = 'spire_cluster'
    else:
        bact_src = j.filter(
            (pl.col('domain') == 'Bacteria') & (pl.col('completeness') >= 95) & (pl.col('contamination') < 2)
            & (pl.col('n_contigs') <= 100) & (pl.col('gunc_pass') == True)  # noqa: E712
            & (pl.col('translation_table') == 11) & (pl.col('codetta') == 11)
        )
        arch_src = j.filter(
            (pl.col('domain') == 'Archaea') & (pl.col('completeness') >= 90) & (pl.col('contamination') < 3)
            & (pl.col('n_contigs') <= 150) & (pl.col('codetta') == 11)
        )
        t4_src = j.filter(
            (pl.col('completeness') >= 85) & (pl.col('contamination') < 3)
            & (pl.col('n_contigs') <= 150) & (pl.col('codetta') == 4) & (pl.col('tga_n') >= 100)
            & pl.col('spire_cluster').is_not_null() & (pl.col('spire_cluster') != '')
        )
        t25_src = j.filter(
            (pl.col('completeness') >= 85) & (pl.col('contamination') < 3)
            & (pl.col('n_contigs') <= 150) & (pl.col('codetta') == 25) & (pl.col('tga_n') >= 100)
        )
        t25_key = group_col

    bact = pick_balanced(best_per(bact_src, group_col), n_bact).with_columns(
        train_table=pl.lit(11), cluster_group=pl.lit('b11')
    )
    arch = pick_balanced(best_per(arch_src, group_col), n_arch).with_columns(
        train_table=pl.lit(11), cluster_group=pl.lit('a11')
    )
    t4 = pick_balanced(best_per(t4_src, 'spire_cluster'), n_t4, by='genus').with_columns(
        train_table=pl.lit(4), cluster_group=pl.lit('t4')
    )
    t25 = pick_balanced(best_per(t25_src, t25_key), n_t25, by='family').with_columns(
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
        comment = (f"genome={gid} table={tbl} domain={row['domain']} "
                   f"phylum={row['phylum']} family={row['family']} genus={row['genus']}")
        subprocess.run([binary, 'predict', '-i', str(fa), '-g', str(tbl),
                        '--model', model_name, '--save-model', str(mpath),
                        '--model-comment', comment],
                       check=True, capture_output=True)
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


def _jsd_block_worker(args: tuple[np.ndarray, np.ndarray, int, int, int, np.dtype]) -> tuple[int, int, np.ndarray]:
    probs, p_log_p, i0, i1, block, dtype = args
    n = probs.shape[0]
    half = dtype.type(0.5)
    zero = dtype.type(0.0)
    out = np.zeros((i1 - i0, n), dtype=dtype)
    for ii, i in enumerate(range(i0, i1)):
        pi = probs[i]
        plpi = p_log_p[i]
        for j0 in range(i + 1, n, block):
            j1 = min(n, j0 + block)
            m = half * (pi + probs[j0:j1])
            js = half * (plpi + p_log_p[j0:j1]) - np.sum(m * np.log(m), axis=1)
            np.maximum(js, zero, out=js)
            out[ii, j0:j1] = js
    return i0, i1, out


def jsd_matrix(
    probs: np.ndarray,
    block: int = 128,
    workers: int = 1,
    dtype=None,
) -> np.ndarray:
    """Pairwise Jensen-Shannon divergence for rows of `probs` (shape [N, D]),
    computed in cache-friendly blocks (and optionally across threads, since
    NumPy releases the GIL during log/sum) with in-place symmetrization and
    bit-for-bit identical output."""
    dt = np.dtype(probs.dtype if dtype is None else dtype)
    p = np.asarray(probs, dtype=dt)
    n = p.shape[0]
    half = dt.type(0.5)
    zero = dt.type(0.0)
    log_p = np.log(p)
    p_log_p = np.sum(p * log_p, axis=1)
    if workers > 1 and n >= 256:
        step = max(16, n // (workers * 16))
        chunks = [(p, p_log_p, i0, min(n, i0 + step), block, dt) for i0 in range(0, n, step)]
        d = np.zeros((n, n), dtype=dt)
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
            for i0, i1, sub in ex.map(_jsd_block_worker, chunks):
                d[i0:i1] = sub
        # Symmetrize upper triangle into lower triangle in-place (no second N x N allocation).
        sym_block = 1024
        for i0 in range(0, n, sym_block):
            i1 = min(n, i0 + sym_block)
            if i0 > 0:
                d[i0:i1, :i0] = d[:i0, i0:i1].T
            sub = d[i0:i1, i0:i1]
            tril = np.tril_indices(i1 - i0, k=-1)
            sub[tril] = sub.T[tril]
        return d
    d = np.zeros((n, n), dtype=dt)
    for i in range(n):
        pi = p[i]
        plpi = p_log_p[i]
        for j0 in range(i + 1, n, block):
            j1 = min(n, j0 + block)
            pj = p[j0:j1]
            m = half * (pi + pj)
            # JSD(p, q) = 0.5*(H(p) + H(q)) - H(m) => 0.5*(sum p log p + sum q log q) - sum m log m
            js = half * (plpi + p_log_p[j0:j1]) - np.sum(m * np.log(m), axis=1)
            np.maximum(js, zero, out=js)
            d[i, j0:j1] = js
            d[j0:j1, i] = js
    return d


def k_medoids(dist: np.ndarray, k: int, weights: np.ndarray | None = None) -> tuple[list[int], np.ndarray]:
    """Deterministic PAM k-medoids: greedy BUILD (each new medoid maximizes
    weighted total cost reduction, avoiding outlier singletons) + alternating
    update. Uses column blocking so large N (e.g. 43k) avoids N x N temporaries."""
    n = dist.shape[0]
    k = min(k, n)
    w = np.ones(n, dtype=np.float64) if weights is None else np.asarray(weights, dtype=np.float64)
    col_block = 2048
    # PAM BUILD: first medoid minimizes weighted total distance; each subsequent
    # medoid maximizes sum_i w_i * max(0, cur_min_d[i] - dist[i, cand]).
    totals = np.empty(n, dtype=np.float64)
    for j0 in range(0, n, col_block):
        j1 = min(n, j0 + col_block)
        totals[j0:j1] = w @ dist[:, j0:j1]
    first = int(np.argmin(totals))
    medoids = [first]
    cur_min = np.asarray(dist[:, first], dtype=np.float64).copy()
    while len(medoids) < k:
        gains = np.empty(n, dtype=np.float64)
        for j0 in range(0, n, col_block):
            j1 = min(n, j0 + col_block)
            diff = cur_min[:, None] - dist[:, j0:j1]
            np.maximum(diff, 0.0, out=diff)
            gains[j0:j1] = w @ diff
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
            best_local = members[int(np.argmin(w[members] @ sub))]
            if best_local != medoids[c]:
                medoids[c] = int(best_local)
                changed = True
        if not changed:
            break
    assign = np.argmin(dist[:, medoids], axis=1)
    return medoids, assign


def compute_family_weights(entries: list[tuple[str, int, Path, dict]], mode: str) -> np.ndarray | None:
    if mode == 'none':
        return None
    fams = [(e[3].get('family') or e[3].get('order') or e[0]) for e in entries]
    counts: dict[str, int] = {}
    for fam in fams:
        counts[fam] = counts.get(fam, 0) + 1
    if mode == 'inv_sqrt_family':
        return np.array([1.0 / math.sqrt(counts[f]) for f in fams], dtype=np.float64)
    if mode == 'inv_family':
        return np.array([1.0 / counts[f] for f in fams], dtype=np.float64)
    raise ValueError(f'unknown weighting mode: {mode}')


def compute_distance_matrix(
    entries: list[tuple[str, int, Path, dict]],
    workers: int = 1,
    dtype=np.float32,
) -> tuple[np.ndarray, list[float]]:
    """Compute the combined pairwise distance matrix (coding-hexamer JSD +
    0.5 * upstream motif PWM RMS + 0.5 * start-codon JSD) and per-entry GC.

    Accumulates the motif and start-codon terms in row blocks in-place so peak
    RAM stays near a single `N x N` `float32` matrix (~7.4 GB for N=43,000)."""
    dt = np.dtype(dtype)
    sigs = [parse_model_signature(e[2]) for e in entries]
    hex_m = np.stack([s[0] for s in sigs]).astype(dt, copy=False)
    motif_m = np.stack([s[1] for s in sigs]).astype(np.float64, copy=False)  # [N, 120]
    st_m = np.stack([s[2] for s in sigs]).astype(np.float64, copy=False)     # [N, 3]
    gcs = [s[3] for s in sigs]

    # Balanced coding hexamers (p50 ~0.14) + GC-orthogonal motif PWM (0.5 * p50 ~0.19) + starts.
    d = jsd_matrix(hex_m, workers=workers, dtype=dt)
    n = d.shape[0]
    sq = np.sum(motif_m * motif_m, axis=1)
    st_plp = np.sum(st_m * np.log(st_m), axis=1)
    inv_motif_dim = 1.0 / motif_m.shape[1]
    row_block = 1024
    for i0 in range(0, n, row_block):
        i1 = min(n, i0 + row_block)
        # Pairwise RMS Euclidean distance on the 30x4 upstream log-odds PWM.
        d2 = sq[i0:i1, None] + sq[None, :] - 2.0 * (motif_m[i0:i1] @ motif_m.T)
        np.maximum(d2, 0.0, out=d2)
        d[i0:i1] += (0.5 * np.sqrt(d2 * inv_motif_dim)).astype(dt)
        # Pairwise start-codon (3-dim) JSD.
        m_st = 0.5 * (st_m[i0:i1, None, :] + st_m[None, :, :])
        js_st = 0.5 * (st_plp[i0:i1, None] + st_plp[None, :]) - np.sum(m_st * np.log(m_st), axis=2)
        np.maximum(js_st, 0.0, out=js_st)
        d[i0:i1] += (0.5 * js_st).astype(dt)
    np.fill_diagonal(d, 0.0)
    return d, gcs


def cluster_table(
    entries: list[tuple[str, int, Path, dict]],
    k: int,
    prefix: str,
    weighting: str = 'none',
    workers: int = 1,
    dist_and_gcs: tuple[np.ndarray, list[float]] | None = None,
    medoids_only: bool = False,
) -> list[tuple[str, list[Path]]]:
    if not entries:
        return []
    dist, gcs = dist_and_gcs if dist_and_gcs is not None else compute_distance_matrix(entries, workers=workers)

    weights = compute_family_weights(entries, weighting)
    medoids, assign = k_medoids(dist, k, weights=weights)
    clusters = []
    # Sort clusters by medoid GC (tie-broken by genome_id) for deterministic output.
    order = sorted(range(len(medoids)), key=lambda c: (gcs[medoids[c]], entries[medoids[c]][0]))
    for rank, c in enumerate(order):
        if medoids_only:
            members = [entries[medoids[c]][2]]
        else:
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
    p.add_argument('--n-bact', type=int, default=900, help='max Bacterial clades (0 = all)')
    p.add_argument('--n-arch', type=int, default=170, help='max Archaeal clades (0 = all)')
    p.add_argument('--n-t4', type=int, default=30, help='max table-4 clades (0 = all)')
    p.add_argument('--n-t25', type=int, default=30, help='max table-25 clades (0 = all)')
    p.add_argument('--hq-tier', choices=('strict', 'mimag'), default='strict',
                   help='HQ filter: strict (comp>=95, cont<2, <=100 ctgs) or mimag (comp>=90, cont<5, gunc)')
    p.add_argument('--include-no-genus', action='store_true',
                   help='include HQ genomes without a GTDB genus label via lowest-rank fallback clade')
    p.add_argument('--weighting', choices=('none', 'inv_sqrt_family', 'inv_family'), default='none',
                   help='per-genome PAM weighting across families')
    p.add_argument('--model', default='coding-start-context-mix-length-beta-seed-overlap-gen-stopfree')
    p.add_argument('--models-dir', default=str(paths.GENERATED_DIR / 'bank_models'))
    p.add_argument('--binary', default=str(paths.STARTLE_BIN))
    p.add_argument('--workers', type=int, default=8)
    a = p.parse_args(argv)

    t0 = time.monotonic()
    rows = select_hq_genera(a.n_bact, a.n_arch, a.n_t4, a.n_t25,
                            hq_tier=a.hq_tier, include_no_genus=a.include_no_genus)
    nb = sum(r['cluster_group'] == 'b11' for r in rows)
    na = sum(r['cluster_group'] == 'a11' for r in rows)
    n4 = sum(r['cluster_group'] == 't4' for r in rows)
    n25 = sum(r['cluster_group'] == 't25' for r in rows)
    print(f'Selected {len(rows)} HQ genomes (tier={a.hq_tier} no_genus={a.include_no_genus} '
          f'b11={nb} a11={na} t4={n4} t25={n25}; 0 benchmark families)', flush=True)

    models_dir = Path(a.models_dir)
    models_dir.mkdir(parents=True, exist_ok=True)
    with concurrent.futures.ProcessPoolExecutor(max_workers=a.workers) as ex:
        trained = list(ex.map(_train_one, [(r, a.binary, a.model, models_dir) for r in rows]))
    print(f'Trained/loaded {len(trained)} models in {time.monotonic() - t0:.1f}s', flush=True)

    b11 = [e for e in trained if e[3]['cluster_group'] == 'b11']
    a11 = [e for e in trained if e[3]['cluster_group'] == 'a11']
    t4 = [e for e in trained if e[3]['cluster_group'] == 't4']
    t25 = [e for e in trained if e[3]['cluster_group'] == 't25']
    clusters = (cluster_table(b11, a.k_bact, 'b11', weighting=a.weighting, workers=a.workers)
                + cluster_table(a11, a.k_arch, 'a11', weighting=a.weighting, workers=a.workers)
                + cluster_table(t4, a.k4, 't4', weighting='none', workers=a.workers)
                + cluster_table(t25, a.k25, 't25', weighting='none', workers=a.workers))

    out_path = Path(a.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    plain_path = out_path.with_suffix('') if out_path.name.endswith('.gz') else out_path
    spec_path = plain_path.with_suffix('.spec.tsv')
    with open(spec_path, 'w') as f:
        for name, mpaths in clusters:
            for mp in mpaths:
                f.write(f'{name}\t{mp}\n')
    bank_comment = (f"spire-hq-holdout tier={a.hq_tier} no_genus={a.include_no_genus} "
                    f"weight={a.weighting} b11={nb}->{a.k_bact} a11={na}->{a.k_arch} "
                    f"t4={n4}->{a.k4} t25={n25}->{a.k25} model={a.model}")
    subprocess.run([a.binary, 'bank', 'build', '-o', str(out_path),
                    '--spec', str(spec_path), '--comment', bank_comment], check=True)
    print(f'Built {out_path} ({len(clusters)} models, {out_path.stat().st_size / 1e6:.2f} MB) in {time.monotonic() - t0:.1f}s', flush=True)
    return 0


if __name__ == '__main__':
    sys.exit(main())
