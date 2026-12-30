"""Metagenomic fragment benchmark (results: RESULTS.md, "Fragments: metagenomic mode").

Cuts genomes into fixed-length simulated contigs (e.g. 0.5, 1, 2, 5, 10, 20,
50, 100, 200 kb), projects reference genes, verified/silver starts, and
Condition 1 (full-genome self-trained) gene calls onto those fragments, and
evaluates:

- Condition 2 (oracle model): full-genome startle model (`--save-model` /
  `--load-model`) run frozen on the fragments — isolates fragmentation loss
  (edges, partial genes, short-fragment rules) from model selection;
- Single-contig self-training: startle trained independently on each fragment
  (for the long-contig self-training threshold sweep, 20–200 kb);
- Baseline: `pyrodigal -p meta` on the same fragments (and `pyrodigal -p
  single` on the full genome as its Condition 1).

Both agreement with Condition 1 and absolute accuracy against the reference
annotation + verified/silver starts are reported, stratified by fragment length
and by gene partiality (complete vs partial).

    pixi run python -m bench.fragments [--lengths 500,1000,...] [--model M] [GENOME_ID ...]
"""

from __future__ import annotations

import argparse
import concurrent.futures
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path

from . import datasets, gff, paths, reference, seqio

DEFAULT_LENGTHS = (500, 1000, 2000, 5000, 10000, 20000, 50000, 100000, 200000)

# Minimum projected gene length (bp) expected to be callable on a fragment
# (matches startle's MIN_GENE_LEN = 90 bp).
MIN_PROJECTED_BP = 90


@dataclass(frozen=True)
class Fragment:
    """A simulated contig cut from `seqid` at 0-based half-open `[start, end)`."""
    frag_id: str
    seqid: str
    start: int   # 0-based inclusive
    end: int     # 0-based exclusive
    seq: str

    @property
    def length(self) -> int:
        return self.end - self.start


@dataclass(frozen=True)
class ProjectedGene:
    """A gene projected into a fragment's 1-based inclusive coordinates."""
    frag_id: str
    strand: str
    left: int
    right: int
    start_partial: bool
    stop_partial: bool
    key: tuple         # 3' key in fragment coordinates
    five_prime: int | None  # 1-based 5' coordinate in fragment, None if start_partial


def fragment_genome(seqs: dict[str, str], length: int) -> list[Fragment]:
    """Tile each contig of `seqs` into non-overlapping fragments of `length` bp.

    Trailing remainders shorter than `length` are omitted so every fragment in
    the bucket has the exact target length.
    """
    out: list[Fragment] = []
    for seqid, seq in seqs.items():
        n = len(seq)
        pos = 0
        while pos + length <= n:
            end = pos + length
            fid = f'{seqid}__frag_{pos}_{end}'
            out.append(Fragment(fid, seqid, pos, end, seq[pos:end]))
            pos = end
    return out


def write_fragments_fasta(frags: list[Fragment], path: Path) -> None:
    with open(path, 'w') as f:
        for fr in frags:
            f.write(f'>{fr.frag_id}\n{fr.seq}\n')


def cds_key(c: gff.CDS) -> tuple:
    """3' key of a predicted CDS on a linear fragment.

    For 3'-complete genes, this is the exact stop coordinate `(seqid, strand,
    stop3)` (identical to `reference.key_of`). For 3'-partial genes running off
    a fragment edge, both startle and pyrodigal trim to the last full codon at
    the edge (phase 0), so `(seqid, strand, '3p', edge_coord)` uniquely
    identifies the reading frame at that edge.
    """
    edge = c.right if c.strand == '+' else c.left
    if c.stop_partial:
        return (c.seqid, c.strand, '3p', edge)
    return (c.seqid, c.strand, edge)


def cds_five_prime(c: gff.CDS) -> int | None:
    if c.start_partial:
        return None
    return c.left if c.strand == '+' else c.right


def project_gene(
    frag: Fragment,
    strand: str,
    g_left: int,
    g_right: int,
    min_bp: int = MIN_PROJECTED_BP,
) -> ProjectedGene | None:
    """Project a complete linear gene `[g_left, g_right]` (1-based inclusive on
    `frag.seqid`) into `frag` (which spans 1-based `[frag.start+1, frag.end]`).

    Cut ends are trimmed inward to the nearest in-frame full-codon boundary,
    matching both startle's and pyrodigal's partial-gene GFF coordinates.
    Returns None if the projected coding span is shorter than `min_bp`.
    """
    f_left = frag.start + 1
    f_right = frag.end
    if g_right < f_left or g_left > f_right:
        return None
    cut_left = g_left < f_left
    cut_right = g_right > f_right
    # Raw overlap in 1-based genomic coordinates.
    ol = max(g_left, f_left)
    or_ = min(g_right, f_right)
    # Trim cut edges inward to full codons in the gene's reading frame.
    # On '+', codon bases start at g_left + 3k; on '-', codons start at g_right - 3k
    # (so 1-based inclusive [g_left, g_right] has length a multiple of 3, meaning
    # g_left + 3k aligns with codons on BOTH strands!).
    if cut_left:
        rem = (ol - g_left) % 3
        if rem:
            ol += 3 - rem
    if cut_right:
        rem = (g_right - or_) % 3
        if rem:
            or_ -= 3 - rem
    if or_ < ol or (or_ - ol + 1) < min_bp:
        return None
    # Convert to 1-based fragment coordinates.
    fl = ol - frag.start
    fr = or_ - frag.start
    if strand == '+':
        start_partial, stop_partial = cut_left, cut_right
        edge = fr
        five = None if start_partial else fl
    else:
        start_partial, stop_partial = cut_right, cut_left
        edge = fl
        five = None if start_partial else fr
    key = (frag.frag_id, strand, '3p', edge) if stop_partial else (frag.frag_id, strand, edge)
    return ProjectedGene(frag.frag_id, strand, fl, fr, start_partial, stop_partial, key, five)


def project_intervals(
    frags: list[Fragment],
    genes: list[tuple[str, str, int, int]],
    min_bp: int = MIN_PROJECTED_BP,
) -> dict[tuple, ProjectedGene]:
    """Project `(seqid, strand, left, right)` genes onto `frags`, keyed by 3' key."""
    by_seq: dict[str, list[Fragment]] = {}
    for fr in frags:
        by_seq.setdefault(fr.seqid, []).append(fr)
    out: dict[tuple, ProjectedGene] = {}
    for seqid, strand, g_left, g_right in genes:
        for fr in by_seq.get(seqid, ()):
            if fr.end < g_left:
                continue
            if fr.start + 1 > g_right:
                break
            pg = project_gene(fr, strand, g_left, g_right, min_bp=min_bp)
            if pg is not None:
                out[pg.key] = pg
    return out


def project_reference(frags: list[Fragment], ref: reference.Reference, min_bp: int = MIN_PROJECTED_BP):
    """Project `ref.genes`, `ref.excluded`, `ref.verified` and `ref.silver` onto `frags`.

    Origin-spanning genes (where `left > right`) are skipped.
    """
    def to_intervals(mapping: dict[tuple, int]) -> list[tuple[str, str, int, int]]:
        ivs = []
        for (seqid, strand, stop3), start5 in mapping.items():
            left, right = (start5, stop3) if strand == '+' else (stop3, start5)
            if left <= right:
                ivs.append((seqid, strand, left, right))
        return ivs

    genes = project_intervals(frags, to_intervals(ref.genes), min_bp=min_bp)
    # Also project excluded reference genes (no min_bp cutoff) so calls on them
    # are not penalized as false positives, matching evaluate.py.
    excl_ivs = []
    for (seqid, strand, stop3), _reason in ref.excluded.items():
        # Excluded keys only have stop3; match any fragment containing stop3.
        excl_ivs.append((seqid, strand, stop3))
    by_seq: dict[str, list[Fragment]] = {}
    for fr in frags:
        by_seq.setdefault(fr.seqid, []).append(fr)
    excluded_keys: set[tuple] = set()
    for seqid, strand, stop3 in excl_ivs:
        for fr in by_seq.get(seqid, ()):
            if fr.start + 1 <= stop3 <= fr.end:
                excluded_keys.add((fr.frag_id, strand, stop3 - fr.start))
                break

    verified = project_intervals(frags, to_intervals(ref.verified), min_bp=min_bp) if ref.verified else {}
    silver = project_intervals(frags, to_intervals(ref.silver), min_bp=min_bp) if ref.silver else {}
    return genes, excluded_keys, verified, silver


def project_cds(frags: list[Fragment], cds: list[gff.CDS], min_bp: int = MIN_PROJECTED_BP) -> dict[tuple, ProjectedGene]:
    """Project full-genome predicted CDSs (Condition 1) onto `frags`."""
    ivs = [(c.seqid, c.strand, c.left, c.right) for c in cds if not c.start_partial and not c.stop_partial]
    return project_intervals(frags, ivs, min_bp=min_bp)


def score_fragments(
    preds: list[gff.CDS],
    truth: dict[tuple, ProjectedGene],
    excluded: set[tuple] | None = None,
    starts_truth: dict[tuple, ProjectedGene] | None = None,
) -> dict[str, int]:
    """Score fragment predictions against projected `truth` genes (reference or Condition 1).

    Returns raw integer counts so metrics can be pooled across genomes.
    Splits 3' sensitivity and precision by complete (`!start_partial and !stop_partial`)
    vs partial genes (5'-partial, 3'-partial, or both).
    """
    excluded = excluded or set()
    by_key: dict[tuple, gff.CDS] = {}
    for c in preds:
        k = cds_key(c)
        if k not in by_key:
            by_key[k] = c

    tp = tp_comp = tp_part = 0
    n_truth = len(truth)
    n_truth_comp = sum(not g.start_partial and not g.stop_partial for g in truth.values())
    n_truth_part = n_truth - n_truth_comp
    n_truth_p5 = sum(g.start_partial and not g.stop_partial for g in truth.values())
    n_truth_p3 = sum(not g.start_partial and g.stop_partial for g in truth.values())
    n_truth_p11 = sum(g.start_partial and g.stop_partial for g in truth.values())
    tp_p5 = tp_p3 = tp_p11 = 0

    for k, g in truth.items():
        if k in by_key:
            tp += 1
            if not g.start_partial and not g.stop_partial:
                tp_comp += 1
            else:
                tp_part += 1
                if g.start_partial and not g.stop_partial:
                    tp_p5 += 1
                elif not g.start_partial and g.stop_partial:
                    tp_p3 += 1
                else:
                    tp_p11 += 1

    # Precision: ignore predictions matching excluded stops.
    n_pred = n_pred_comp = n_pred_part = 0
    fp_comp = fp_part = 0
    for k, c in by_key.items():
        if k in excluded and k not in truth:
            continue
        is_comp = not c.start_partial and not c.stop_partial
        n_pred += 1
        if is_comp:
            n_pred_comp += 1
            if k not in truth:
                fp_comp += 1
        else:
            n_pred_part += 1
            if k not in truth:
                fp_part += 1

    # Start accuracy on non-5'-partial genes whose 3' key is found.
    st_src = starts_truth if starts_truth is not None else truth
    st_found = st_correct = st_long = st_short = 0
    for k, g in st_src.items():
        if g.start_partial or g.five_prime is None:
            continue
        c = by_key.get(k)
        if c is None or c.start_partial:
            continue
        st_found += 1
        p5 = cds_five_prime(c)
        if p5 == g.five_prime:
            st_correct += 1
        else:
            off = (g.five_prime - p5) if g.strand == '+' else (p5 - g.five_prime)
            if off > 0:
                st_long += 1
            else:
                st_short += 1

    return {
        'n_truth': n_truth, 'n_truth_comp': n_truth_comp, 'n_truth_part': n_truth_part,
        'n_truth_p5': n_truth_p5, 'n_truth_p3': n_truth_p3, 'n_truth_p11': n_truth_p11,
        'tp': tp, 'tp_comp': tp_comp, 'tp_part': tp_part,
        'tp_p5': tp_p5, 'tp_p3': tp_p3, 'tp_p11': tp_p11,
        'n_pred': n_pred, 'n_pred_comp': n_pred_comp, 'n_pred_part': n_pred_part,
        'fp': fp_comp + fp_part, 'fp_comp': fp_comp, 'fp_part': fp_part,
        'st_found': st_found, 'st_correct': st_correct, 'st_long': st_long, 'st_short': st_short,
    }


def _add_counts(acc: dict[str, int], cur: dict[str, int]) -> None:
    for k, v in cur.items():
        acc[k] = acc.get(k, 0) + v


def _parse_bank_choices(stderr: str, true_table: int) -> dict:
    """Parse `-v` lines from `startle --load-bank`: table accuracy and |dGC|."""
    n = ok_tbl = 0
    dgcs = []
    for line in stderr.splitlines():
        if not line.startswith('startle: contig='):
            continue
        kv = dict(tok.split('=', 1) for tok in line.split()[1:] if '=' in tok)
        n += 1
        if int(kv['table']) == true_table:
            ok_tbl += 1
        dgcs.append(float(kv['dgc']))
    return {'n_frags': n, 'tbl_ok': ok_tbl, 'dgcs': dgcs}


def _run_genome(args):
    genome, sources, binary, model, lengths, run_self, run_pyrodigal, bank_path, use_meta, gc_window, adapt_prior = args
    files = datasets.genome_files(genome.genome_id, sources)
    ref = reference.load_reference(genome.genome_id, files.genome, files.reference, files.verified,
                                   genome.translation_table, files.silver)
    seqs = seqio.read_fasta(files.genome)
    tbl = str(genome.translation_table)

    results = {}  # (method, length) -> {'ref': ..., 'c1': ..., 'ver': ..., 'sil': ..., 'bank': ..., 'sec': ..., 'bp': ...}
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        # Condition 1: full-genome self-trained startle (and save its model).
        st_full_gff = td / 'st_full.gff'
        st_model = td / 'st.model'
        subprocess.run([binary, 'predict', '-i', str(files.genome), '-o', str(st_full_gff), '-g', tbl,
                        '--model', model, '--save-model', str(st_model)],
                       check=True, capture_output=True)
        st_full_cds = gff.read_cds(st_full_gff)

        pr_full_cds = None
        if run_pyrodigal:
            pr_full_gff = td / 'pr_full.gff'
            subprocess.run(['pyrodigal', '-i', str(files.genome), '-o', str(pr_full_gff),
                            '-f', 'gff', '-g', tbl, '-p', 'single', '-j', '1'],
                           check=True, capture_output=True)
            pr_full_cds = gff.read_cds(pr_full_gff)

        for L in lengths:
            frags = fragment_genome(seqs, L)
            if not frags:
                continue
            fa = td / f'frags_{L}.fna'
            write_fragments_fasta(frags, fa)
            total_bp = sum(fr.length for fr in frags)
            ref_genes, ref_excl, ver_genes, sil_genes = project_reference(frags, ref)
            st_c1 = project_cds(frags, st_full_cds)

            # Condition 2: oracle full-genome startle model on fragments.
            out_oracle = td / f'st_oracle_{L}.gff'
            t_s = time.monotonic()
            subprocess.run([binary, 'predict', '-i', str(fa), '-o', str(out_oracle), '--load-model', str(st_model)],
                           check=True, capture_output=True)
            dt_oracle = time.monotonic() - t_s
            preds = gff.read_cds(out_oracle)
            results[('startle-oracle', L)] = {
                'ref': score_fragments(preds, ref_genes, ref_excl),
                'c1': score_fragments(preds, st_c1),
                'ver': score_fragments(preds, ref_genes, ref_excl, ver_genes) if ver_genes else {},
                'sil': score_fragments(preds, ref_genes, ref_excl, sil_genes) if sil_genes else {},
                'sec': dt_oracle, 'bp': total_bp,
            }

            if use_meta:
                out_meta = td / f'st_meta_{L}.gff'
                cmd_m = [binary, 'predict', '-i', str(fa), '-o', str(out_meta), '--meta', '-v']
                if bank_path is not None:
                    cmd_m += ['--bank', bank_path]
                if gc_window is not None:
                    cmd_m += ['--gc-window', str(gc_window)]
                if adapt_prior is not None:
                    cmd_m += ['--adapt-prior', str(adapt_prior)]
                t_s = time.monotonic()
                p_meta = subprocess.run(cmd_m, check=True, capture_output=True, text=True)
                dt_meta = time.monotonic() - t_s
                mpreds = gff.read_cds(out_meta)
                results[('startle-meta', L)] = {
                    'ref': score_fragments(mpreds, ref_genes, ref_excl),
                    'c1': score_fragments(mpreds, st_c1),
                    'ver': score_fragments(mpreds, ref_genes, ref_excl, ver_genes) if ver_genes else {},
                    'sil': score_fragments(mpreds, ref_genes, ref_excl, sil_genes) if sil_genes else {},
                    'bank': _parse_bank_choices(p_meta.stderr, genome.translation_table),
                    'sec': dt_meta, 'bp': total_bp,
                }

            if bank_path is not None and not use_meta:
                # Condition 3: metagenomic model bank (no oracle).
                out_bank = td / f'st_bank_{L}.gff'
                cmd = [binary, 'predict', '-i', str(fa), '-o', str(out_bank), '--bank', bank_path, '-v']
                if gc_window is not None:
                    cmd += ['--gc-window', str(gc_window)]
                t_s = time.monotonic()
                p_bank = subprocess.run(cmd, check=True, capture_output=True, text=True)
                dt_bank = time.monotonic() - t_s
                bpreds = gff.read_cds(out_bank)
                results[('startle-bank', L)] = {
                    'ref': score_fragments(bpreds, ref_genes, ref_excl),
                    'c1': score_fragments(bpreds, st_c1),
                    'ver': score_fragments(bpreds, ref_genes, ref_excl, ver_genes) if ver_genes else {},
                    'sil': score_fragments(bpreds, ref_genes, ref_excl, sil_genes) if sil_genes else {},
                    'bank': _parse_bank_choices(p_bank.stderr, genome.translation_table),
                    'sec': dt_bank, 'bp': total_bp,
                }
                if adapt_prior is not None:
                    out_ad = td / f'st_bank_ad_{L}.gff'
                    cmd_ad = [binary, 'predict', '-i', str(fa), '-o', str(out_ad), '--bank', bank_path,
                              '--adapt-prior', str(adapt_prior)]
                    if gc_window is not None:
                        cmd_ad += ['--gc-window', str(gc_window)]
                    t_s = time.monotonic()
                    subprocess.run(cmd_ad, check=True, capture_output=True, text=True)
                    dt_ad = time.monotonic() - t_s
                    apreds = gff.read_cds(out_ad)
                    results[('startle-adapt', L)] = {
                        'ref': score_fragments(apreds, ref_genes, ref_excl),
                        'c1': score_fragments(apreds, st_c1),
                        'ver': score_fragments(apreds, ref_genes, ref_excl, ver_genes) if ver_genes else {},
                        'sil': score_fragments(apreds, ref_genes, ref_excl, sil_genes) if sil_genes else {},
                        'sec': dt_ad, 'bp': total_bp,
                    }

            if run_self and L >= 10000:
                # Self-training each fragment independently (long-contig threshold sweep).
                # Cap to at most 40 fragments per genome for speed at 10-20 kb.
                sub_frags = frags[:40]
                sub_ref, sub_excl, sub_ver, sub_sil = project_reference(sub_frags, ref)
                sub_c1 = project_cds(sub_frags, st_full_cds)
                self_preds: list[gff.CDS] = []
                for fr in sub_frags:
                    sfa = td / 'one.fna'
                    sout = td / 'one.gff'
                    sfa.write_text(f'>{fr.frag_id}\n{fr.seq}\n')
                    subprocess.run([binary, 'predict', '-i', str(sfa), '-o', str(sout), '-g', tbl, '--model', model],
                                   check=True, capture_output=True)
                    self_preds.extend(gff.read_cds(sout))
                results[('startle-self', L)] = {
                    'ref': score_fragments(self_preds, sub_ref, sub_excl),
                    'c1': score_fragments(self_preds, sub_c1),
                    'ver': score_fragments(self_preds, sub_ref, sub_excl, sub_ver) if sub_ver else {},
                    'sil': score_fragments(self_preds, sub_ref, sub_excl, sub_sil) if sub_sil else {},
                }

            if run_pyrodigal:
                pr_c1 = project_cds(frags, pr_full_cds)
                out_pr = td / f'pr_meta_{L}.gff'
                t_s = time.monotonic()
                subprocess.run(['pyrodigal', '-i', str(fa), '-o', str(out_pr), '-f', 'gff', '-p', 'meta', '-j', '1'],
                               check=True, capture_output=True)
                dt_pr = time.monotonic() - t_s
                ppreds = gff.read_cds(out_pr)
                results[('pyrodigal-meta', L)] = {
                    'ref': score_fragments(ppreds, ref_genes, ref_excl),
                    'c1': score_fragments(ppreds, pr_c1),
                    'ver': score_fragments(ppreds, ref_genes, ref_excl, ver_genes) if ver_genes else {},
                    'sil': score_fragments(ppreds, ref_genes, ref_excl, sil_genes) if sil_genes else {},
                    'sec': dt_pr, 'bp': total_bp,
                }
    return genome.genome_id, results


def _safe_pct(num: int, den: int) -> float | None:
    return None if den == 0 else round(100.0 * num / den, 4)


def evaluate_meta_on_fragments(
    lengths: tuple[int, ...] = (500, 2000, 10000, 20000, 50000, 200000),
    bank_path: str | Path | None = None,
    binary: str | Path = paths.STARTLE_BIN,
    mode: str = 'startle-meta',
    gc_window: float | None = None,
    adapt_prior: float | None = None,
) -> list[dict]:
    """Evaluate `startle predict --meta --bank <bank_path>` (or `pyrodigal -p meta`)
    single-threaded across all benchmark genomes and fragment `lengths`.

    Returns one summary dict per length with sensitivity, precision, F1,
    verified/silver start accuracy, table-choice accuracy, `|dGC|` quantiles,
    and single-thread throughput (`mb_per_sec`)."""
    genomes = datasets.load_manifest()
    datasets.require_downloaded(genomes)
    sources = datasets.load_sources()

    pooled: dict[int, dict[str, dict[str, int]]] = {}
    timing: dict[int, list[float]] = {}
    bank_diag: dict[int, dict] = {}

    with tempfile.TemporaryDirectory() as td_str:
        td = Path(td_str)
        for genome in genomes:
            files = datasets.genome_files(genome.genome_id, sources)
            ref = reference.load_reference(
                genome.genome_id, files.genome, files.reference, files.verified,
                genome.translation_table, files.silver,
            )
            seqs = seqio.read_fasta(files.genome)
            for L in lengths:
                frags = fragment_genome(seqs, L)
                if not frags:
                    continue
                fa = td / f'{genome.genome_id}_{L}.fna'
                out = td / f'{genome.genome_id}_{L}.gff'
                write_fragments_fasta(frags, fa)
                total_bp = sum(fr.length for fr in frags)
                ref_genes, ref_excl, ver_genes, sil_genes = project_reference(frags, ref)

                if mode == 'startle-meta':
                    cmd = [str(binary), 'predict', '-i', str(fa), '-o', str(out), '--meta', '-v']
                    if bank_path is not None:
                        cmd += ['--bank', str(bank_path)]
                    if gc_window is not None:
                        cmd += ['--gc-window', str(gc_window)]
                    if adapt_prior is not None:
                        cmd += ['--adapt-prior', str(adapt_prior)]
                elif mode == 'pyrodigal-meta':
                    cmd = ['pyrodigal', '-i', str(fa), '-o', str(out), '-f', 'gff', '-p', 'meta', '-j', '1']
                else:
                    raise ValueError(f'unknown mode: {mode}')

                t_s = time.monotonic()
                proc = subprocess.run(cmd, check=True, capture_output=True, text=True)
                dt = time.monotonic() - t_s
                preds = gff.read_cds(out)

                slot = pooled.setdefault(L, {'ref': {}, 'ver': {}, 'sil': {}})
                _add_counts(slot['ref'], score_fragments(preds, ref_genes, ref_excl))
                if ver_genes:
                    _add_counts(slot['ver'], score_fragments(preds, ref_genes, ref_excl, ver_genes))
                if sil_genes:
                    _add_counts(slot['sil'], score_fragments(preds, ref_genes, ref_excl, sil_genes))
                tm = timing.setdefault(L, [0.0, 0.0])
                tm[0] += dt
                tm[1] += total_bp
                if mode == 'startle-meta':
                    bc = _parse_bank_choices(proc.stderr, genome.translation_table)
                    bd = bank_diag.setdefault(L, {'n_frags': 0, 'tbl_ok': 0, 'dgcs': []})
                    bd['n_frags'] += bc['n_frags']
                    bd['tbl_ok'] += bc['tbl_ok']
                    bd['dgcs'].extend(bc['dgcs'])
                fa.unlink(missing_ok=True)
                out.unlink(missing_ok=True)

    rows: list[dict] = []
    for L in lengths:
        if L not in pooled:
            continue
        r = pooled[L]['ref']
        v = pooled[L]['ver']
        s = pooled[L]['sil']
        sens = _safe_pct(r['tp'], r['n_truth'])
        prec = _safe_pct(r['tp'], r['n_pred'])
        f1 = round(2.0 * sens * prec / (sens + prec), 4) if sens and prec and (sens + prec) > 0 else None
        tm = timing[L]
        bd = bank_diag.get(L)
        if bd and bd['dgcs']:
            ds = sorted(bd['dgcs'])
            dgc_p50 = round(ds[min(len(ds) - 1, int(0.50 * len(ds)))], 4)
            dgc_p95 = round(ds[min(len(ds) - 1, int(0.95 * len(ds)))], 4)
            tbl_acc = _safe_pct(bd['tbl_ok'], bd['n_frags'])
        else:
            dgc_p50 = dgc_p95 = tbl_acc = None
        rows.append({
            'len_bp': L,
            'sens': sens,
            'prec': prec,
            'f1': f1,
            'comp_sens': _safe_pct(r['tp_comp'], r['n_truth_comp']),
            'part_sens': _safe_pct(r['tp_part'], r['n_truth_part']),
            'ver_start': _safe_pct(v.get('st_correct', 0), v.get('st_found', 0)),
            'sil_start': _safe_pct(s.get('st_correct', 0), s.get('st_found', 0)),
            'tbl_acc': tbl_acc,
            'dgc_p50': dgc_p50,
            'dgc_p95': dgc_p95,
            'sec': round(tm[0], 3),
            'mb_per_sec': round((tm[1] / 1e6) / tm[0], 3) if tm[0] > 0 else None,
        })
    return rows


def _pct(num: int, den: int) -> str:
    return '   -  ' if den == 0 else f'{100.0 * num / den:6.2f}'


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog='python -m bench.fragments', description=__doc__.split('\n\n')[0])
    p.add_argument('--binary', default=str(paths.STARTLE_BIN), help='startle binary (default: release build)')
    p.add_argument('--model', default='coding-start-context-mix-length-beta-seed-overlap-gen-stopfree')
    p.add_argument('--lengths', default=','.join(map(str, DEFAULT_LENGTHS)),
                   help='comma-separated fragment lengths in bp')
    p.add_argument('--meta', action='store_true', help='evaluate built-in `startle --meta` mode')
    p.add_argument('--bank', default=None, help='path to startle-bank v1 file for Condition 3')
    p.add_argument('--gc-window', type=float, default=None, help='GC pre-filter window for --meta / --bank')
    p.add_argument('--adapt-prior', type=float, default=None, help='MAP adaptation prior genes for --meta / --bank')
    p.add_argument('--self-train', action='store_true', help='also run single-contig self-training (>= 10 kb)')
    p.add_argument('--no-pyrodigal', action='store_true', help='skip pyrodigal -p meta baseline')
    p.add_argument('--workers', type=int, default=8)
    p.add_argument('genomes', nargs='*', help='genome IDs (default: all in manifest)')
    a = p.parse_args(argv)

    lengths = [int(x) for x in a.lengths.split(',') if x.strip()]
    genomes = datasets.load_manifest()
    if a.genomes:
        wanted = set(a.genomes)
        unknown = wanted - {g.genome_id for g in genomes}
        if unknown:
            p.error(f'unknown genome(s): {", ".join(sorted(unknown))}')
        genomes = [g for g in genomes if g.genome_id in wanted]
    datasets.require_downloaded(genomes)
    sources = datasets.load_sources()

    t0 = time.monotonic()
    pooled: dict[tuple[str, int], dict[str, dict[str, int]]] = {}
    timing: dict[tuple[str, int], list[float]] = {}  # [sec, bp]
    bank_diag: dict[int, dict] = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=a.workers) as ex:
        jobs = [(g, sources, a.binary, a.model, lengths, a.self_train, not a.no_pyrodigal,
                 a.bank, a.meta, a.gc_window, a.adapt_prior) for g in genomes]
        for _gid, res in ex.map(_run_genome, jobs):
            for key, dicts in res.items():
                slot = pooled.setdefault(key, {'ref': {}, 'c1': {}, 'ver': {}, 'sil': {}})
                for k in ('ref', 'c1', 'ver', 'sil'):
                    if k in dicts:
                        _add_counts(slot[k], dicts[k])
                if 'sec' in dicts:
                    tm = timing.setdefault(key, [0.0, 0.0])
                    tm[0] += dicts['sec']
                    tm[1] += dicts['bp']
                if 'bank' in dicts:
                    bd = bank_diag.setdefault(key[1], {'n_frags': 0, 'tbl_ok': 0, 'dgcs': []})
                    bd['n_frags'] += dicts['bank']['n_frags']
                    bd['tbl_ok'] += dicts['bank']['tbl_ok']
                    bd['dgcs'].extend(dicts['bank']['dgcs'])

    methods = (['startle-oracle']
               + (['startle-meta'] if a.meta else [])
               + (['startle-bank'] if a.bank and not a.meta else [])
               + (['startle-adapt'] if a.bank and not a.meta and a.adapt_prior is not None else [])
               + (['startle-self'] if a.self_train else [])
               + ([] if a.no_pyrodigal else ['pyrodigal-meta']))
    print(f'\n== Fragment benchmark ({len(genomes)} genomes, model={a.model}, {time.monotonic() - t0:.1f}s) ==\n')
    print('=== Absolute accuracy vs Reference (and verified/silver starts) ===')
    print(f'{"method":15s} {"len_bp":>7s} | {"sens":>6s} {"prec":>6s} {"comp_s":>6s} {"part_s":>6s} {"p5_s":>6s} {"p3_s":>6s} {"p11_s":>6s} | {"part_p":>6s} | {"ver%":>6s} {"sil%":>6s} | {"Mb/s":>5s}')
    for L in lengths:
        for m in methods:
            if (m, L) not in pooled:
                continue
            r = pooled[(m, L)]['ref']
            v = pooled[(m, L)]['ver']
            s = pooled[(m, L)]['sil']
            tm = timing.get((m, L))
            mbs = f'{(tm[1] / 1e6) / tm[0]:5.2f}' if tm and tm[0] > 0 else '  -  '
            print(f'{m:15s} {L:7d} | {_pct(r["tp"], r["n_truth"])} {_pct(r["tp"], r["n_pred"])} '
                  f'{_pct(r["tp_comp"], r["n_truth_comp"])} {_pct(r["tp_part"], r["n_truth_part"])} '
                  f'{_pct(r["tp_p5"], r["n_truth_p5"])} {_pct(r["tp_p3"], r["n_truth_p3"])} {_pct(r["tp_p11"], r["n_truth_p11"])} | '
                  f'{_pct(r["tp_part"], r["n_pred_part"])} | '
                  f'{_pct(v.get("st_correct", 0), v.get("st_found", 0))} {_pct(s.get("st_correct", 0), s.get("st_found", 0))} | {mbs}')

    print('\n=== Agreement with Condition 1 (full-genome self-trained calls) ===')
    print(f'{"method":15s} {"len_bp":>7s} | {"c1_rec":>6s} {"c1_prc":>6s} {"comp_r":>6s} {"part_r":>6s} {"p5_r":>6s} {"p3_r":>6s} {"p11_r":>6s} | {"st_agr":>6s}')
    for L in lengths:
        for m in methods:
            if (m, L) not in pooled:
                continue
            c = pooled[(m, L)]['c1']
            print(f'{m:15s} {L:7d} | {_pct(c["tp"], c["n_truth"])} {_pct(c["tp"], c["n_pred"])} '
                  f'{_pct(c["tp_comp"], c["n_truth_comp"])} {_pct(c["tp_part"], c["n_truth_part"])} '
                  f'{_pct(c["tp_p5"], c["n_truth_p5"])} {_pct(c["tp_p3"], c["n_truth_p3"])} {_pct(c["tp_p11"], c["n_truth_p11"])} | '
                  f'{_pct(c["st_correct"], c["st_found"])}')
    if bank_diag:
        print('\n=== Bank selection diagnostics (table accuracy and |model_gc - contig_gc|) ===')
        print(f'{"len_bp":>7s} | {"n_frags":>7s} {"tbl_acc":>7s} | {"dgc_p50":>7s} {"dgc_p95":>7s} {"dgc_p99":>7s} {"dgc_max":>7s}')
        for L in lengths:
            bd = bank_diag.get(L)
            if not bd or not bd['dgcs']:
                continue
            ds = sorted(bd['dgcs'])
            q = lambda p: ds[min(len(ds) - 1, int(p * len(ds)))]
            print(f'{L:7d} | {bd["n_frags"]:7d} {_pct(bd["tbl_ok"], bd["n_frags"]):>7s} | '
                  f'{q(0.50):7.3f} {q(0.95):7.3f} {q(0.99):7.3f} {ds[-1]:7.3f}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
