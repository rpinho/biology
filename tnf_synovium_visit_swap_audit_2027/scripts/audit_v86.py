#!/usr/bin/env python3
"""Independent zero-shared-code audit of Biomedical Bets V.86 (GSE198520).

Verifies all 91/91 opposite-visit matches between the GEO submitted count matrix
and the NCBI GRCh38.p13 recount (PRJNA815686 / GEO2R), quantifies pharmacodynamic
direction reversal in rheumatoid arthritis synovial biopsies (Wang et al. 2022,
Arthritis & Rheumatology, DOI 10.1002/art.42295, PMID 35854416), validates true
visit orientation on an independent external synovial cohort (GSE97165), tests
histology/clinical/RNA-quality/batch sensitivity, and performs synthetic
injection-recovery calibration.

Runs cleanly under `python3 -O` with zero assert statements (ast.Assert == 0).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import sys
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np

# Immediate-early / biopsy-stress genes excluded from external signature training
INJURY_GENES = frozenset({
    "FOS", "FOSB", "JUN", "JUNB", "JUND",
    "EGR1", "EGR2", "EGR3", "ATF3", "DUSP1",
    "NR4A1", "NR4A2", "NR4A3", "HSPA1A", "HSPA1B",
    "HSPB1", "ZFP36", "IER2", "BTG2", "RHOB",
    "KLF2", "KLF4", "GADD45B", "SOCS3", "NFKBIA",
})

# Canonical RA synovial inflammatory / anti-TNF pharmacodynamic markers
CANONICAL_MARKERS = [
    "MMP3", "S100A8", "S100A9", "CD79A", "CXCL9",
    "MMP1", "PTPRC", "CXCL13", "CD3D", "ISG15",
    "SLAMF7", "STAT1", "CXCL10", "MZB1", "MS4A1",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rankdata_average(arr: np.ndarray) -> np.ndarray:
    """Compute 1-based average ranks (handling ties) without scipy."""
    n = len(arr)
    order = np.argsort(arr, kind="mergesort")
    ranks = np.empty(n, dtype=np.float64)
    i = 0
    while i < n:
        j = i
        val = arr[order[i]]
        while j + 1 < n and arr[order[j + 1]] == val:
            j += 1
        avg = 0.5 * (i + j) + 1.0
        ranks[order[i : j + 1]] = avg
        i = j + 1
    return ranks


def rank_columns(mat: np.ndarray) -> np.ndarray:
    """Rank each column independently with average tie handling."""
    out = np.empty_like(mat, dtype=np.float64)
    for j in range(mat.shape[1]):
        out[:, j] = rankdata_average(mat[:, j])
    return out


def spearman_corr(x: np.ndarray, y: np.ndarray) -> float:
    rx = rankdata_average(x)
    ry = rankdata_average(y)
    rx -= rx.mean()
    ry -= ry.mean()
    denom = float(np.linalg.norm(rx) * np.linalg.norm(ry))
    if denom <= 0.0:
        return 0.0
    return float(np.dot(rx, ry) / denom)


def pearson_matrix(A: np.ndarray, B: np.ndarray, center_genes: bool = True) -> np.ndarray:
    """Return (N_A x N_B) Pearson correlation matrix across gene rows."""
    X = A.astype(np.float64, copy=True)
    Y = B.astype(np.float64, copy=True)
    if center_genes:
        X -= X.mean(axis=1, keepdims=True)
        Y -= Y.mean(axis=1, keepdims=True)
    Xc = X - X.mean(axis=0, keepdims=True)
    Yc = Y - Y.mean(axis=0, keepdims=True)
    Xnorm = np.linalg.norm(Xc, axis=0, keepdims=True)
    Ynorm = np.linalg.norm(Yc, axis=0, keepdims=True)
    Xn = np.ascontiguousarray(np.divide(Xc, Xnorm, out=np.zeros_like(Xc), where=Xnorm > 0.0))
    Yn = np.ascontiguousarray(np.divide(Yc, Ynorm, out=np.zeros_like(Yc), where=Ynorm > 0.0))
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        return Xn.T @ Yn


def to_log2_cpm(mat: np.ndarray) -> np.ndarray:
    lib = mat.sum(axis=0, keepdims=True)
    cpm = np.divide(mat * 1e6, lib, out=np.zeros_like(mat), where=lib > 0.0)
    return np.log2(cpm + 1.0)


def student_t_two_sided_p(t_val: float, df: int) -> float:
    """Exact two-sided p-value for Student's t via regularized incomplete beta."""
    if not math.isfinite(t_val):
        return 0.0
    x = df / (df + t_val * t_val)
    return float(reg_inc_beta(0.5 * df, 0.5, x))


def _betacf(a: float, b: float, x: float) -> float:
    max_iter = 200
    eps = 3.0e-12
    fpmin = 1.0e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, max_iter + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def reg_inc_beta(a: float, b: float, x: float) -> float:
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lbeta = math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b)
    bt = math.exp(-lbeta + a * math.log(x) + b * math.log(1.0 - x))
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    m = len(pvals)
    order = np.argsort(pvals)
    ranked = pvals[order]
    adj = np.empty(m, dtype=np.float64)
    running_min = 1.0
    for i in range(m - 1, -1, -1):
        val = ranked[i] * m / (i + 1)
        if val < running_min:
            running_min = val
        adj[i] = running_min
    out = np.empty(m, dtype=np.float64)
    out[order] = np.clip(adj, 0.0, 1.0)
    return out


def paired_t_stats(deltas: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return mean_diff, t_stat, two-sided p-value for each gene row."""
    n = deltas.shape[1]
    mean_d = deltas.mean(axis=1)
    sd_d = deltas.std(axis=1, ddof=1)
    se_d = sd_d / math.sqrt(n)
    t_stat = np.divide(mean_d, se_d, out=np.zeros_like(mean_d), where=se_d > 1e-12)
    pvals = np.array([student_t_two_sided_p(float(t), n - 1) for t in t_stat], dtype=np.float64)
    return mean_d, t_stat, pvals


def load_gse198520_metadata(path: Path) -> tuple[dict[str, dict[str, str]], dict[str, str]]:
    meta: dict[str, dict[str, str]] = {}
    titles: list[str] = []
    gsms: list[str] = []
    char_rows: list[list[str]] = []
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_title\t"):
                titles = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession\t"):
                gsms = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1\t"):
                char_rows.append([x.strip('"') for x in line.rstrip("\n").split("\t")[1:]])
    for i, (gsm, title) in enumerate(zip(gsms, titles)):
        rec: dict[str, str] = {"gsm": gsm, "title": title}
        for row in char_rows:
            val = row[i]
            if ": " in val:
                k, v = val.split(": ", 1)
                rec[k.strip().lower()] = v.strip()
        patient, visit = title.rsplit("_", 1)
        rec["patient"] = patient
        rec["visit"] = visit
        meta[gsm] = rec
    title_to_gsm = {v["title"]: k for k, v in meta.items()}
    return meta, title_to_gsm


def load_gene_info_1to1(path: Path) -> dict[str, str]:
    geneid_to_sym: dict[str, str] = {}
    sym_counts: Counter[str] = Counter()
    with gzip.open(path, "rt", errors="replace") as fh:
        fh.readline()
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if parts[0] != "9606":
                continue
            gid, sym = parts[1], parts[2]
            geneid_to_sym[gid] = sym
            sym_counts[sym] += 1
    return {gid: sym for gid, sym in geneid_to_sym.items() if sym_counts[sym] == 1}


def load_submitted_counts(path: Path) -> tuple[list[str], dict[str, np.ndarray], int]:
    raw: list[tuple[str, list[float]]] = []
    seen: set[str] = set()
    dups: set[str] = set()
    with gzip.open(path, "rt", errors="replace") as fh:
        cols = fh.readline().rstrip("\n").split("\t")[1:]
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            sym = parts[0]
            if sym in seen:
                dups.add(sym)
            seen.add(sym)
            raw.append((sym, [float(x) for x in parts[1:]]))
    titles = [c[:-3] if c.endswith("_bx") else c for c in cols]
    gene_map = {sym: np.array(vals, dtype=np.float64) for sym, vals in raw if sym not in dups}
    return titles, gene_map, len(dups)


def load_ncbi_counts(
    path: Path, geneid_to_sym: dict[str, str], meta: dict[str, dict[str, str]]
) -> tuple[list[str], list[str], dict[str, np.ndarray]]:
    gene_map: dict[str, np.ndarray] = {}
    with gzip.open(path, "rt", errors="replace") as fh:
        gsms = fh.readline().rstrip("\n").split("\t")[1:]
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            sym = geneid_to_sym.get(parts[0])
            if sym is not None:
                gene_map[sym] = np.array([float(x) for x in parts[1:]], dtype=np.float64)
    titles = [meta[g]["title"] for g in gsms]
    return gsms, titles, gene_map


def load_gse97165_counts(path: Path) -> tuple[list[str], list[str], dict[str, np.ndarray]]:
    gene_map: dict[str, np.ndarray] = {}
    seen: set[str] = set()
    dups: set[str] = set()
    with gzip.open(path, "rt", errors="replace") as fh:
        cols = fh.readline().rstrip("\n").split("\t")[1:]
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            sym = parts[0]
            if ":" in sym:
                continue
            if sym in seen:
                dups.add(sym)
            seen.add(sym)
            gene_map[sym] = np.array([float(x) for x in parts[1:]], dtype=np.float64)
    for d in dups:
        gene_map.pop(d, None)
    pats = sorted({c.rsplit("_", 1)[1] for c in cols}, key=lambda x: int(x))
    return cols, pats, gene_map


def evaluate_matching(
    R: np.ndarray, ncbi_titles: list[str], sub_titles: list[str]
) -> dict[str, Any]:
    opp_matches = 0
    same_matches = 0
    ties = 0
    best_cols: list[int] = []
    r_opp: list[float] = []
    r_same: list[float] = []
    margins: list[float] = []
    for i, n_title in enumerate(ncbi_titles):
        pat, vis = n_title.rsplit("_", 1)
        opp_title = f"{pat}_{'post' if vis == 'pre' else 'pre'}"
        j_opp = sub_titles.index(opp_title)
        j_same = sub_titles.index(n_title)
        row = R[i]
        order = np.argsort(row)[::-1]
        best_j = int(order[0])
        sec_j = int(order[1])
        best_cols.append(best_j)
        margin = float(row[best_j] - row[sec_j])
        if margin <= 1e-12:
            ties += 1
        if best_j == j_opp:
            opp_matches += 1
        if best_j == j_same:
            same_matches += 1
        r_opp.append(float(row[j_opp]))
        r_same.append(float(row[j_same]))
        margins.append(margin)
    unique_best = len(set(best_cols))
    # Mathematical optimality check: if every row's unique argmax is a distinct
    # column, then the argmax assignment achieves the upper bound sum_i max_j R_ij
    # and is therefore the unique global 1-to-1 maximum-weight bipartite matching.
    global_1to1_optimal = (unique_best == len(ncbi_titles)) and (ties == 0)
    return {
        "n_ncbi_profiles": len(ncbi_titles),
        "opposite_visit_best_matches": opp_matches,
        "same_visit_best_matches": same_matches,
        "unique_best_columns": unique_best,
        "ties": ties,
        "global_1to1_optimal_verified": global_1to1_optimal,
        "r_opposite_median": round(float(np.median(r_opp)), 4),
        "r_opposite_min": round(float(np.min(r_opp)), 4),
        "r_opposite_max": round(float(np.max(r_opp)), 4),
        "r_same_median": round(float(np.median(r_same)), 4),
        "r_same_min": round(float(np.min(r_same)), 4),
        "r_same_max": round(float(np.max(r_same)), 4),
        "margin_min": round(float(np.min(margins)), 4),
        "margin_median": round(float(np.median(margins)), 4),
    }


def within_table_same_patient_nn(L: np.ndarray, titles: list[str]) -> dict[str, Any]:
    R = pearson_matrix(L, L, center_genes=True)
    np.fill_diagonal(R, -np.inf)
    same_pat = 0
    nn_corrs: list[float] = []
    for i, t in enumerate(titles):
        j = int(np.argmax(R[i]))
        nn_corrs.append(float(R[i, j]))
        if t.rsplit("_", 1)[0] == titles[j].rsplit("_", 1)[0]:
            same_pat += 1
    return {
        "n_samples": len(titles),
        "nearest_neighbor_same_patient": same_pat,
        "median_nn_r": round(float(np.median(nn_corrs)), 4),
    }


def sign_flip_perm_and_boot(
    scores: np.ndarray, n_perm: int = 10000, seed: int = 20270101
) -> dict[str, Any]:
    rng = np.random.default_rng(seed)
    n = len(scores)
    obs_mean = float(scores.mean())
    obs_med = float(np.median(scores))
    pos = int((scores > 0.0).sum())
    # Monte Carlo two-sided patient-level sign-flip permutation test
    signs = rng.choice(np.array([-1.0, 1.0]), size=(n_perm, n))
    perm_means = (signs * scores[None, :]).mean(axis=1)
    p_two_sided = float((np.sum(np.abs(perm_means) >= abs(obs_mean)) + 1) / (n_perm + 1))
    # Patient-level bootstrap 95% CI
    boot_idx = rng.integers(0, n, size=(n_perm, n))
    boot_means = scores[boot_idx].mean(axis=1)
    ci_lo, ci_hi = np.percentile(boot_means, [2.5, 97.5])
    return {
        "n_pairs": n,
        "n_positive": pos,
        "frac_positive": round(pos / n, 4),
        "mean": round(obs_mean, 4),
        "median": round(obs_med, 4),
        "ci95_low": round(float(ci_lo), 4),
        "ci95_high": round(float(ci_hi), 4),
        "sign_flip_p_two_sided": round(p_two_sided, 6),
    }


def patient_swap_perm_spearman(
    score_vec: np.ndarray,
    cov_vec: np.ndarray,
    pair_indices: list[tuple[int, int]],
    valid_mask: np.ndarray,
    n_perm: int = 10000,
    seed: int = 20270102,
) -> dict[str, Any]:
    """Compare Spearman rho under submitted vs all-swapped vs random per-patient swaps."""
    rng = np.random.default_rng(seed)
    idx_valid = np.where(valid_mask)[0]
    rho_sub = spearman_corr(score_vec[idx_valid], cov_vec[idx_valid])
    swapped_all = score_vec.copy()
    for a, b in pair_indices:
        swapped_all[a], swapped_all[b] = swapped_all[b], swapped_all[a]
    rho_swap = spearman_corr(swapped_all[idx_valid], cov_vec[idx_valid])

    ge_count = 0
    for _ in range(n_perm):
        perm = score_vec.copy()
        flips = rng.random(len(pair_indices)) < 0.5
        for flip, (a, b) in zip(flips, pair_indices):
            if flip:
                perm[a], perm[b] = perm[b], perm[a]
        if spearman_corr(perm[idx_valid], cov_vec[idx_valid]) >= rho_sub:
            ge_count += 1
    p_one_sided = float((ge_count + 1) / (n_perm + 1))
    return {
        "n_scored_biopsies": int(len(idx_valid)),
        "spearman_submitted": round(rho_sub, 4),
        "spearman_all_swapped": round(rho_swap, 4),
        "delta_spearman": round(rho_sub - rho_swap, 4),
        "perm_p_one_sided": round(p_one_sided, 6),
    }


def run_audit(data_dir: Path, out_json: Path) -> dict[str, Any]:
    files = {
        "GSE198520_series_matrix": data_dir / "GSE198520_series_matrix.txt.gz",
        "GSE198520_submitted_counts": data_dir / "GSE198520_Raw_gene_count_matrix.txt.gz",
        "GSE198520_ncbi_recount": data_dir / "GSE198520_raw_counts_GRCh38.p13_NCBI.tsv.gz",
        "Homo_sapiens_gene_info": data_dir / "Homo_sapiens.gene_info.gz",
        "GSE97165_series_matrix": data_dir / "GSE97165_series_matrix.txt.gz",
        "GSE97165_counts": data_dir / "GSE97165_GEO_count_matrix.txt.gz",
        "PRJNA815686_ena_tsv": data_dir / "PRJNA815686_ena.tsv",
    }
    provenance = {
        k: {"filename": p.name, "bytes": p.stat().st_size, "sha256": sha256_file(p)}
        for k, p in files.items()
    }

    # Load metadata & ENA
    meta, title_to_gsm = load_gse198520_metadata(files["GSE198520_series_matrix"])
    with files["PRJNA815686_ena_tsv"].open("r", encoding="utf-8") as fh:
        ena_rows = list(csv.DictReader(fh, delimiter="\t"))

    geneid_to_sym = load_gene_info_1to1(files["Homo_sapiens_gene_info"])
    sub_titles, sub_map, sub_dups = load_submitted_counts(files["GSE198520_submitted_counts"])
    ncbi_gsms, ncbi_titles, ncbi_map = load_ncbi_counts(
        files["GSE198520_ncbi_recount"], geneid_to_sym, meta
    )

    missing_gsms = sorted(set(meta.keys()) - set(ncbi_gsms))
    missing_info = []
    ena_by_gsm = {r["sample_alias"]: r for r in ena_rows}
    for g in missing_gsms:
        er = ena_by_gsm.get(g, {})
        missing_info.append({
            "gsm": g,
            "title": meta[g]["title"],
            "status": meta[g].get("status", "NA"),
            "run_accession": er.get("run_accession", "NA"),
            "ena_read_count": int(er["read_count"]) if er.get("read_count", "").isdigit() else None,
        })

    # Shared 1-to-1 gene universe between submitted and NCBI recount
    shared_genes = sorted(set(sub_map.keys()) & set(ncbi_map.keys()))
    sub_raw = np.vstack([sub_map[g] for g in shared_genes])
    ncbi_raw = np.vstack([ncbi_map[g] for g in shared_genes])
    sub_log = to_log2_cpm(sub_raw)
    ncbi_log = to_log2_cpm(ncbi_raw)
    expr_mask = (sub_raw.mean(axis=1) >= 10.0) & (ncbi_raw.mean(axis=1) >= 10.0)
    expr_genes = [g for g, m in zip(shared_genes, expr_mask) if m]

    # Analysis 1: 91/91 swap verification across multiple metrics
    R_pearson_expr = pearson_matrix(ncbi_log[expr_mask], sub_log[expr_mask], center_genes=True)
    match_pearson_expr = evaluate_matching(R_pearson_expr, ncbi_titles, sub_titles)

    # Spearman on gene-centered expressed log2(CPM+1)
    ncbi_cent = ncbi_log[expr_mask] - ncbi_log[expr_mask].mean(axis=1, keepdims=True)
    sub_cent = sub_log[expr_mask] - sub_log[expr_mask].mean(axis=1, keepdims=True)
    R_spearman_expr = pearson_matrix(
        rank_columns(ncbi_cent), rank_columns(sub_cent), center_genes=False
    )
    match_spearman_expr = evaluate_matching(R_spearman_expr, ncbi_titles, sub_titles)

    # Uncentered Pearson on all 18,061 shared 1-to-1 genes
    R_uncentered_all = pearson_matrix(ncbi_log, sub_log, center_genes=False)
    match_uncentered_all = evaluate_matching(R_uncentered_all, ncbi_titles, sub_titles)

    # Split-half gene stability (even vs odd alphabetically sorted expressed genes)
    R_even = pearson_matrix(ncbi_log[expr_mask][0::2], sub_log[expr_mask][0::2], center_genes=True)
    R_odd = pearson_matrix(ncbi_log[expr_mask][1::2], sub_log[expr_mask][1::2], center_genes=True)
    match_even = evaluate_matching(R_even, ncbi_titles, sub_titles)
    match_odd = evaluate_matching(R_odd, ncbi_titles, sub_titles)

    # Within-table nearest neighbors
    nn_sub = within_table_same_patient_nn(sub_log[expr_mask], sub_titles)
    nn_ncbi = within_table_same_patient_nn(ncbi_log[expr_mask], ncbi_titles)

    # Patient-level Post-minus-Pre change-vector correlation across all 45 complete pairs
    complete_pats = sorted({
        meta[g]["patient"]
        for g in ncbi_gsms
        if f"{meta[g]['patient']}_pre" in ncbi_titles
        and f"{meta[g]['patient']}_post" in ncbi_titles
    })
    delta_corrs = []
    for p in complete_pats:
        ni_pre, ni_post = ncbi_titles.index(f"{p}_pre"), ncbi_titles.index(f"{p}_post")
        si_pre, si_post = sub_titles.index(f"{p}_pre"), sub_titles.index(f"{p}_post")
        d_ncbi = ncbi_log[expr_mask, ni_post] - ncbi_log[expr_mask, ni_pre]
        d_sub = sub_log[expr_mask, si_post] - sub_log[expr_mask, si_pre]
        delta_corrs.append(float(np.corrcoef(d_ncbi, d_sub)[0, 1]))

    # Analysis 2: Pharmacodynamic differential expression reversal
    def de_contrast(pats: list[str]) -> dict[str, Any]:
        D_sub = np.column_stack([
            sub_log[expr_mask, sub_titles.index(f"{p}_post")]
            - sub_log[expr_mask, sub_titles.index(f"{p}_pre")]
            for p in pats
        ])
        D_ncbi = np.column_stack([
            ncbi_log[expr_mask, ncbi_titles.index(f"{p}_post")]
            - ncbi_log[expr_mask, ncbi_titles.index(f"{p}_pre")]
            for p in pats
        ])
        fc_sub, t_sub, p_sub = paired_t_stats(D_sub)
        fc_ncbi, t_ncbi, p_ncbi = paired_t_stats(D_ncbi)
        fdr_sub = bh_fdr(p_sub)
        fdr_ncbi = bh_fdr(p_ncbi)
        sig_sub = fdr_sub < 0.05
        sig_ncbi = fdr_ncbi < 0.05
        sig_either = sig_sub | sig_ncbi
        nom_sub = p_sub < 0.05
        nom_sub_fc = nom_sub & (np.abs(fc_sub) >= 0.5)
        sign_flip_sub = int(np.sum((fc_sub[sig_sub] * fc_ncbi[sig_sub]) < 0.0))
        sign_flip_either = int(np.sum((fc_sub[sig_either] * fc_ncbi[sig_either]) < 0.0))
        sign_flip_nom_sub = int(np.sum((fc_sub[nom_sub] * fc_ncbi[nom_sub]) < 0.0))
        sign_flip_nom_fc = int(np.sum((fc_sub[nom_sub_fc] * fc_ncbi[nom_sub_fc]) < 0.0))
        marker_rows = []
        for m in CANONICAL_MARKERS:
            if m in expr_genes:
                idx = expr_genes.index(m)
                marker_rows.append({
                    "gene": m,
                    "sub_log2fc": round(float(fc_sub[idx]), 4),
                    "sub_p": round(float(p_sub[idx]), 6),
                    "sub_fdr": round(float(fdr_sub[idx]), 6),
                    "ncbi_log2fc": round(float(fc_ncbi[idx]), 4),
                    "ncbi_p": round(float(p_ncbi[idx]), 6),
                    "ncbi_fdr": round(float(fdr_ncbi[idx]), 6),
                    "sign_flipped": bool((fc_sub[idx] * fc_ncbi[idx]) < 0.0),
                })
        return {
            "n_pairs": len(pats),
            "n_genes_tested": len(expr_genes),
            "log2fc_pearson_r": round(float(np.corrcoef(fc_sub, fc_ncbi)[0, 1]), 4),
            "n_nominal_p05_submitted": int(nom_sub.sum()),
            "sign_flips_among_nominal_p05_sub": sign_flip_nom_sub,
            "sign_flip_pct_nominal_p05_sub": round(
                100.0 * sign_flip_nom_sub / max(1, int(nom_sub.sum())), 2
            ),
            "n_nominal_p05_fc05_submitted": int(nom_sub_fc.sum()),
            "sign_flips_among_nominal_p05_fc05_sub": sign_flip_nom_fc,
            "sign_flip_pct_nominal_p05_fc05_sub": round(
                100.0 * sign_flip_nom_fc / max(1, int(nom_sub_fc.sum())), 2
            ),
            "n_fdr05_submitted": int(sig_sub.sum()),
            "n_fdr05_ncbi": int(sig_ncbi.sum()),
            "n_fdr05_either": int(sig_either.sum()),
            "sign_flips_among_sub_fdr05": sign_flip_sub,
            "sign_flip_pct_among_sub_fdr05": round(
                100.0 * sign_flip_sub / max(1, int(sig_sub.sum())), 2
            ),
            "sign_flips_among_either_fdr05": sign_flip_either,
            "sign_flip_pct_among_either_fdr05": round(
                100.0 * sign_flip_either / max(1, int(sig_either.sum())), 2
            ),
            "canonical_markers": marker_rows,
        }

    resp_pats = [p for p in complete_pats if meta[title_to_gsm[f"{p}_pre"]].get("status") == "Responder"]
    de_responders = de_contrast(resp_pats)
    de_all_45 = de_contrast(complete_pats)

    # Analysis 3: Independent External Validation on GSE97165 (19 paired RA biopsies)
    # Strictly leakage-free: symbol intersection only, expression filter strictly inside GSE97165
    ext_cols, ext_pats, ext_map = load_gse97165_counts(files["GSE97165_counts"])
    common3 = sorted((set(sub_map) & set(ncbi_map) & set(ext_map)) - INJURY_GENES)
    S_sub3 = np.vstack([sub_map[g] for g in common3])
    S_ncbi3 = np.vstack([ncbi_map[g] for g in common3])
    S_ext3 = np.vstack([ext_map[g] for g in common3])
    mask3 = S_ext3.mean(axis=1) >= 10.0
    genes3 = [g for g, m in zip(common3, mask3) if m]
    L_sub3 = to_log2_cpm(S_sub3)[mask3]
    L_ncbi3 = to_log2_cpm(S_ncbi3)[mask3]
    L_ext3 = to_log2_cpm(S_ext3)[mask3]

    D_ext = np.column_stack([
        L_ext3[:, ext_cols.index(f"RA_post_{p}")] - L_ext3[:, ext_cols.index(f"RA_pre_{p}")]
        for p in ext_pats
    ])

    def paired_t_fast(D: np.ndarray) -> np.ndarray:
        m = D.mean(axis=1)
        s = D.std(axis=1, ddof=1) / math.sqrt(D.shape[1])
        return np.divide(m, s, out=np.zeros_like(m), where=s > 1e-12)

    def lopo_mean_and_scores(D_mat: np.ndarray, k_top: int) -> np.ndarray:
        n_p = D_mat.shape[1]
        scores = np.empty(n_p, dtype=np.float64)
        for i in range(n_p):
            tr = np.delete(D_mat, i, axis=1)
            tv = paired_t_fast(tr)
            up = np.argpartition(tv, -k_top)[-k_top:]
            dn = np.argpartition(tv, k_top)[:k_top]
            scores[i] = float(D_mat[up, i].mean() - D_mat[dn, i].mean())
        return scores

    def lopo_refit_perm_p(D_mat: np.ndarray, k_top: int, obs_mean: float, n_perm: int, seed: int) -> float:
        """Monte Carlo sign-flip permutation test refitting LOPO feature selection inside each draw."""
        rng = np.random.default_rng(seed)
        n_p = D_mat.shape[1]
        ge = 0
        for _ in range(n_perm):
            signs = rng.choice(np.array([-1.0, 1.0]), size=n_p)
            D_flip = D_mat * signs[None, :]
            sc_flip = lopo_mean_and_scores(D_flip, k_top)
            if abs(float(sc_flip.mean())) >= abs(obs_mean):
                ge += 1
        return round(float((ge + 1) / (n_perm + 1)), 6)

    lopo_summary: dict[str, Any] = {}
    sensitivity_k: dict[str, Any] = {}
    t_ext_full = paired_t_fast(D_ext)

    for K in [50, 100, 200]:
        lopo_arr = lopo_mean_and_scores(D_ext, K)
        lopo_stat = sign_flip_perm_and_boot(lopo_arr, n_perm=10000, seed=20270100 + K)
        # Replace fixed-score p with refitted-within-permutation Monte Carlo p (1,000 refits)
        lopo_stat["lopo_refit_mc_perm_p_two_sided"] = lopo_refit_perm_p(
            D_ext, K, float(lopo_arr.mean()), n_perm=1000, seed=20270900 + K
        )
        lopo_summary[f"K_{K}"] = lopo_stat

        up_k = np.argsort(t_ext_full)[-K:]
        dn_k = np.argsort(t_ext_full)[:K]
        sc_sub_k = np.array([
            float(
                (L_sub3[up_k, sub_titles.index(f"{p}_post")] - L_sub3[up_k, sub_titles.index(f"{p}_pre")]).mean()
                - (L_sub3[dn_k, sub_titles.index(f"{p}_post")] - L_sub3[dn_k, sub_titles.index(f"{p}_pre")]).mean()
            )
            for p in complete_pats
        ])
        sc_ncbi_k = np.array([
            float(
                (L_ncbi3[up_k, ncbi_titles.index(f"{p}_post")] - L_ncbi3[up_k, ncbi_titles.index(f"{p}_pre")]).mean()
                - (L_ncbi3[dn_k, ncbi_titles.index(f"{p}_post")] - L_ncbi3[dn_k, ncbi_titles.index(f"{p}_pre")]).mean()
            )
            for p in complete_pats
        ])
        sensitivity_k[f"K_{K}"] = {
            "submitted": sign_flip_perm_and_boot(sc_sub_k, n_perm=10000, seed=20270200 + K),
            "ncbi_recount": sign_flip_perm_and_boot(sc_ncbi_k, n_perm=10000, seed=20270300 + K),
        }

    # Primary locked external signature: K = 100
    K_primary = 100
    up_idx = np.argsort(t_ext_full)[-K_primary:]
    dn_idx = np.argsort(t_ext_full)[:K_primary]
    sc_sub_primary = np.array([
        float(
            (L_sub3[up_idx, sub_titles.index(f"{p}_post")] - L_sub3[up_idx, sub_titles.index(f"{p}_pre")]).mean()
            - (L_sub3[dn_idx, sub_titles.index(f"{p}_post")] - L_sub3[dn_idx, sub_titles.index(f"{p}_pre")]).mean()
        )
        for p in complete_pats
    ])
    sc_ncbi_primary = np.array([
        float(
            (L_ncbi3[up_idx, ncbi_titles.index(f"{p}_post")] - L_ncbi3[up_idx, ncbi_titles.index(f"{p}_pre")]).mean()
            - (L_ncbi3[dn_idx, ncbi_titles.index(f"{p}_post")] - L_ncbi3[dn_idx, ncbi_titles.index(f"{p}_pre")]).mean()
        )
        for p in complete_pats
    ])

    stratified: dict[str, dict[str, Any]] = {}
    for grp_key in ["status", "biologic", "pathotype"]:
        stratified[grp_key] = {}
        vals = sorted({meta[title_to_gsm[f"{p}_pre"]].get(grp_key, "NA") for p in complete_pats})
        for v in vals:
            idx = [i for i, p in enumerate(complete_pats) if meta[title_to_gsm[f"{p}_pre"]].get(grp_key, "NA") == v]
            stratified[grp_key][v] = {
                "submitted": sign_flip_perm_and_boot(sc_sub_primary[idx], n_perm=10000, seed=20270401),
                "ncbi_recount": sign_flip_perm_and_boot(sc_ncbi_primary[idx], n_perm=10000, seed=20270402),
            }

    # Analysis 4: Histology, Clinical DAS28, RNA Quality & Batch Sensitivity
    all_46_pats = sorted({meta[g]["patient"] for g in meta})
    pair_indices_92 = [
        (sub_titles.index(f"{p}_pre"), sub_titles.index(f"{p}_post")) for p in all_46_pats
    ]

    # Score A: Externally locked GSE97165 falling-gene inflammation score (z-scored across 92 biopsies)
    Z_ext_dn = (L_sub3[dn_idx] - L_sub3[dn_idx].mean(axis=1, keepdims=True)) / (
        L_sub3[dn_idx].std(axis=1, ddof=1, keepdims=True) + 1e-12
    )
    infl_ext_locked = Z_ext_dn.mean(axis=0)

    # Score B: 15-gene canonical RA synovial immune marker score (z-scored across 92 biopsies)
    canon_idx = [expr_genes.index(m) for m in CANONICAL_MARKERS if m in expr_genes]
    M_canon = sub_log[expr_mask][canon_idx]
    Z_canon = (M_canon - M_canon.mean(axis=1, keepdims=True)) / (
        M_canon.std(axis=1, ddof=1, keepdims=True) + 1e-12
    )
    infl_canonical = Z_canon.mean(axis=0)

    covariate_checks: dict[str, Any] = {}
    for cov_name in ["inflammatory score", "das28 score", "swollen joint count (28)", "crp"]:
        cov_arr = np.full(len(sub_titles), np.nan, dtype=np.float64)
        for j, t in enumerate(sub_titles):
            raw_v = meta[title_to_gsm[t]].get(cov_name, "NA")
            try:
                fv = float(raw_v)
                if math.isfinite(fv):
                    cov_arr[j] = fv
            except ValueError:
                pass
        valid = np.isfinite(cov_arr)
        covariate_checks[cov_name] = {
            "gse97165_locked_score": patient_swap_perm_spearman(
                infl_ext_locked, cov_arr, pair_indices_92, valid, n_perm=10000, seed=20270501
            ),
            "canonical_15gene_immune_score": patient_swap_perm_spearman(
                infl_canonical, cov_arr, pair_indices_92, valid, n_perm=10000, seed=20270502
            ),
        }

    # RNA quality (RIN & RNA yield) Pre vs Post check + confounding check on orientation score
    rna_qc: dict[str, Any] = {}
    for qc_key in ["rin", "bx rna yield (ng)"]:
        deltas_qc = []
        orient_matched = []
        for i, p in enumerate(complete_pats):
            v_pre = meta[title_to_gsm[f"{p}_pre"]].get(qc_key, "NA")
            v_post = meta[title_to_gsm[f"{p}_post"]].get(qc_key, "NA")
            try:
                f_pre, f_post = float(v_pre), float(v_post)
                if math.isfinite(f_pre) and math.isfinite(f_post):
                    deltas_qc.append(f_post - f_pre)
                    orient_matched.append(sc_sub_primary[i])
            except ValueError:
                pass
        dq = np.array(deltas_qc, dtype=np.float64)
        om = np.array(orient_matched, dtype=np.float64)
        mean_dq = float(dq.mean())
        se_dq = float(dq.std(ddof=1) / math.sqrt(len(dq)))
        t_dq = mean_dq / se_dq if se_dq > 0 else 0.0
        p_dq = student_t_two_sided_p(t_dq, len(dq) - 1)
        r_conf = float(np.corrcoef(dq, om)[0, 1]) if len(dq) > 2 else 0.0
        rna_qc[qc_key] = {
            "n_complete_pairs": int(len(dq)),
            "mean_post_minus_pre": round(mean_dq, 4),
            "paired_t": round(t_dq, 4),
            "paired_p": round(p_dq, 6),
            "corr_with_orientation_score": round(r_conf, 4),
        }

    # Analysis 5: Synthetic Injection-Recovery Calibration
    # Calibrate empirical technical recount noise SD from matched (NCBI vs opposite-visit Submitted) pairs
    matched_diffs = []
    for p in complete_pats:
        for vis, opp in [("pre", "post"), ("post", "pre")]:
            ni = ncbi_titles.index(f"{p}_{vis}")
            si = sub_titles.index(f"{p}_{opp}")
            matched_diffs.append(ncbi_log[expr_mask, ni] - sub_log[expr_mask, si])
    noise_sd = float(np.std(np.column_stack(matched_diffs)))

    # Build clean 45-pair submitted matrix (90 cols: pre_0, post_0, ...)
    clean_cols_idx = []
    for p in complete_pats:
        clean_cols_idx.append(sub_titles.index(f"{p}_pre"))
        clean_cols_idx.append(sub_titles.index(f"{p}_post"))
    X_clean = sub_log[expr_mask][:, clean_cols_idx]  # G_expr x 90
    X_clean_ext = L_sub3[:, clean_cols_idx]  # G_ext3 x 90

    rng_sim = np.random.default_rng(20270601)
    n_trials = 100
    injection_recovery: list[dict[str, Any]] = []
    for frac in [0.0, 0.10, 0.25, 0.50, 0.75, 1.0]:
        n_swap_pairs = int(round(frac * len(complete_pats)))
        sens_list = []
        fpr_list = []
        exact_recoveries = 0
        orient_mean_list = []
        for _ in range(n_trials):
            swap_flags = np.zeros(len(complete_pats), dtype=bool)
            if n_swap_pairs > 0:
                chosen = rng_sim.choice(len(complete_pats), size=n_swap_pairs, replace=False)
                swap_flags[chosen] = True
            perm_idx = np.arange(2 * len(complete_pats))
            for pi, sw in enumerate(swap_flags):
                if sw:
                    perm_idx[2 * pi], perm_idx[2 * pi + 1] = perm_idx[2 * pi + 1], perm_idx[2 * pi]
            Y_sim = X_clean[:, perm_idx] + rng_sim.normal(0.0, noise_sd, size=X_clean.shape)
            R_sim = pearson_matrix(Y_sim, X_clean, center_genes=True)
            best_j = np.argmax(R_sim, axis=1)
            # A profile at 2*pi (pre) is detected as swapped if best_j == 2*pi+1; at 2*pi+1 if best_j == 2*pi
            detected = np.zeros(2 * len(complete_pats), dtype=bool)
            truth = np.repeat(swap_flags, 2)
            for pi in range(len(complete_pats)):
                detected[2 * pi] = best_j[2 * pi] == (2 * pi + 1)
                detected[2 * pi + 1] = best_j[2 * pi + 1] == (2 * pi)
            tp = int(np.sum(detected & truth))
            fp = int(np.sum(detected & (~truth)))
            fn = int(np.sum((~detected) & truth))
            tn = int(np.sum((~detected) & (~truth)))
            if tp + fn > 0:
                sens_list.append(tp / (tp + fn))
            if fp + tn > 0:
                fpr_list.append(fp / (fp + tn))
            if fp == 0 and fn == 0:
                exact_recoveries += 1

            # External orientation score on simulated swapped dataset with empirical cross-table noise
            Y_ext_sim = X_clean_ext[:, perm_idx] + rng_sim.normal(0.0, noise_sd, size=X_clean_ext.shape)
            sc_sim = np.array([
                float(
                    (Y_ext_sim[up_idx, 2 * pi + 1] - Y_ext_sim[up_idx, 2 * pi]).mean()
                    - (Y_ext_sim[dn_idx, 2 * pi + 1] - Y_ext_sim[dn_idx, 2 * pi]).mean()
                )
                for pi in range(len(complete_pats))
            ])
            orient_mean_list.append(float(sc_sim.mean()))

        injection_recovery.append({
            "injected_swap_fraction": frac,
            "injected_swapped_pairs": n_swap_pairs,
            "n_trials": n_trials,
            "exact_recovery_trials": exact_recoveries,
            "mean_sensitivity": round(float(np.mean(sens_list)), 4) if sens_list else None,
            "mean_fpr": round(float(np.mean(fpr_list)), 4) if fpr_list else None,
            "external_orientation_mean": round(float(np.mean(orient_mean_list)), 4),
            "external_orientation_sd": round(float(np.std(orient_mean_list, ddof=1)), 4),
        })

    # Per-patient summary table for plotting and verification
    per_patient = []
    for i, p in enumerate(complete_pats):
        g_pre = title_to_gsm[f"{p}_pre"]
        per_patient.append({
            "patient": p,
            "status": meta[g_pre].get("status", "NA"),
            "biologic": meta[g_pre].get("biologic", "NA"),
            "pathotype_pre": meta[g_pre].get("pathotype", "NA"),
            "delta_corr_ncbi_vs_sub": round(delta_corrs[i], 4),
            "gse97165_score_submitted": round(float(sc_sub_primary[i]), 4),
            "gse97165_score_ncbi": round(float(sc_ncbi_primary[i]), 4),
        })

    results = {
        "study_metadata": {
            "paper_title": "Synovial Inflammatory Pathways Characterize Anti-TNF-Responsive Rheumatoid Arthritis Patients",
            "journal": "Arthritis & Rheumatology",
            "year": 2022,
            "volume_issue_pages": "74(12):1916-1927",
            "doi": "10.1002/art.42295",
            "pmid": "35854416",
            "geo_accession": "GSE198520",
            "bioproject": "PRJNA815686",
            "external_validation_cohort": "GSE97165",
            "original_discovery_credit": "Brian Hie, Biomedical Bets V.86 (https://bets.evodesign.org/bets/synovium-visit-swap/)",
            "erratum_corrigendum_status": "No erratum or corrigendum found via Crossref (updated-by=None, relation={}), PubMed (PMID 35854416), or EuropePMC (commentCorrectionList=None); PubPeer direct API was Cloudflare-gated (no threads found via web search)",
        },
        "provenance": provenance,
        "cohort_summary": {
            "gse198520_total_samples": len(meta),
            "gse198520_total_patients": len(all_46_pats),
            "ena_prjna815686_runs": len(ena_rows),
            "submitted_columns": len(sub_titles),
            "submitted_duplicate_symbols_dropped": sub_dups,
            "ncbi_recount_columns": len(ncbi_gsms),
            "missing_from_ncbi_recount": missing_info,
            "complete_pairs_in_both_tables": len(complete_pats),
            "shared_1to1_genes": len(shared_genes),
            "expressed_genes_mean_ge_10": len(expr_genes),
            "gse97165_pairs": len(ext_pats),
            "common_expressed_non_injury_genes_3tables": len(genes3),
        },
        "analysis_1_swap_verification": {
            "primary_centered_log2cpm_pearson_expressed": match_pearson_expr,
            "spearman_centered_expressed": match_spearman_expr,
            "uncentered_pearson_all_shared": match_uncentered_all,
            "split_half_even_genes": match_even,
            "split_half_odd_genes": match_odd,
            "within_table_nn_submitted": nn_sub,
            "within_table_nn_ncbi": nn_ncbi,
            "patient_post_minus_pre_change_corr": {
                "n_pairs": len(complete_pats),
                "median": round(float(np.median(delta_corrs)), 4),
                "min": round(float(np.min(delta_corrs)), 4),
                "max": round(float(np.max(delta_corrs)), 4),
                "all_negative": bool(all(r < 0.0 for r in delta_corrs)),
            },
        },
        "analysis_2_pharmacodynamic_reversal": {
            "good_responders": de_responders,
            "all_45_complete_pairs": de_all_45,
        },
        "analysis_3_external_gse97165_validation": {
            "injury_genes_excluded": sorted(INJURY_GENES),
            "gse97165_lopo_cv": lopo_summary,
            "primary_K100_gse198520": sensitivity_k["K_100"],
            "sensitivity_K50_K100_K200": sensitivity_k,
            "stratified_K100": stratified,
        },
        "analysis_4_histology_clinical_qc_sensitivity": {
            "covariates": covariate_checks,
            "rna_quality_confounding": rna_qc,
        },
        "analysis_5_synthetic_injection_recovery": {
            "empirical_cross_table_noise_sd_log2cpm": round(noise_sd, 4),
            "grid": injection_recovery,
        },
        "per_patient": per_patient,
    }

    out_json.parent.mkdir(parents=True, exist_ok=True)
    with out_json.open("w", encoding="utf-8") as fh:
        json.dump(results, fh, indent=2)
    return results


def main() -> int:
    parser = argparse.ArgumentParser(description="Independent audit of Biomedical Bets V.86 (GSE198520).")
    parser.add_argument("--data-dir", type=Path, default=Path("/tmp/v86_raw"))
    parser.add_argument(
        "--out-json",
        type=Path,
        default=Path("/tmp/rpinho-biology-v86/tnf_synovium_visit_swap_audit_2027/data/v86_audit_results.json"),
    )
    args = parser.parse_args()
    res = run_audit(args.data_dir, args.out_json)

    a1 = res["analysis_1_swap_verification"]["primary_centered_log2cpm_pearson_expressed"]
    a2 = res["analysis_2_pharmacodynamic_reversal"]["good_responders"]
    a3_lopo = res["analysis_3_external_gse97165_validation"]["gse97165_lopo_cv"]["K_100"]
    a3_sub = res["analysis_3_external_gse97165_validation"]["primary_K100_gse198520"]["submitted"]
    a3_ncbi = res["analysis_3_external_gse97165_validation"]["primary_K100_gse198520"]["ncbi_recount"]
    a4_hist = res["analysis_4_histology_clinical_qc_sensitivity"]["covariates"]["inflammatory score"]["canonical_15gene_immune_score"]
    a4_das = res["analysis_4_histology_clinical_qc_sensitivity"]["covariates"]["das28 score"]["canonical_15gene_immune_score"]

    print("=== V.86 INDEPENDENT AUDIT SUMMARY ===")
    print(f"1. Swap verification: {a1['opposite_visit_best_matches']}/{a1['n_ncbi_profiles']} opposite-visit best matches (global 1-to-1 optimal: {a1['global_1to1_optimal_verified']}), median r_opp={a1['r_opposite_median']} vs r_same={a1['r_same_median']}, min margin={a1['margin_min']}")
    print(f"2. Good Responders (n={a2['n_pairs']}) DE reversal: gene-wise log2FC r={a2['log2fc_pearson_r']}, nominal p<0.05 sign flips={a2['sign_flips_among_nominal_p05_sub']}/{a2['n_nominal_p05_submitted']} ({a2['sign_flip_pct_nominal_p05_sub']}%), p<0.05 & |FC|>=0.5 flips={a2['sign_flips_among_nominal_p05_fc05_sub']}/{a2['n_nominal_p05_fc05_submitted']} ({a2['sign_flip_pct_nominal_p05_fc05_sub']}%)")
    print(f"3. External GSE97165 (K=100): LOPO={a3_lopo['n_positive']}/{a3_lopo['n_pairs']} (refit MC p={a3_lopo['lopo_refit_mc_perm_p_two_sided']}); GSE198520 Submitted={a3_sub['n_positive']}/{a3_sub['n_pairs']} (mean={a3_sub['mean']}, p={a3_sub['sign_flip_p_two_sided']}) vs NCBI={a3_ncbi['n_positive']}/{a3_ncbi['n_pairs']} (mean={a3_ncbi['mean']}, p={a3_ncbi['sign_flip_p_two_sided']})")
    print(f"4. Canonical 15-gene immune score vs Histology (n={a4_hist['n_scored_biopsies']}): Sub rho={a4_hist['spearman_submitted']} vs Swapped rho={a4_hist['spearman_all_swapped']} (p={a4_hist['perm_p_one_sided']}); vs DAS28 (n={a4_das['n_scored_biopsies']}): Sub rho={a4_das['spearman_submitted']} vs Swapped rho={a4_das['spearman_all_swapped']} (p={a4_das['perm_p_one_sided']})")
    print(f"Wrote: {args.out_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
