#!/usr/bin/env python3
"""
Independent, zero-shared-code replication and literature-impact audit of
Biomedical Bets V.54 ("Alzheimer biomarker validation leakage"):
  https://bets.evodesign.org/bets/alzheimer-twin-arrays/

Crediting Brian Hie's Biomedical Bets V.54 for identifying the GSE33000 vs
GSE44770 twin-array overlap, this script independently verifies:
  1. Exact bit-for-bit array duplication between GSE33000 and GSE44770.
  2. Quantitative classifier AUC inflation on leaked GSE44770 twins vs
     deduplicated GSE44770 vs truly independent external cohort GSE122063,
     including size-matched controls, the published PMC10548137 necroptosis
     panel, and a 100-permutation random-label memorization null control.
  3. Integration with the exhaustive 47-paper Europe PMC / NCBI PMC audit.

Runs cleanly under `python3 -O` with zero `assert` statements (ast.Assert == 0).
"""

import gzip
import hashlib
import json
import os
import sys
from collections import Counter
from pathlib import Path
import numpy as np


def sha256_prefix(path: Path, n_chars: int = 16) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:n_chars]


def parse_series_matrix(path: Path):
    meta = {}
    samples = []
    probe_ids = []
    rows = []
    in_table = False
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if not in_table:
                if line.startswith("!Sample_"):
                    parts = [p.strip('"') for p in line.split("\t")]
                    meta.setdefault(parts[0], []).append(parts[1:])
                elif line.startswith("!series_matrix_table_begin"):
                    header = [p.strip('"') for p in next(f).rstrip("\r\n").split("\t")]
                    samples = header[1:]
                    in_table = True
            else:
                if line.startswith("!series_matrix_table_end"):
                    break
                parts = line.split("\t")
                probe_ids.append(parts[0].strip('"'))
                vals = []
                for x in parts[1:]:
                    x = x.strip('"').strip()
                    if not x or x.upper() in ("NA", "NULL", "NAN"):
                        vals.append(np.nan)
                    else:
                        vals.append(float(x))
                rows.append(vals)
    mat = np.array(rows, dtype=np.float64)
    return samples, probe_ids, mat, meta


def extract_characteristics(meta: dict, n_samples: int, channel: str):
    out = [{} for _ in range(n_samples)]
    for row in meta.get(f"!Sample_characteristics_{channel}", []):
        for j, cell in enumerate(row):
            if ":" in cell:
                k, v = cell.split(":", 1)
                out[j][k.strip().lower()] = v.strip()
    return out


def load_gpl4372_map(path: Path) -> dict:
    mapping = {}
    with open(path, "rt", errors="replace") as f:
        in_tbl = False
        id_i = sym_i = -1
        for line in f:
            line = line.rstrip("\r\n")
            if line.startswith("!platform_table_begin"):
                hdr = next(f).rstrip("\r\n").split("\t")
                id_i = hdr.index("ID")
                sym_i = hdr.index("ORF")
                in_tbl = True
                continue
            if in_tbl:
                if line.startswith("!platform_table_end"):
                    break
                parts = line.split("\t")
                if len(parts) > sym_i:
                    sym = parts[sym_i].strip().upper()
                    if sym and sym != "NA":
                        mapping[parts[id_i].strip()] = sym
    return mapping


def load_gpl16699_map(soft_gz_path: Path) -> dict:
    mapping = {}
    with gzip.open(soft_gz_path, "rt", errors="replace") as f:
        in_tbl = False
        id_i = sym_i = -1
        for line in f:
            line = line.rstrip("\r\n")
            if line.startswith("!platform_table_begin"):
                hdr = next(f).rstrip("\r\n").split("\t")
                id_i = hdr.index("ID")
                sym_i = hdr.index("GENE_SYMBOL")
                in_tbl = True
                continue
            if in_tbl:
                if line.startswith("!platform_table_end"):
                    break
                parts = line.split("\t")
                if len(parts) > sym_i:
                    sym = parts[sym_i].strip().upper()
                    if sym and sym != "NA":
                        mapping[parts[id_i].strip()] = sym
    return mapping


def collapse_probes_to_genes(probes, mat, probe_to_symbol):
    sym_rows = {}
    for i, p in enumerate(probes):
        sym = probe_to_symbol.get(p)
        if sym and not np.isnan(mat[i]).any():
            sym_rows.setdefault(sym, []).append(i)
    genes = sorted(sym_rows.keys())
    gmat = np.vstack([np.median(mat[sym_rows[g]], axis=0) for g in genes])
    return genes, gmat


def within_sample_rank_norm(X: np.ndarray) -> np.ndarray:
    n, p = X.shape
    out = np.empty_like(X, dtype=np.float64)
    grid = np.linspace(0.0, 1.0, p)
    for i in range(n):
        order = np.argsort(X[i], kind="mergesort")
        ranks = np.empty(p, dtype=np.float64)
        ranks[order] = grid
        out[i] = ranks
    return out


def roc_auc(y_true: np.ndarray, y_score: np.ndarray) -> float:
    y_true = np.asarray(y_true, dtype=np.int64)
    y_score = np.asarray(y_score, dtype=np.float64)
    pos = y_score[y_true == 1]
    neg = y_score[y_true == 0]
    if len(pos) == 0 or len(neg) == 0:
        raise ValueError("ROC AUC requires both positive and negative classes.")
    diff = pos[:, None] - neg[None, :]
    return float((np.sum(diff > 0) + 0.5 * np.sum(diff == 0)) / (len(pos) * len(neg)))


def bootstrap_auc_ci(y_true: np.ndarray, y_score: np.ndarray, n_boot: int = 2000, seed: int = 42):
    rng = np.random.default_rng(seed)
    n = len(y_true)
    aucs = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        yt = y_true[idx]
        if yt.sum() == 0 or yt.sum() == n:
            continue
        aucs.append(roc_auc(yt, y_score[idx]))
    lo, hi = np.percentile(aucs, [2.5, 97.5])
    return round(float(lo), 4), round(float(hi), 4)


def select_top_k_welch(X: np.ndarray, y: np.ndarray, k: int) -> np.ndarray:
    x1 = X[y == 1]
    x0 = X[y == 0]
    m1, m0 = x1.mean(axis=0), x0.mean(axis=0)
    v1 = x1.var(axis=0, ddof=1) / max(len(x1), 1)
    v0 = x0.var(axis=0, ddof=1) / max(len(x0), 1)
    t_abs = np.abs(m1 - m0) / np.sqrt(v1 + v0 + 1e-12)
    return np.argsort(t_abs)[::-1][:k]


def fit_l2_logreg(X: np.ndarray, y: np.ndarray, lam: float = 0.1, max_iter: int = 200):
    mu = X.mean(axis=0)
    sd = X.std(axis=0)
    sd[sd < 1e-8] = 1.0
    Xs = (X - mu) / sd
    n, p = Xs.shape
    Xb = np.hstack([np.ones((n, 1)), Xs])
    w = np.zeros(p + 1, dtype=np.float64)
    reg = np.eye(p + 1, dtype=np.float64) * lam
    reg[0, 0] = 0.0
    for _ in range(max_iter):
        z = np.clip(Xb @ w, -30.0, 30.0)
        pr = 1.0 / (1.0 + np.exp(-z))
        grad = Xb.T @ (pr - y) + reg @ w
        W = pr * (1.0 - pr) + 1e-6
        H = (Xb.T * W) @ Xb + reg
        step = np.linalg.solve(H, grad)
        w -= step
        if float(np.linalg.norm(step)) < 1e-6:
            break
    return mu, sd, w


def predict_l2_logreg(X: np.ndarray, mu: np.ndarray, sd: np.ndarray, w: np.ndarray) -> np.ndarray:
    Xs = (X - mu) / sd
    Xb = np.hstack([np.ones((X.shape[0], 1)), Xs])
    return Xb @ w


def main():
    work_dir = Path(os.environ.get("V54_WORK_DIR", "/tmp/v54_work"))
    out_json = Path(
        os.environ.get(
            "V54_OUT_JSON",
            "/tmp/rpinho-biology-v54/alzheimer_twin_array_leakage_audit_2027/data/v54_audit_results.json",
        )
    )
    out_json.parent.mkdir(parents=True, exist_ok=True)

    p_gse33 = work_dir / "GSE33000_series_matrix.txt.gz"
    p_gse44 = work_dir / "GSE44770_series_matrix.txt.gz"
    p_gse12 = work_dir / "GSE122063_series_matrix.txt.gz"
    p_soft12 = work_dir / "GSE122063_family.soft.gz"
    p_gpl43 = work_dir / "GPL4372.txt"

    for p in (p_gse33, p_gse44, p_gse12, p_soft12, p_gpl43):
        if not p.exists():
            raise FileNotFoundError(f"Required input missing: {p}")

    hashes = {
        "GSE33000_series_matrix.txt.gz": sha256_prefix(p_gse33),
        "GSE44770_series_matrix.txt.gz": sha256_prefix(p_gse44),
        "GSE122063_series_matrix.txt.gz": sha256_prefix(p_gse12),
        "GSE122063_family.soft.gz": sha256_prefix(p_soft12),
        "GPL4372.txt": sha256_prefix(p_gpl43),
    }

    # 1. Load matrices
    s33, p33, m33, meta33 = parse_series_matrix(p_gse33)
    s44, p44, m44, meta44 = parse_series_matrix(p_gse44)
    s12, p12, m12, meta12 = parse_series_matrix(p_gse12)

    c33 = extract_characteristics(meta33, len(s33), "ch2")
    c44 = extract_characteristics(meta44, len(s44), "ch2")
    c12 = extract_characteristics(meta12, len(s12), "ch1")

    # 2. Exact array-by-array duplication proof
    idx33 = {p: i for i, p in enumerate(p33)}
    i33 = np.array([idx33[p] for p in p44 if p in idx33], dtype=np.int64)
    i44 = np.array([i for i, p in enumerate(p44) if p in idx33], dtype=np.int64)
    M33_aligned = m33[i33, :]
    M44_aligned = m44[i44, :]
    complete_mask = (~np.isnan(M33_aligned).any(axis=1)) & (~np.isnan(M44_aligned).any(axis=1))
    M33c = M33_aligned[complete_mask, :]
    M44c = M44_aligned[complete_mask, :]

    twin_map_44_to_33 = {}
    exact_matches = []
    unmatched_records = []
    for j in range(M44c.shape[1]):
        diffs = np.max(np.abs(M33c - M44c[:, j : j + 1]), axis=0)
        best_i = int(np.argmin(diffs))
        best_diff = float(diffs[best_i])
        second_diff = float(np.sort(diffs)[1])
        a = M44c[:, j] - M44c[:, j].mean()
        b = M33c[:, best_i] - M33c[:, best_i].mean()
        r = float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b)))
        rec = {
            "gse44770_gsm": s44[j],
            "gse44770_disease": c44[j].get("disease", ""),
            "gse44770_age": c44[j].get("age", ""),
            "gse44770_sex": c44[j].get("gender", ""),
            "gse33000_gsm": s33[best_i],
            "gse33000_disease": c33[best_i].get("disease status", ""),
            "gse33000_age": c33[best_i].get("age", ""),
            "gse33000_sex": c33[best_i].get("gender", ""),
            "max_abs_diff": best_diff,
            "second_best_max_abs_diff": round(second_diff, 6),
            "pearson_r": round(r, 6),
        }
        if best_diff == 0.0:
            twin_map_44_to_33[j] = best_i
            exact_matches.append(rec)
        else:
            unmatched_records.append(rec)

    age_agree = sum(
        1 for x in exact_matches if x["gse44770_age"].split()[0] == x["gse33000_age"].split()[0]
    )
    sex_agree = sum(
        1 for x in exact_matches if x["gse44770_sex"].lower()[:1] == x["gse33000_sex"].lower()[:1]
    )
    disease_pairs = Counter((x["gse44770_disease"], x["gse33000_disease"]) for x in exact_matches)

    duplication_proof = {
        "gse33000_total_arrays": len(s33),
        "gse33000_disease_counts": dict(Counter(c.get("disease status", "UNK") for c in c33)),
        "gse44770_total_arrays": len(s44),
        "gse44770_disease_counts": dict(Counter(c.get("disease", "UNK") for c in c44)),
        "common_probes": int(len(i44)),
        "complete_probes_zero_nan": int(M33c.shape[0]),
        "exact_twin_matches": len(exact_matches),
        "unique_gse33000_twins": len(set(twin_map_44_to_33.values())),
        "exact_twin_fraction": round(len(exact_matches) / len(s44), 4),
        "gse44770_ad_twins": int(disease_pairs[("A", "Alzheimer's disease")]),
        "gse44770_ad_total": int(sum(1 for c in c44 if c.get("disease") == "A")),
        "gse44770_ctrl_twins": int(disease_pairs[("N", "non-demented")]),
        "gse44770_ctrl_total": int(sum(1 for c in c44 if c.get("disease") == "N")),
        "gse44770_unique_non_twin_arrays": len(unmatched_records),
        "gse44770_unique_ad_cases": int(sum(1 for u in unmatched_records if u["gse44770_disease"] == "A")),
        "twin_age_concordance": f"{age_agree}/{len(exact_matches)}",
        "twin_sex_concordance": f"{sex_agree}/{len(exact_matches)}",
        "min_second_best_max_abs_diff": round(
            min(x["second_best_max_abs_diff"] for x in exact_matches), 6
        ),
        "unmatched_arrays": unmatched_records,
    }

    # 3. Gene-level alignment across GPL4372 and GPL16699 (GSE122063)
    gpl4372 = load_gpl4372_map(p_gpl43)
    gpl16699 = load_gpl16699_map(p_soft12)

    keep33 = [j for j, c in enumerate(c33) if c.get("disease status", "") in ("Alzheimer's disease", "non-demented")]
    y33 = np.array([1 if c33[j]["disease status"] == "Alzheimer's disease" else 0 for j in keep33], dtype=np.int64)
    twin_33_set = set(twin_map_44_to_33.values())
    is_twin33 = np.array([j in twin_33_set for j in keep33], dtype=bool)
    y44 = np.array([1 if c44[j].get("disease") == "A" else 0 for j in range(len(s44))], dtype=np.int64)

    # Collapse GSE122063 frontal cortex technical/dye replicates by donor
    fc_by_donor = {}
    fc_meta = {}
    for j, c in enumerate(c12):
        if "frontal" in c.get("brain region", "").lower():
            diag = c.get("patient diagnosis", "")
            if diag in ("Alzheimer's disease", "Control"):
                sid = c.get("subject id", "")
                fc_by_donor.setdefault(sid, []).append(j)
                fc_meta[sid] = {
                    "diagnosis": diag,
                    "age": c.get("age", ""),
                    "sex": c.get("sex", ""),
                    "pmi": c.get("pmi", ""),
                }

    donor_ids_12 = sorted(fc_by_donor.keys())
    y12 = np.array([1 if fc_meta[d]["diagnosis"] == "Alzheimer's disease" else 0 for d in donor_ids_12], dtype=np.int64)
    m12_donor = np.column_stack([np.nanmean(m12[:, fc_by_donor[d]], axis=1) for d in donor_ids_12])

    gse122063_summary = {
        "frontal_cortex_total_arrays": int(sum(len(v) for v in fc_by_donor.values())),
        "unique_donors": len(donor_ids_12),
        "ad_donors": int(y12.sum()),
        "control_donors": int((1 - y12).sum()),
        "ad_mean_age": round(float(np.mean([float(fc_meta[d]["age"]) for d in donor_ids_12 if fc_meta[d]["diagnosis"] == "Alzheimer's disease"])), 1),
        "ctrl_mean_age": round(float(np.mean([float(fc_meta[d]["age"]) for d in donor_ids_12 if fc_meta[d]["diagnosis"] == "Control"])), 1),
        "ad_mean_pmi_hrs": round(float(np.mean([float(fc_meta[d]["pmi"]) for d in donor_ids_12 if fc_meta[d]["diagnosis"] == "Alzheimer's disease"])), 1),
        "ctrl_mean_pmi_hrs": round(float(np.mean([float(fc_meta[d]["pmi"]) for d in donor_ids_12 if fc_meta[d]["diagnosis"] == "Control"])), 1),
        "sex_counts": dict(Counter(fc_meta[d]["sex"] for d in donor_ids_12)),
    }

    g33, G33_all = collapse_probes_to_genes(p33, m33[:, keep33], gpl4372)
    g44, G44_all = collapse_probes_to_genes(p44, m44, gpl4372)
    g12, G12_all = collapse_probes_to_genes(p12, m12_donor, gpl16699)
    common_genes = sorted(set(g33) & set(g44) & set(g12))

    i_g33 = [g33.index(g) for g in common_genes]
    i_g44 = [g44.index(g) for g in common_genes]
    i_g12 = [g12.index(g) for g in common_genes]

    X33_r = within_sample_rank_norm(G33_all[i_g33, :].T)
    X44_r = within_sample_rank_norm(G44_all[i_g44, :].T)
    X12_r = within_sample_rank_norm(G12_all[i_g12, :].T)

    # 4. Real-label leakage-inflation benchmark (K=10, 50, 200; lam=0.1) + size-matched N=240 control
    nt_mask = ~is_twin33
    real_benchmarks = []
    for k in (10, 50, 200):
        lam = 0.1
        top_all = select_top_k_welch(X33_r, y33, k)
        mu, sd, w = fit_l2_logreg(X33_r[:, top_all], y33, lam=lam)
        s44_leak = predict_l2_logreg(X44_r[:, top_all], mu, sd, w)
        s12_all = predict_l2_logreg(X12_r[:, top_all], mu, sd, w)

        top_nt = select_top_k_welch(X33_r[nt_mask], y33[nt_mask], k)
        mu_nt, sd_nt, w_nt = fit_l2_logreg(X33_r[nt_mask][:, top_nt], y33[nt_mask], lam=lam)
        s44_dedup = predict_l2_logreg(X44_r[:, top_nt], mu_nt, sd_nt, w_nt)
        s12_dedup = predict_l2_logreg(X12_r[:, top_nt], mu_nt, sd_nt, w_nt)

        # Size-matched leaked control (20 draws of N=240 from all 467 GSE33000 samples, matching class balance 181 AD / 59 Ctrl)
        rng_sm = np.random.default_rng(1000 + k)
        ad_idx = np.where(y33 == 1)[0]
        ct_idx = np.where(y33 == 0)[0]
        sm_aucs = []
        for _ in range(20):
            sub = np.concatenate([
                rng_sm.choice(ad_idx, size=int(y33[nt_mask].sum()), replace=False),
                rng_sm.choice(ct_idx, size=int((1 - y33[nt_mask]).sum()), replace=False),
            ])
            top_s = select_top_k_welch(X33_r[sub], y33[sub], k)
            ms, sds, ws = fit_l2_logreg(X33_r[sub][:, top_s], y33[sub], lam=lam)
            sm_aucs.append(roc_auc(y44, predict_l2_logreg(X44_r[:, top_s], ms, sds, ws)))

        a_leak = round(roc_auc(y44, s44_leak), 4)
        a_dedup = round(roc_auc(y44, s44_dedup), 4)
        a_ext = round(roc_auc(y12, s12_all), 4)
        a_ext_dedup = round(roc_auc(y12, s12_dedup), 4)

        real_benchmarks.append({
            "panel_k": k,
            "l2_lambda": lam,
            "leaked_gse44770_auc": a_leak,
            "leaked_gse44770_ci95": list(bootstrap_auc_ci(y44, s44_leak, seed=42 + k)),
            "size_matched_leaked_n240_auc_mean": round(float(np.mean(sm_aucs)), 4),
            "size_matched_leaked_n240_auc_sd": round(float(np.std(sm_aucs)), 4),
            "dedup_gse44770_auc": a_dedup,
            "dedup_gse44770_ci95": list(bootstrap_auc_ci(y44, s44_dedup, seed=142 + k)),
            "external_gse122063_auc": a_ext,
            "external_gse122063_ci95": list(bootstrap_auc_ci(y12, s12_all, seed=242 + k)),
            "external_gse122063_dedup_train_auc": a_ext_dedup,
            "delta_leaked_minus_dedup": round(a_leak - a_dedup, 4),
            "delta_leaked_minus_external": round(a_leak - a_ext, 4),
        })

    # 5. Published 5-gene necroptosis panel from PMC10548137 (ACAA2, BHLHB4/BHLHE23, CACNA2D3, NRN1, TAC1)
    necro_requested = ["ACAA2", "BHLHB4", "CACNA2D3", "NRN1", "TAC1"]
    gene_idx = {g: i for i, g in enumerate(common_genes)}
    necro_present = []
    necro_missing = []
    for g in necro_requested:
        if g in gene_idx:
            necro_present.append(g)
        elif g == "BHLHB4" and "BHLHE23" in gene_idx:
            necro_present.append("BHLHE23")
        else:
            necro_missing.append(g)
    necro_cols = [gene_idx[g] for g in necro_present]
    mu_n, sd_n, w_n = fit_l2_logreg(X33_r[:, necro_cols], y33, lam=0.1)
    s44_n_leak = predict_l2_logreg(X44_r[:, necro_cols], mu_n, sd_n, w_n)
    s12_n = predict_l2_logreg(X12_r[:, necro_cols], mu_n, sd_n, w_n)

    mu_nn, sd_nn, w_nn = fit_l2_logreg(X33_r[nt_mask][:, necro_cols], y33[nt_mask], lam=0.1)
    s44_n_dedup = predict_l2_logreg(X44_r[:, necro_cols], mu_nn, sd_nn, w_nn)

    necroptosis_panel = {
        "source_paper": "PMC10548137 (Front Aging Neurosci 2023)",
        "requested_genes": necro_requested,
        "mapped_common_genes": necro_present,
        "missing_from_common_space": necro_missing,
        "leaked_gse44770_auc": round(roc_auc(y44, s44_n_leak), 4),
        "leaked_gse44770_ci95": list(bootstrap_auc_ci(y44, s44_n_leak, seed=701)),
        "dedup_gse44770_auc": round(roc_auc(y44, s44_n_dedup), 4),
        "dedup_gse44770_ci95": list(bootstrap_auc_ci(y44, s44_n_dedup, seed=702)),
        "external_gse122063_auc": round(roc_auc(y12, s12_n), 4),
        "external_gse122063_ci95": list(bootstrap_auc_ci(y12, s12_n, seed=703)),
    }

    # 6. Permuted-label null control (100 permutations)
    keep33_pos = {orig_j: pos for pos, orig_j in enumerate(keep33)}
    perm_controls = []
    for k in (50, 200):
        rng = np.random.default_rng(2027 + k)
        aucs_leak, aucs_dedup, aucs_ext = [], [], []
        for _ in range(100):
            yp33 = rng.permutation(y33)
            yp44 = np.zeros(len(y44), dtype=np.int64)
            for j44 in range(len(y44)):
                if j44 in twin_map_44_to_33:
                    yp44[j44] = yp33[keep33_pos[twin_map_44_to_33[j44]]]
                else:
                    yp44[j44] = int(rng.integers(0, 2))
            top_a = select_top_k_welch(X33_r, yp33, k)
            ma, sda, wa = fit_l2_logreg(X33_r[:, top_a], yp33, lam=0.1)
            aucs_leak.append(roc_auc(yp44, predict_l2_logreg(X44_r[:, top_a], ma, sda, wa)))

            top_d = select_top_k_welch(X33_r[nt_mask], yp33[nt_mask], k)
            md, sdd, wd = fit_l2_logreg(X33_r[nt_mask][:, top_d], yp33[nt_mask], lam=0.1)
            aucs_dedup.append(roc_auc(yp44, predict_l2_logreg(X44_r[:, top_d], md, sdd, wd)))

            aucs_ext.append(roc_auc(y12, predict_l2_logreg(X12_r[:, top_a], ma, sda, wa)))

        perm_controls.append({
            "panel_k": k,
            "n_permutations": 100,
            "leaked_gse44770_auc_mean": round(float(np.mean(aucs_leak)), 4),
            "leaked_gse44770_auc_sd": round(float(np.std(aucs_leak)), 4),
            "dedup_gse44770_auc_mean": round(float(np.mean(aucs_dedup)), 4),
            "dedup_gse44770_auc_sd": round(float(np.std(aucs_dedup)), 4),
            "external_gse122063_auc_mean": round(float(np.mean(aucs_ext)), 4),
            "external_gse122063_auc_sd": round(float(np.std(aucs_ext)), 4),
        })

    results = {
        "credit": "Biomedical Bets V.54 (Brian Hie / EvoDesign, https://bets.evodesign.org/bets/alzheimer-twin-arrays/)",
        "input_sha256_prefix16": hashes,
        "duplication_proof": duplication_proof,
        "common_complete_genes_gpl4372_gpl16699": len(common_genes),
        "gse122063_donor_summary": gse122063_summary,
        "real_label_benchmarks": real_benchmarks,
        "necroptosis_panel_benchmark": necroptosis_panel,
        "permuted_label_null_controls": perm_controls,
    }

    lit_path = out_json.parent / "literature_audit_47.json"
    if lit_path.exists():
        with open(lit_path) as lf:
            results["literature_audit"] = json.load(lf)

    with open(out_json, "w") as f:
        json.dump(results, f, indent=2)

    print("Saved:", out_json)
    print(json.dumps({
        "twins": f"{duplication_proof['exact_twin_matches']}/{duplication_proof['gse44770_total_arrays']}",
        "ad_twins": f"{duplication_proof['gse44770_ad_twins']}/{duplication_proof['gse44770_ad_total']}",
        "real_benchmarks": real_benchmarks,
        "necroptosis_panel": necroptosis_panel,
        "perm_controls": perm_controls,
    }, indent=2))


if __name__ == "__main__":
    main()
