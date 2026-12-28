import os
#!/usr/bin/env python3
"""
Round 3 referee-hardened statistical analysis of 43,501 released 2022-2026 RCSB PDB
depositions declaring pdbx_initial_refinement_model.

Key features:
- Populates all cohort, source, and exclusion counters directly into JSON.
- Two-way lab clustering (Cameron-Gelbach-Miller: V_t + V_c - V_tc) for all 1:1 matched
  pair SEs, CIs, and TOSTs, plus 5-seed median reporting and minimum passing TOST margins.
- Cluster-bootstrap 95% CIs (1,000 lab-cluster resamples) for tail quantile differences
  (P90/P10), including cryo-EM bonds_RMSZ and angles_RMSZ upper tails.
- Joint lab-clustered fully-interacted PHENIX vs REFMAC model (allowing software-specific
  covariate slopes while accounting for shared labs).
- Restores cryo-EM resolution strata (<3.0A, 3.0-3.5A, >=3.5A), X-ray hybrid sensitivity,
  within-PHENIX DCC_R, and solvent-adjusted DCC_R / DCC_gap.
"""
import json
import math
from collections import Counter
import numpy as np
import pandas as pd
from scipy import stats

RAW_PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data/rcsb_census_2022_2026.jsonl")
META_PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data/rcsb_cluster_meta.jsonl")
OUT_JSON = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data/final_refereed_results.json")


def load_merged():
    meta = {}
    with open(META_PATH, "r", encoding="utf-8") as f:
        for line in f:
            r = json.loads(line)
            meta[r["rcsb_id"]] = r

    rows = []
    audit = {
        "exp_with_af_source": 0,
        "exp_with_af_software": 0,
        "records_with_additional_model_type": 0,
        "pure_is_with_extra_type": 0,
    }
    with open(RAW_PATH, "r", encoding="utf-8") as f:
        for line in f:
            e = json.loads(line)
            eid = e["rcsb_id"]
            m = meta[eid]
            exptl = e.get("exptl") or []
            methods = [x.get("method") for x in exptl if x.get("method")]
            info = e.get("rcsb_entry_info") or {}
            acc = e.get("rcsb_accession_info") or {}
            dep_date = acc.get("deposit_date") or ""
            rel_date = acc.get("initial_release_date") or ""
            dep_year = int(dep_date[:4]) if len(dep_date) >= 4 else None

            models = e.get("pdbx_initial_refinement_model") or []
            types = set((x.get("type") or "").strip().lower() for x in models if x.get("type"))
            sources = set((x.get("source_name") or "").strip() for x in models if x.get("source_name"))
            if types - {"in silico model", "experimental model"}:
                audit["records_with_additional_model_type"] += 1
            has_is = "in silico model" in types
            has_ex = "experimental model" in types
            if has_is and has_ex:
                cat = "hybrid"
            elif has_is:
                cat = "pure_in_silico"
                if types - {"in silico model"}:
                    audit["pure_is_with_extra_type"] += 1
            elif has_ex:
                cat = "pure_experimental"
            else:
                cat = "other"

            src_str = "|".join(sorted(sources)) if sources else "unknown"
            sw_list = e.get("software") or []
            all_sw_names = "|".join((s.get("name") or "").upper() for s in sw_list)
            if cat == "pure_experimental":
                if any(k in src_str.upper() for k in ["ALPHAFOLD", "COLABFOLD", "ROSETTAFOLD", "ESMFOLD"]):
                    audit["exp_with_af_source"] += 1
                if any(k in all_sw_names for k in ["ALPHAFOLD", "COLABFOLD", "ROSETTAFOLD"]):
                    audit["exp_with_af_software"] += 1

            ref_names = []
            for s in sw_list:
                cls = (s.get("classification") or "").lower()
                nm = (s.get("name") or "").upper()
                if "refinement" in cls and nm:
                    ref_names.append(nm)
            rjoin = "|".join(ref_names)
            if "PHENIX" in rjoin:
                ref_sw = "PHENIX"
            elif "REFMAC" in rjoin:
                ref_sw = "REFMAC"
            elif "BUSTER" in rjoin:
                ref_sw = "BUSTER"
            elif ref_names:
                ref_sw = "OTHER_SW"
            else:
                ref_sw = "unknown"

            res_list = info.get("resolution_combined") or []
            res = float(res_list[0]) if res_list and res_list[0] is not None else np.nan
            geom = (e.get("pdbx_vrpt_summary_geometry") or [{}])[0] or {}
            diff = (e.get("pdbx_vrpt_summary_diffraction") or [{}])[0] or {}
            em = (e.get("pdbx_vrpt_summary_em") or [{}])[0] or {}
            ref = (e.get("refine") or [{}])[0] or {}

            dcc_r = diff.get("DCC_R")
            dcc_rfree = diff.get("DCC_Rfree")
            pdb_rfree = ref.get("ls_R_factor_R_free")

            rows.append({
                "rcsb_id": eid,
                "method": methods[0] if len(methods) == 1 else "MULTI",
                "method_count": info.get("experimental_method_count") or len(methods),
                "dep_year": dep_year,
                "rel_date": rel_date[:10],
                "model_cat": cat,
                "model_source": src_str,
                "is_group_dep": bool(e.get("pdbx_deposit_group")),
                "resolution": res,
                "mw_kda": info.get("molecular_weight"),
                "protein_entities": info.get("polymer_entity_count_protein") or 0,
                "na_entities": info.get("polymer_entity_count_nucleic_acid") or 0,
                "refinement_sw": ref_sw,
                "em_refinement_sw": m["em_refinement_sw"],
                "solvent_pct": m["solvent_pct"],
                "lab_cluster": m["lab_cluster"],
                "paper_cluster": m["paper_cluster"],
                "clashscore": geom.get("clashscore"),
                "rama_outliers": geom.get("percent_ramachandran_outliers"),
                "rotamer_outliers": geom.get("percent_rotamer_outliers"),
                "bonds_rmsz": geom.get("bonds_RMSZ"),
                "angles_rmsz": geom.get("angles_RMSZ"),
                "dcc_r": dcc_r,
                "dcc_rfree": dcc_rfree,
                "dcc_gap": (dcc_rfree - dcc_r) if (dcc_r is not None and dcc_rfree is not None) else np.nan,
                "fo_fc_corr": diff.get("Fo_Fc_correlation"),
                "rsrz_outliers": diff.get("percent_RSRZ_outliers"),
                "pdb_rfree": pdb_rfree,
                "rfree_discrepancy": (dcc_rfree - pdb_rfree) if (dcc_rfree is not None and pdb_rfree is not None) else np.nan,
                "b_iso_mean": ref.get("B_iso_mean"),
                "q_score": em.get("Q_score"),
                "atom_incl_all": em.get("atom_inclusion_all_atoms"),
                "atom_incl_bb": em.get("atom_inclusion_backbone"),
            })
    df = pd.DataFrame(rows)
    df["log_mw"] = np.log10(df["mw_kda"].clip(lower=1.0))
    df["res_sq"] = df["resolution"] ** 2
    df["res_cu"] = df["resolution"] ** 3
    df["dep_year_str"] = df["dep_year"].astype(str)
    return df, audit


def ols_cr1(sub, metric, covariates, group_col="is_in_silico", cluster_col="lab_cluster"):
    cols = list(dict.fromkeys([metric, group_col, cluster_col] + covariates))
    d = sub[cols].dropna().copy()
    if len(d) < 50 or d[group_col].sum() < 10 or (len(d) - d[group_col].sum()) < 10:
        return None
    y = d[metric].values.astype(float)
    X_parts = [np.ones((len(d), 1)), d[[group_col]].values.astype(float)]
    for c in covariates:
        if pd.api.types.is_string_dtype(d[c]) or d[c].dtype == object or isinstance(d[c].dtype, pd.CategoricalDtype):
            dum = pd.get_dummies(d[c], drop_first=True, dtype=float).values
            if dum.shape[1] > 0:
                X_parts.append(dum)
        else:
            v = d[c].values.astype(float)
            sd = np.std(v)
            if sd > 1e-12:
                v = (v - np.mean(v)) / sd
            X_parts.append(v.reshape(-1, 1))
    X = np.hstack(X_parts)
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    n, k = X.shape
    XtX_inv = np.linalg.pinv(X.T @ X)

    cl_codes, uniques = pd.factorize(d[cluster_col])
    G = len(uniques)
    Xe = X * resid[:, None]
    cluster_sums = np.zeros((G, k), dtype=float)
    np.add.at(cluster_sums, cl_codes, Xe)
    meat = cluster_sums.T @ cluster_sums
    scale = (G / max(G - 1, 1)) * ((n - 1) / max(n - k, 1))
    cov = scale * (XtX_inv @ meat @ XtX_inv)
    se = math.sqrt(max(cov[1, 1], 1e-18))
    b = float(beta[1])
    t_val = b / se
    p = float(2 * stats.t.sf(abs(t_val), df=max(G - 1, 1)))
    tcrit = float(stats.t.ppf(0.975, df=max(G - 1, 1)))
    return {
        "n": int(n),
        "n_is": int(d[group_col].sum()),
        "n_exp": int(n - d[group_col].sum()),
        "n_clusters": int(G),
        "beta": round(b, 5),
        "se_cr1": round(se, 5),
        "ci95_lo": round(b - tcrit * se, 5),
        "ci95_hi": round(b + tcrit * se, 5),
        "t": round(t_val, 2),
        "p": p,
    }


def ols_joint_interaction_cr1(sub, metric, covs, sw_col="is_phenix", is_col="is_in_silico", cluster_col="lab_cluster"):
    """Fully-interacted joint OLS allowing different covariate slopes by software, lab-clustered CR1."""
    cols = list(dict.fromkeys([metric, sw_col, is_col, cluster_col] + covs))
    d = sub[cols].dropna().copy()
    y = d[metric].values.astype(float)
    sw = d[sw_col].values.astype(float)
    isv = d[is_col].values.astype(float)
    inter = isv * sw

    # Build base covariate matrix Z (including intercept)
    Z_parts = [np.ones((len(d), 1))]
    for c in covs:
        if pd.api.types.is_string_dtype(d[c]) or d[c].dtype == object or isinstance(d[c].dtype, pd.CategoricalDtype):
            dum = pd.get_dummies(d[c], drop_first=True, dtype=float).values
            if dum.shape[1] > 0:
                Z_parts.append(dum)
        else:
            v = d[c].values.astype(float)
            sd = np.std(v)
            if sd > 1e-12:
                v = (v - np.mean(v)) / sd
            Z_parts.append(v.reshape(-1, 1))
    Z = np.hstack(Z_parts)
    # Columns: [inter, isv, Z, Z*sw] -> beta[0] is exact PHENIX - REFMAC interaction with separate slopes!
    X = np.hstack([inter.reshape(-1, 1), isv.reshape(-1, 1), Z, Z * sw[:, None]])
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    n, k = X.shape
    XtX_inv = np.linalg.pinv(X.T @ X)
    cl_codes, uniques = pd.factorize(d[cluster_col])
    G = len(uniques)
    Xe = X * resid[:, None]
    cluster_sums = np.zeros((G, k), dtype=float)
    np.add.at(cluster_sums, cl_codes, Xe)
    meat = cluster_sums.T @ cluster_sums
    scale = (G / max(G - 1, 1)) * ((n - 1) / max(n - k, 1))
    cov = scale * (XtX_inv @ meat @ XtX_inv)
    se = math.sqrt(max(cov[0, 0], 1e-18))
    b = float(beta[0])
    t_val = b / se
    p = float(2 * stats.t.sf(abs(t_val), df=max(G - 1, 1)))
    tcrit = float(stats.t.ppf(0.975, df=max(G - 1, 1)))
    return {
        "n": int(n),
        "n_clusters": int(G),
        "beta_interaction": round(b, 5),
        "se_cr1": round(se, 5),
        "ci95_lo": round(b - tcrit * se, 5),
        "ci95_hi": round(b + tcrit * se, 5),
        "t": round(t_val, 2),
        "p": p,
    }


def match_1to1(sub, exact_cols, res_caliper=0.05, logmw_caliper=0.15, seed=42):
    rng = np.random.default_rng(seed)
    d = sub.dropna(subset=["resolution", "log_mw"] + exact_cols).copy()
    d = d.sort_values("rcsb_id").reset_index(drop=True)
    pairs = []
    matched_t = set()
    for _, grp in d.groupby(exact_cols, observed=True):
        treated = grp[grp["is_in_silico"] == 1]
        ctrl = grp[grp["is_in_silico"] == 0]
        if len(treated) == 0 or len(ctrl) == 0:
            continue
        c_res = ctrl["resolution"].values
        c_mw = ctrl["log_mw"].values
        c_idx = ctrl.index.values
        used = np.zeros(len(ctrl), dtype=bool)
        t_order = rng.permutation(len(treated))
        t_res = treated["resolution"].values
        t_mw = treated["log_mw"].values
        t_idx = treated.index.values
        for i in t_order:
            d_res = np.abs(c_res - t_res[i])
            d_mw = np.abs(c_mw - t_mw[i])
            ok = (~used) & (d_res <= res_caliper) & (d_mw <= logmw_caliper)
            if not np.any(ok):
                continue
            dist = np.where(ok, (d_res / res_caliper) ** 2 + (d_mw / logmw_caliper) ** 2, np.inf)
            j = int(np.argmin(dist))
            used[j] = True
            pairs.append((int(t_idx[i]), int(c_idx[j])))
            matched_t.add(int(t_idx[i]))
    t_all = d[d["is_in_silico"] == 1]
    t_unm = t_all[~t_all.index.isin(matched_t)]
    tr_res = np.array([d.at[t, "resolution"] for t, _ in pairs])
    co_res = np.array([d.at[c, "resolution"] for _, c in pairs])
    tr_mw = np.array([d.at[t, "log_mw"] for t, _ in pairs])
    co_mw = np.array([d.at[c, "log_mw"] for _, c in pairs])
    bal = {
        "n_pairs": len(pairs),
        "n_eligible_is": int(len(t_all)),
        "match_rate_pct": round(100.0 * len(pairs) / max(len(t_all), 1), 1),
        "mean_abs_dres": round(float(np.mean(np.abs(tr_res - co_res))), 5),
        "signed_dres": round(float(np.mean(tr_res - co_res)), 5),
        "smd_res": round(float((np.mean(tr_res) - np.mean(co_res)) / math.sqrt(0.5 * (np.var(tr_res) + np.var(co_res)))), 4),
        "signed_dlogmw": round(float(np.mean(tr_mw - co_mw)), 5),
        "smd_logmw": round(float((np.mean(tr_mw) - np.mean(co_mw)) / math.sqrt(0.5 * (np.var(tr_mw) + np.var(co_mw)))), 4),
        "unmatched_n": int(len(t_unm)),
        "unmatched_median_res": round(float(t_unm["resolution"].median()), 3) if len(t_unm) else None,
        "matched_median_res": round(float(np.median(tr_res)), 3),
    }
    return d, pairs, bal


def one_way_var(e, cluster_labels):
    codes, uniques = pd.factorize(pd.Series(cluster_labels))
    G = len(uniques)
    s = np.zeros(G, dtype=float)
    np.add.at(s, codes, e)
    n = len(e)
    return (G / max(G - 1, 1)) * float(np.sum(s ** 2)) / (n ** 2), G


def paired_twoway_stats(d, pairs, metric, tost_delta=None, tail_high=True, n_boot=1000, seed=42):
    """Paired stats with TWO-WAY lab clustering (treated lab + control lab via CGM) and bootstrap tail CI."""
    t_vals, c_vals, t_labs, c_labs = [], [], [], []
    for ti, ci in pairs:
        tv = d.at[ti, metric]
        cv = d.at[ci, metric]
        if pd.notna(tv) and pd.notna(cv):
            t_vals.append(float(tv))
            c_vals.append(float(cv))
            t_labs.append(d.at[ti, "lab_cluster"])
            c_labs.append(d.at[ci, "lab_cluster"])
    if len(t_vals) < 30:
        return None
    t_arr = np.array(t_vals)
    c_arr = np.array(c_vals)
    diff = t_arr - c_arr
    n = len(diff)
    mean_d = float(np.mean(diff))
    med_d = float(np.median(diff))
    e = diff - mean_d

    # Two-way CGM cluster variance: V_t + V_c - V_tc (floored at max(V_t, V_c))
    v_t, G_t = one_way_var(e, t_labs)
    v_c, G_c = one_way_var(e, c_labs)
    tc_labs = [f"{a}|{b}" for a, b in zip(t_labs, c_labs)]
    v_tc, G_tc = one_way_var(e, tc_labs)
    v_2w = max(v_t + v_c - v_tc, v_t, v_c)
    se_2w = math.sqrt(max(v_2w, 1e-18))
    df_2w = max(min(G_t, G_c) - 1, 1)

    t_stat = mean_d / se_2w
    p_2w = float(2 * stats.t.sf(abs(t_stat), df=df_2w))
    tcrit_95 = float(stats.t.ppf(0.975, df=df_2w))
    tcrit_90 = float(stats.t.ppf(0.95, df=df_2w))

    # Tail quantile difference + cluster bootstrap 95% CI (clustered on treated lab)
    q_pct = 90 if tail_high else 10
    q_is = float(np.percentile(t_arr, q_pct))
    q_exp = float(np.percentile(c_arr, q_pct))
    q_diff = q_is - q_exp

    # Fast lab-cluster bootstrap for tail CI
    rng = np.random.default_rng(seed)
    codes, uniques = pd.factorize(pd.Series(t_labs))
    G_b = len(uniques)
    # Pre-group indices by cluster
    cl_idx = [[] for _ in range(G_b)]
    for idx_i, cc in enumerate(codes):
        cl_idx[cc].append(idx_i)
    boot_q = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        drawn_cl = rng.integers(0, G_b, size=G_b)
        sel = [i for cc in drawn_cl for i in cl_idx[cc]]
        boot_q[b] = np.percentile(t_arr[sel], q_pct) - np.percentile(c_arr[sel], q_pct)
    tail_ci = [round(float(np.percentile(boot_q, 2.5)), 5), round(float(np.percentile(boot_q, 97.5)), 5)]

    tail = {
        "pct": q_pct,
        "val_is": round(q_is, 4),
        "val_exp": round(q_exp, 4),
        "diff": round(q_diff, 5),
        "ci95_boot": tail_ci,
    }

    out = {
        "n_pairs": int(n),
        "n_treated_labs": int(G_t),
        "n_control_labs": int(G_c),
        "mean_is": round(float(np.mean(t_arr)), 5),
        "mean_exp": round(float(np.mean(c_arr)), 5),
        "paired_mean_diff": round(mean_d, 5),
        "se_2way": round(se_2w, 5),
        "ci95_2way": [round(mean_d - tcrit_95 * se_2w, 5), round(mean_d + tcrit_95 * se_2w, 5)],
        "paired_med_diff": round(med_d, 5),
        "p_2way": p_2w,
        "min_passing_margin_05": round(abs(mean_d) + tcrit_90 * se_2w, 5),
        "tail": tail,
    }
    if tost_delta is not None:
        t_lo = (mean_d - (-tost_delta)) / se_2w
        t_hi = (tost_delta - mean_d) / se_2w
        p_tost = float(max(stats.t.sf(t_lo, df_2w), stats.t.sf(t_hi, df_2w)))
        out["tost_delta"] = tost_delta
        out["tost_p_2way"] = p_tost
        out["tost_equiv_05"] = bool(p_tost < 0.05)
    return out


def holm_adjust(p_dict):
    items = sorted(p_dict.items(), key=lambda x: x[1])
    m = len(items)
    adj = {}
    running_max = 0.0
    for idx, (k, p) in enumerate(items):
        val = min(1.0, p * (m - idx))
        running_max = max(running_max, val)
        adj[k] = running_max
    return adj


def shapley_2block(sub, metric, block_a, block_b):
    b_naive = ols_cr1(sub, metric, [])["beta"]
    b_a = ols_cr1(sub, metric, block_a)["beta"]
    b_b = ols_cr1(sub, metric, block_b)["beta"]
    b_ab = ols_cr1(sub, metric, block_a + block_b)["beta"]
    red_a = 0.5 * ((b_naive - b_a) + (b_b - b_ab))
    red_b = 0.5 * ((b_naive - b_b) + (b_a - b_ab))
    tot = b_naive - b_ab
    return {
        "naive": b_naive,
        "only_a": b_a,
        "only_b": b_b,
        "full_ab": b_ab,
        "shapley_a_pct_of_naive": round(100.0 * red_a / b_naive, 1) if abs(b_naive) > 1e-9 else None,
        "shapley_b_pct_of_naive": round(100.0 * red_b / b_naive, 1) if abs(b_naive) > 1e-9 else None,
        "total_pct_of_naive": round(100.0 * tot / b_naive, 1) if abs(b_naive) > 1e-9 else None,
    }


def main():
    df, audit = load_merged()

    # Exact exclusion bookkeeping
    xr_base = df[(df["method"] == "X-RAY DIFFRACTION") & (df["method_count"] == 1) & (df["model_cat"].isin(["pure_in_silico", "pure_experimental"]))]
    audit["xray_group_dep_exp_excluded"] = int((xr_base["is_group_dep"] & (xr_base["model_cat"] == "pure_experimental")).sum())
    audit["xray_group_dep_is_excluded"] = int((xr_base["is_group_dep"] & (xr_base["model_cat"] == "pure_in_silico")).sum())
    xr_nogrp_nona = xr_base[(~xr_base["is_group_dep"]) & (xr_base["na_entities"] == 0)]
    audit["xray_over_6A_excluded"] = int((xr_nogrp_nona["resolution"] > 6.0).sum())
    audit["xray_zero_protein_excluded"] = int(((xr_nogrp_nona["resolution"] <= 6.0) & (xr_nogrp_nona["protein_entities"] == 0)).sum())

    xr = xr_nogrp_nona[(xr_nogrp_nona["protein_entities"] >= 1) & (xr_nogrp_nona["resolution"].notna()) & (xr_nogrp_nona["resolution"] <= 6.0)].copy()
    xr["is_in_silico"] = (xr["model_cat"] == "pure_in_silico").astype(int)

    em = df[
        (df["method"] == "ELECTRON MICROSCOPY") & (df["method_count"] == 1)
        & (~df["is_group_dep"]) & (df["protein_entities"] >= 1) & (df["na_entities"] == 0)
        & (df["dep_year"] >= 2023) & (df["model_cat"].isin(["pure_in_silico", "pure_experimental"]))
        & (df["resolution"].notna()) & (df["resolution"] <= 8.0)
    ].copy()
    em["is_in_silico"] = (em["model_cat"] == "pure_in_silico").astype(int)

    audit["xray_ctrl_sole_pdb_source"] = int(((xr["is_in_silico"] == 0) & (xr["model_source"] == "PDB")).sum())
    audit["em_ctrl_sole_pdb_source"] = int(((em["is_in_silico"] == 0) & (em["model_source"] == "PDB")).sum())

    res = {
        "misclassification_and_exclusions": audit,
        "census_breakdown": {
            "total": int(len(df)),
            "latest_release_date": str(df["rel_date"].max()),
            "by_method_cat": pd.crosstab(df["method"], df["model_cat"]).to_dict(),
            "pure_is_sources_top6": df[df["model_cat"] == "pure_in_silico"]["model_source"].value_counts().head(6).to_dict(),
            "xray_primary_n": int(len(xr)),
            "xray_primary_is": int(xr["is_in_silico"].sum()),
            "xray_primary_exp": int((1 - xr["is_in_silico"]).sum()),
            "xray_res_median_is": round(float(xr[xr["is_in_silico"] == 1]["resolution"].median()), 3),
            "xray_res_median_exp": round(float(xr[xr["is_in_silico"] == 0]["resolution"].median()), 3),
            "xray_res_mean_is": round(float(xr[xr["is_in_silico"] == 1]["resolution"].mean()), 3),
            "xray_res_mean_exp": round(float(xr[xr["is_in_silico"] == 0]["resolution"].mean()), 3),
            "em_primary_n": int(len(em)),
            "em_primary_is": int(em["is_in_silico"].sum()),
            "em_primary_exp": int((1 - em["is_in_silico"]).sum()),
            "em_res_median_is": round(float(em[em["is_in_silico"] == 1]["resolution"].median()), 3),
            "em_res_median_exp": round(float(em[em["is_in_silico"] == 0]["resolution"].median()), 3),
            "em_res_mean_is": round(float(em[em["is_in_silico"] == 1]["resolution"].mean()), 3),
            "em_res_mean_exp": round(float(em[em["is_in_silico"] == 0]["resolution"].mean()), 3),
        },
    }

    # Annual adoption table (exact counts from JSONL)
    annual = {}
    for m_key, m_val in [("xray", "X-RAY DIFFRACTION"), ("em", "ELECTRON MICROSCOPY")]:
        annual[m_key] = {}
        for y in [2022, 2023, 2024, 2025, 2026]:
            sub = df[(df["method"] == m_val) & (df["dep_year"] == y)]
            is_h = int(sub["model_cat"].isin(["pure_in_silico", "hybrid"]).sum())
            annual[m_key][str(y)] = {"tagged": int(len(sub)), "is_or_hybrid": is_h, "pct": round(100.0 * is_h / max(len(sub), 1), 1)}
    res["annual_adoption"] = annual

    res["xray_sw_shares"] = pd.crosstab(xr["refinement_sw"], xr["model_cat"]).to_dict()
    res["em_sw_shares"] = pd.crosstab(em["em_refinement_sw"], em["model_cat"]).to_dict()

    # 1. Shapley decomposition
    block_a = ["resolution", "res_sq", "res_cu", "log_mw", "dep_year_str"]
    res["shapley"] = {
        "xray_dcc_rfree": shapley_2block(xr, "dcc_rfree", block_a, ["refinement_sw"]),
        "xray_bonds_rmsz": shapley_2block(xr, "bonds_rmsz", block_a, ["refinement_sw"]),
        "xray_angles_rmsz": shapley_2block(xr, "angles_rmsz", block_a, ["refinement_sw"]),
        "em_q_score": shapley_2block(em, "q_score", block_a, ["em_refinement_sw"]),
    }

    # 2. OLS models (CR1 lab-clustered)
    covs_xr = block_a + ["refinement_sw"]
    covs_xr_solv = covs_xr + ["solvent_pct"]
    covs_em = block_a + ["em_refinement_sw"]
    res["xray_ols_cr1"] = {
        m: {
            "nosw": ols_cr1(xr, m, block_a),
            "full": ols_cr1(xr, m, covs_xr),
            "full_plus_solvent": ols_cr1(xr, m, covs_xr_solv),
            "paper_clustered": ols_cr1(xr, m, covs_xr, cluster_col="paper_cluster"),
        }
        for m in ["dcc_rfree", "dcc_r", "dcc_gap", "rfree_discrepancy", "pdb_rfree", "b_iso_mean"]
    }
    res["em_ols_cr1"] = {
        m: {
            "nosw": ols_cr1(em, m, block_a),
            "full": ols_cr1(em, m, covs_em),
            "paper_clustered": ols_cr1(em, m, covs_em, cluster_col="paper_cluster"),
        }
        for m in ["q_score", "atom_incl_all", "atom_incl_bb", "clashscore"]
    }

    # 3. 5-seed matching -> select median seed for primary endpoint!
    seeds = [42, 101, 202, 303, 404]
    xr_seed_runs = []
    for sd in seeds:
        xd_s, xp_s, xb_s = match_1to1(xr, ["dep_year", "refinement_sw"], 0.05, 0.15, seed=sd)
        st = paired_twoway_stats(xd_s, xp_s, "dcc_rfree", 0.005, True, n_boot=50, seed=sd)
        xr_seed_runs.append({"seed": sd, "diff": st["paired_mean_diff"], "tost_p": st["tost_p_2way"], "se": st["se_2way"]})
    xr_med_seed = sorted(xr_seed_runs, key=lambda x: x["diff"])[2]["seed"]

    em_seed_runs = []
    for sd in seeds:
        ed_s, ep_s, eb_s = match_1to1(em, ["dep_year"], 0.10, 0.20, seed=sd)
        st = paired_twoway_stats(ed_s, ep_s, "q_score", 0.010, False, n_boot=50, seed=sd)
        em_seed_runs.append({"seed": sd, "diff": st["paired_mean_diff"], "tost_p": st["tost_p_2way"], "se": st["se_2way"]})
    em_med_seed = sorted(em_seed_runs, key=lambda x: x["diff"])[2]["seed"]

    xr_d, xr_pairs, xr_bal = match_1to1(xr, ["dep_year", "refinement_sw"], 0.05, 0.15, seed=xr_med_seed)
    em_d, em_pairs, em_bal = match_1to1(em, ["dep_year"], 0.10, 0.20, seed=em_med_seed)

    xr_spec = [
        ("dcc_rfree", 0.005, True),
        ("dcc_r", 0.005, True),
        ("dcc_gap", 0.002, True),
        ("fo_fc_corr", 0.005, False),
        ("rsrz_outliers", 1.0, True),
        ("rfree_discrepancy", 0.002, True),
        ("clashscore", 0.5, True),
        ("rama_outliers", 0.05, True),
        ("rotamer_outliers", 0.25, True),
        ("bonds_rmsz", 0.02, True),
        ("angles_rmsz", 0.02, True),
    ]
    xr_matched = {m: paired_twoway_stats(xr_d, xr_pairs, m, tost_delta=d, tail_high=th, n_boot=1000, seed=42) for m, d, th in xr_spec}
    xr_holm = holm_adjust({m: xr_matched[m]["p_2way"] for m, _, _ in xr_spec if m != "dcc_rfree"})
    for m, hp in xr_holm.items():
        xr_matched[m]["p_holm"] = hp

    common_pairs = [
        (ti, ci) for ti, ci in xr_pairs
        if pd.notna(xr_d.at[ti, "dcc_rfree"]) and pd.notna(xr_d.at[ci, "dcc_rfree"])
        and pd.notna(xr_d.at[ti, "dcc_r"]) and pd.notna(xr_d.at[ci, "dcc_r"])
    ]
    xr_common = {m: paired_twoway_stats(xr_d, common_pairs, m, tost_delta=d, tail_high=True, n_boot=200) for m, d in [("dcc_rfree", 0.005), ("dcc_r", 0.005), ("dcc_gap", 0.002)]}

    em_spec = [
        ("q_score", 0.010, False),
        ("atom_incl_all", 0.020, False),
        ("atom_incl_bb", 0.020, False),
        ("clashscore", 0.5, True),
        ("rama_outliers", 0.05, True),
        ("rotamer_outliers", 0.25, True),
        ("bonds_rmsz", 0.02, True),
        ("angles_rmsz", 0.02, True),
    ]
    em_matched = {m: paired_twoway_stats(em_d, em_pairs, m, tost_delta=d, tail_high=th, n_boot=1000, seed=42) for m, d, th in em_spec}
    em_holm = holm_adjust({m: em_matched[m]["p_2way"] for m, _, _ in em_spec if m != "q_score"})
    for m, hp in em_holm.items():
        em_matched[m]["p_holm"] = hp

    res["xray_matched_2way"] = {"median_seed": xr_med_seed, "seed_runs": xr_seed_runs, "balance": xr_bal, "metrics": xr_matched, "common_dcc_pairs": xr_common}
    res["em_matched_2way"] = {"median_seed": em_med_seed, "seed_runs": em_seed_runs, "balance": em_bal, "metrics": em_matched}

    # 4. AlphaFold-only matched + Other vs AlphaFold
    xr_af = xr[(xr["model_cat"] == "pure_experimental") | (xr["model_source"] == "AlphaFold")].copy()
    em_af = em[(em["model_cat"] == "pure_experimental") | (em["model_source"] == "AlphaFold")].copy()
    xaf_d, xaf_p, _ = match_1to1(xr_af, ["dep_year", "refinement_sw"], 0.05, 0.15, seed=xr_med_seed)
    eaf_d, eaf_p, _ = match_1to1(em_af, ["dep_year"], 0.10, 0.20, seed=em_med_seed)

    xr_ao = xr[xr["model_source"].isin(["AlphaFold", "Other"]) & (xr["model_cat"] == "pure_in_silico")].copy()
    xr_ao["is_other"] = (xr_ao["model_source"] == "Other").astype(int)
    em_ao = em[em["model_source"].isin(["AlphaFold", "Other"]) & (em["model_cat"] == "pure_in_silico")].copy()
    em_ao["is_other"] = (em_ao["model_source"] == "Other").astype(int)

    res["alphafold_only"] = {
        "xray_matched_dcc_rfree": paired_twoway_stats(xaf_d, xaf_p, "dcc_rfree", 0.005, True, n_boot=500),
        "em_matched_q_score": paired_twoway_stats(eaf_d, eaf_p, "q_score", 0.010, False, n_boot=500),
        "xray_other_minus_alphafold_dcc_rfree": ols_cr1(xr_ao, "dcc_rfree", covs_xr, group_col="is_other"),
        "em_other_minus_alphafold_q_score": ols_cr1(em_ao, "q_score", covs_em, group_col="is_other"),
    }

    # 5. Sensitivities: EM & X-ray hybrids, expanded all-entries, EM resolution strata, joint PHENIX vs REFMAC, yearly
    xr_hyb = df[
        (df["method"] == "X-RAY DIFFRACTION") & (df["method_count"] == 1)
        & (~df["is_group_dep"]) & (df["protein_entities"] >= 1) & (df["na_entities"] == 0)
        & (df["resolution"].notna()) & (df["resolution"] <= 6.0)
        & (df["model_cat"].isin(["hybrid", "pure_experimental"]))
    ].copy()
    xr_hyb["is_hyb"] = (xr_hyb["model_cat"] == "hybrid").astype(int)

    em_hyb = df[
        (df["method"] == "ELECTRON MICROSCOPY") & (df["method_count"] == 1)
        & (~df["is_group_dep"]) & (df["protein_entities"] >= 1) & (df["na_entities"] == 0)
        & (df["dep_year"] >= 2023) & (df["resolution"].notna()) & (df["resolution"] <= 8.0)
        & (df["model_cat"].isin(["hybrid", "pure_experimental"]))
    ].copy()
    em_hyb["is_hyb"] = (em_hyb["model_cat"] == "hybrid").astype(int)

    em_pool = df[
        (df["method"] == "ELECTRON MICROSCOPY") & (df["method_count"] == 1)
        & (~df["is_group_dep"]) & (df["protein_entities"] >= 1) & (df["na_entities"] == 0)
        & (df["dep_year"] >= 2023) & (df["resolution"].notna()) & (df["resolution"] <= 8.0)
        & (df["model_cat"].isin(["pure_in_silico", "hybrid", "pure_experimental"]))
    ].copy()
    em_pool["is_any_is"] = em_pool["model_cat"].isin(["pure_in_silico", "hybrid"]).astype(int)

    xr_all = df[(df["method"] == "X-RAY DIFFRACTION") & (df["method_count"] == 1) & (df["model_cat"].isin(["pure_in_silico", "pure_experimental"])) & (df["resolution"].notna()) & (df["resolution"] <= 6.0)].copy()
    xr_all["is_in_silico"] = (xr_all["model_cat"] == "pure_in_silico").astype(int)
    em_all = df[(df["method"] == "ELECTRON MICROSCOPY") & (df["method_count"] == 1) & (df["dep_year"] >= 2023) & (df["model_cat"].isin(["pure_in_silico", "pure_experimental"])) & (df["resolution"].notna()) & (df["resolution"] <= 8.0)].copy()
    em_all["is_in_silico"] = (em_all["model_cat"] == "pure_in_silico").astype(int)

    # EM resolution strata (<3.0, 3.0-3.5, >=3.5 A)
    em_strata = {}
    for lbl, lo, hi in [("high_lt_3.0A", 0.0, 3.0), ("med_3.0_3.5A", 3.0, 3.5), ("low_ge_3.5A", 3.5, 8.01)]:
        sub_s = em[(em["resolution"] >= lo) & (em["resolution"] < hi)]
        em_strata[lbl] = {m: ols_cr1(sub_s, m, ["resolution", "res_sq", "log_mw", "dep_year_str", "em_refinement_sw"]) for m in ["q_score", "atom_incl_bb", "clashscore"]}

    # Software-specific + JOINT lab-clustered fully-interacted PHENIX vs REFMAC
    sw_sep = {}
    for sw in ["PHENIX", "REFMAC", "BUSTER"]:
        sub_sw = xr[xr["refinement_sw"] == sw]
        sw_sep[sw] = {m: ols_cr1(sub_sw, m, block_a) for m in ["dcc_rfree", "dcc_r", "dcc_gap", "rfree_discrepancy", "clashscore", "rotamer_outliers", "bonds_rmsz"]}

    xr_pr = xr[xr["refinement_sw"].isin(["PHENIX", "REFMAC"])].copy()
    xr_pr["is_phenix"] = (xr_pr["refinement_sw"] == "PHENIX").astype(int)
    joint_pr = ols_joint_interaction_cr1(xr_pr, "dcc_rfree", block_a)

    xr_tr = xr.copy()
    xr_tr["yr_c"] = xr_tr["dep_year"] - 2024.0
    xr_tr["is_x_yr"] = xr_tr["is_in_silico"] * xr_tr["yr_c"]
    yr_trend = ols_cr1(xr_tr, "dcc_rfree", ["is_in_silico", "yr_c", "resolution", "res_sq", "res_cu", "log_mw", "refinement_sw"], group_col="is_x_yr")

    res["sensitivities"] = {
        "xray_hybrid_vs_exp": {m: ols_cr1(xr_hyb, m, covs_xr, group_col="is_hyb") for m in ["dcc_rfree", "dcc_r", "dcc_gap"]},
        "em_hybrid_vs_exp": {m: ols_cr1(em_hyb, m, covs_em, group_col="is_hyb") for m in ["q_score", "atom_incl_all", "atom_incl_bb", "clashscore"]},
        "em_pooled_is_plus_hybrid": {m: ols_cr1(em_pool, m, covs_em, group_col="is_any_is") for m in ["q_score", "atom_incl_all", "atom_incl_bb"]},
        "xray_all_incl_group_na": {m: ols_cr1(xr_all, m, covs_xr) for m in ["dcc_rfree", "dcc_r", "dcc_gap", "rsrz_outliers", "bonds_rmsz"]},
        "em_all_incl_group_na": {m: ols_cr1(em_all, m, covs_em) for m in ["q_score", "atom_incl_all", "atom_incl_bb", "clashscore"]},
        "xray_2023_2026_only": {m: ols_cr1(xr[xr["dep_year"] >= 2023], m, covs_xr) for m in ["dcc_rfree", "dcc_r", "dcc_gap"]},
        "em_resolution_strata": em_strata,
        "xray_by_software_separate_slopes": sw_sep,
        "phenix_minus_refmac_joint_cr1": joint_pr,
        "xray_dcc_rfree_year_trend": yr_trend,
        "xray_by_year_dcc_rfree": {str(y): ols_cr1(xr[xr["dep_year"] == y], "dcc_rfree", ["resolution", "res_sq", "res_cu", "log_mw", "refinement_sw"]) for y in [2022, 2023, 2024, 2025, 2026]},
        "em_by_year_q_score": {str(y): ols_cr1(em[em["dep_year"] == y], "q_score", ["resolution", "res_sq", "res_cu", "log_mw", "em_refinement_sw"]) for y in [2023, 2024, 2025, 2026]},
    }

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)
    print("Wrote:", OUT_JSON)
    print("X-ray 2-way DCC_Rfree:", xr_matched["dcc_rfree"])
    print("EM 2-way Q_score (median seed):", em_matched["q_score"])
    print("EM seeds:", em_seed_runs)
    print("EM bonds/angles tails:", em_matched["bonds_rmsz"]["tail"], em_matched["angles_rmsz"]["tail"])
    print("Joint PHENIX-REFMAC CR1:", joint_pr)
    print("EM low-res >=3.5A:", em_strata["low_ge_3.5A"]["q_score"], em_strata["low_ge_3.5A"]["atom_incl_bb"])


if __name__ == "__main__":
    main()
