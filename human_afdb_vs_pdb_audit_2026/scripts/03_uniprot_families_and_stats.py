#!/usr/bin/env python3
"""
Step 3 (v2 - Court-Revised):
Compute all census statistics on the reference-mapped v2 dataset with:
  - 100% unique-UniProt primary promotion (zero silent drops)
  - Exact endpoint-specific denominators
  - PDB-clustered bootstrap 95% CIs (B=2000) + Wilson 95% CIs
  - PAE clustering sensitivity (avg 3/5/7 A + complete 5 A)
  - Curated Pfam/InterPro/SIMILARITY family assignments + BH-FDR q-values
  - AFDB v6 modelCreatedDate breakdown (2025-08-01 vs 2022-06-01) and descriptive
    calendar sensitivity analyses (deposit date and initial release date)
"""
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import fisher_exact, mannwhitneyu, wilcoxon

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data"

def wilson_ci(k, n, z=1.959963984540054):
    if n == 0:
        return (0.0, 0.0)
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return (max(0.0, center - half), min(1.0, center + half))

def pdb_cluster_bootstrap_ci(rows, event_fn, n_boot=2000, seed=42):
    """Nonparametric bootstrap resampling entire PDB entry clusters."""
    by_pdb = defaultdict(list)
    for r in rows:
        by_pdb[r["pdb_id"]].append(1 if event_fn(r) else 0)
    keys = sorted(by_pdb.keys())
    counts = np.array([len(by_pdb[k]) for k in keys], dtype=np.int64)
    events = np.array([sum(by_pdb[k]) for k in keys], dtype=np.int64)
    m = len(keys)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, m, size=(n_boot, m))
    tot_c = counts[idx].sum(axis=1)
    tot_e = events[idx].sum(axis=1)
    rates = 100.0 * tot_e / np.maximum(tot_c, 1)
    lo, hi = np.percentile(rates, [2.5, 97.5])
    return [round(float(lo), 2), round(float(hi), 2)]

def uniprot_cluster_bootstrap_ci(rows, event_fn, n_boot=2000, seed=42):
    """Nonparametric bootstrap resampling entire UniProt protein clusters."""
    by_u = defaultdict(list)
    for r in rows:
        by_u[r["uniprot"]].append(1 if event_fn(r) else 0)
    keys = sorted(by_u.keys())
    counts = np.array([len(by_u[k]) for k in keys], dtype=np.int64)
    events = np.array([sum(by_u[k]) for k in keys], dtype=np.int64)
    m = len(keys)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, m, size=(n_boot, m))
    tot_c = counts[idx].sum(axis=1)
    tot_e = events[idx].sum(axis=1)
    rates = 100.0 * tot_e / np.maximum(tot_c, 1)
    lo, hi = np.percentile(rates, [2.5, 97.5])
    return [round(float(lo), 2), round(float(hi), 2)]
def assign_curated_family(ann):
    """
    Curated structural/functional family assignment using Pfam IDs, UniProt
    SIMILARITY family statements, and strict UniProt keywords (fixing prior
    substring misclassifications of FN3K, PGK1, CDK2AP1, CRYBB2, TJP1, BRD1, TFG).
    """
    fams = " ".join(ann.get("families") or []).lower()
    pfams = {p.split(":")[0] for p in (ann.get("pfams") or [])}
    kws = set(ann.get("keywords") or [])

    if "protein kinase superfamily" in fams or bool(pfams & {"PF00069", "PF07714", "PF00454"}):
        return "Protein kinases"
    if "g-protein coupled receptor" in fams or "G-protein coupled receptor" in kws:
        return "GPCRs"
    if "peptidase" in fams or "Protease" in kws:
        return "Proteases / peptidases"
    if "nuclear hormone receptor" in fams:
        return "Nuclear receptors"
    if "immunoglobulin" in fams or "mhc class" in fams or "Immunoglobulin domain" in kws:
        return "Ig / MHC / immune receptors"
    if "Transmembrane" in kws or "Ion channel" in kws:
        return "Transmembrane / channels"
    if "Transcription" in kws or "DNA-binding" in kws or "RNA-binding" in kws:
        return "Nucleic-acid / transcription regulators"
    if "Chaperone" in kws:
        return "Chaperones / HSPs"
    if "Oxidoreductase" in kws:
        return "Oxidoreductases"
    if "Transferase" in kws:
        return "Other transferases"
    if "Hydrolase" in kws:
        return "Other hydrolases"
    if bool(pfams & {"PF00400", "PF00023", "PF12796", "PF00515", "PF00514", "PF13855", "PF00560", "PF02985"}):
        return "Solenoid / repeat proteins (WD/ANK/LRR/TPR/ARM)"
    return "Other human proteins"

def bh_fdr(pvals):
    m = len(pvals)
    if m == 0:
        return []
    order = np.argsort(pvals)
    q = np.empty(m, dtype=float)
    prev = 1.0
    for rank_rev, idx in enumerate(order[::-1]):
        rank = m - rank_rev
        val = min(prev, pvals[idx] * m / rank)
        q[idx] = val
        prev = val
    return q.tolist()

def classify_disagreement(r):
    rmsd90 = r.get("rmsd_plddt90")
    if rmsd90 is None or rmsd90 <= 3.0:
        return "concordant"
    max_dom90 = r.get("max_domain_rmsd_90")
    if max_dom90 is not None and max_dom90 <= 2.0:
        return "pae_expected_interdomain_or_tail_flexibility"
    if max_dom90 is not None and max_dom90 > 3.0:
        return "pae_cluster_disagreement_gt3A"
    return "intermediate_or_fragmented_pae_shift"

def summarize_cohort(rows, label):
    n = len(rows)
    r70 = np.array([r["rmsd_plddt70"] for r in rows])
    tm70 = np.array([r["tm_plddt70"] for r in rows])
    lddt70 = np.array([r["lddt_plddt70"] for r in rows if r["lddt_plddt70"] is not None])

    rows90 = [r for r in rows if r.get("rmsd_plddt90") is not None]
    n90 = len(rows90)
    r90 = np.array([r["rmsd_plddt90"] for r in rows90])
    tm90 = np.array([r["tm_plddt90"] for r in rows90])
    lddt90 = np.array([r["lddt_plddt90"] for r in rows90 if r["lddt_plddt90"] is not None])

    gt3_70 = int(np.sum(r70 > 3.0))
    gt3_90 = int(np.sum(r90 > 3.0))
    gt5_90 = int(np.sum(r90 > 5.0))

    # PAE clustering sensitivity across 4 definitions (endpoint-specific denominators)
    pae_sens = {}
    for key, col in [
        ("avg_5A_primary", "max_domain_rmsd_90"),
        ("avg_3A", "max_domain_rmsd_90_avg3"),
        ("avg_7A", "max_domain_rmsd_90_avg7"),
        ("complete_5A", "max_domain_rmsd_90_comp5"),
    ]:
        sub = [r for r in rows90 if r.get(col) is not None]
        k = sum(1 for r in sub if r[col] > 3.0)
        ci_w = wilson_ci(k, len(sub))
        ci_b = pdb_cluster_bootstrap_ci(sub, lambda r, c=col: r[c] > 3.0)
        ci_u = uniprot_cluster_bootstrap_ci(sub, lambda r, c=col: r[c] > 3.0)
        pae_sens[key] = {
            "n_evaluable": len(sub),
            "gt3_count": k,
            "gt3_pct": round(100.0 * k / len(sub), 2) if sub else None,
            "wilson95": [round(100.0 * ci_w[0], 2), round(100.0 * ci_w[1], 2)],
            "pdb_cluster_boot95": ci_b,
            "uniprot_cluster_boot95": ci_u,
        }

    ci_g_w = wilson_ci(gt3_90, n90)
    ci_g_b = pdb_cluster_bootstrap_ci(rows90, lambda r: r["rmsd_plddt90"] > 3.0)
    ci_g_u = uniprot_cluster_bootstrap_ci(rows90, lambda r: r["rmsd_plddt90"] > 3.0)
    cats = Counter(r["disagreement_class"] for r in rows90)

    return {
        "label": label,
        "n_total": n,
        "n_with_plddt90_core": n90,
        "median_rmsd_plddt70": round(float(np.median(r70)), 3),
        "iqr_rmsd_plddt70": [round(float(np.percentile(r70, 25)), 3), round(float(np.percentile(r70, 75)), 3)],
        "median_tm_plddt70": round(float(np.median(tm70)), 4),
        "median_lddt_plddt70": round(float(np.median(lddt70)), 4),
        "rmsd_plddt70_gt3_count": gt3_70,
        "rmsd_plddt70_gt3_pct": round(100.0 * gt3_70 / n, 2),
        "median_rmsd_plddt90": round(float(np.median(r90)), 3),
        "iqr_rmsd_plddt90": [round(float(np.percentile(r90, 25)), 3), round(float(np.percentile(r90, 75)), 3)],
        "median_tm_plddt90": round(float(np.median(tm90)), 4),
        "median_lddt_plddt90": round(float(np.median(lddt90)), 4),
        "rmsd_plddt90_gt3_count": gt3_90,
        "rmsd_plddt90_gt3_pct": round(100.0 * gt3_90 / n90, 2),
        "rmsd_plddt90_gt3_wilson95": [round(100.0 * ci_g_w[0], 2), round(100.0 * ci_g_w[1], 2)],
        "rmsd_plddt90_gt3_pdb_boot95": ci_g_b,
        "rmsd_plddt90_gt3_uniprot_boot95": ci_g_u,
        "rmsd_plddt90_gt5_count": gt5_90,
        "rmsd_plddt90_gt5_pct": round(100.0 * gt5_90 / n90, 2),
        "pae_clustering_sensitivity": pae_sens,
        "disagreement_breakdown_plddt90": dict(cats),
    }

def main():
    with open(DATA_DIR / "alignment_results.json") as f:
        al = json.load(f)
    rows = al["results"]
    with open(DATA_DIR / "uniprot_annotations_cache.json") as f:
        anns = json.load(f)

    # Promote best valid passing chain as primary 1-per-UniProt for ALL unique passing UniProts
    by_u = defaultdict(list)
    for r in rows:
        by_u[r["uniprot"]].append(r)

    promoted_fallbacks = 0
    for u, grp in by_u.items():
        grp.sort(key=lambda r: (round(r["resolution"], 3), -r["n_exact_aligned"], r["mutation_count"], r["pdb_id"]))
        had_orig_primary = any(r.get("is_primary_uniprot_rep") for r in grp)
        if not had_orig_primary:
            promoted_fallbacks += 1
        for i, r in enumerate(grp):
            r["is_primary_uniprot_rep_v2"] = (i == 0)

    for r in rows:
        ann = anns.get(r["uniprot"], {})
        r["uniprot_gene"] = ann.get("gene") or r.get("afdb_gene")
        r["uniprot_protein_name"] = ann.get("protein_name") or r.get("afdb_uniprot_desc")
        r["uniprot_families"] = ann.get("families") or []
        r["uniprot_keywords"] = ann.get("keywords") or []
        r["broad_family"] = assign_curated_family(ann)
        r["disagreement_class"] = classify_disagreement(r)

    primary = [r for r in rows if r["is_primary_uniprot_rep_v2"]]
    sum_all = summarize_cohort(rows, "All 2024-2026 matched human <=2.0A chains (v2 ref-mapped)")
    sum_primary = summarize_cohort(primary, "Non-redundant 1-per-UniProt human proteins (v2 ref-mapped)")

    # AFDB model creation date provenance
    afdb_dates_all = dict(Counter(r.get("afdb_model_created_date") for r in rows))
    afdb_dates_prim = dict(Counter(r.get("afdb_model_created_date") for r in primary))

    # Descriptive calendar sensitivity splits (deposit_date and release_date vs 2025-08-01)
    prim90 = [r for r in primary if r.get("rmsd_plddt90") is not None]
    calendar_checks = {}
    for date_col in ("deposit_date", "release_date"):
        early = [r for r in prim90 if r[date_col] <= "2025-08-01"]
        late = [r for r in prim90 if r[date_col] > "2025-08-01"]
        ke = sum(1 for r in early if r["rmsd_plddt90"] > 3.0)
        kl = sum(1 for r in late if r["rmsd_plddt90"] > 3.0)
        or_v, p_v = fisher_exact([[kl, len(late) - kl], [ke, len(early) - ke]])
        _, mw_p = mannwhitneyu([r["rmsd_plddt90"] for r in late], [r["rmsd_plddt90"] for r in early])
        calendar_checks[date_col] = {
            "le_2025_08_01_n": len(early), "le_gt3": ke, "le_gt3_pct": round(100.0 * ke / len(early), 2),
            "gt_2025_08_01_n": len(late), "gt_gt3": kl, "gt_gt3_pct": round(100.0 * kl / len(late), 2),
            "fisher_or": round(float(or_v), 3), "fisher_p": round(float(p_v), 4), "mannwhitney_p": round(float(mw_p), 4),
        }

    # Family enrichment on BOTH global (>3A) and PAE-cluster (>3A) with exact denominators
    fam_groups = defaultdict(list)
    for r in prim90:
        fam_groups[r["broad_family"]].append(r)

    tot_n = len(prim90)
    tot_g = sum(1 for r in prim90 if r["rmsd_plddt90"] > 3.0)
    prim_dom = [r for r in prim90 if r.get("max_domain_rmsd_90") is not None]
    tot_dn = len(prim_dom)
    tot_d = sum(1 for r in prim_dom if r["max_domain_rmsd_90"] > 3.0)

    fam_rows = []
    pvals_g = []
    pvals_d = []
    for fam, grp in sorted(fam_groups.items(), key=lambda x: -len(x[1])):
        fn = len(grp)
        fg = sum(1 for r in grp if r["rmsd_plddt90"] > 3.0)
        grp_d = [r for r in grp if r.get("max_domain_rmsd_90") is not None]
        fdn = len(grp_d)
        fd = sum(1 for r in grp_d if r["max_domain_rmsd_90"] > 3.0)

        or_g, pg = fisher_exact([[fg, fn - fg], [tot_g - fg, (tot_n - fn) - (tot_g - fg)]])
        or_d, pd = fisher_exact([[fd, fdn - fd], [tot_d - fd, (tot_dn - fdn) - (tot_d - fd)]]) if fdn > 0 else (None, 1.0)
        pvals_g.append(pg)
        pvals_d.append(pd)
        ci_g = wilson_ci(fg, fn)
        fam_rows.append({
            "family": fam,
            "n_proteins": fn,
            "n_dom_evaluable": fdn,
            "global_gt3_count": fg,
            "global_gt3_pct": round(100.0 * fg / fn, 2),
            "wilson95": [round(100.0 * ci_g[0], 2), round(100.0 * ci_g[1], 2)],
            "rigid_dom_gt3_count": fd,
            "rigid_dom_gt3_pct": round(100.0 * fd / fdn, 2) if fdn else 0.0,
            "median_rmsd90": round(float(np.median([r["rmsd_plddt90"] for r in grp])), 3),
            "global_or": round(float(or_g), 2) if math.isfinite(or_g) else None,
            "global_fisher_p": round(float(pg), 5),
            "dom_fisher_p": round(float(pd), 5),
        })
    qg = bh_fdr(pvals_g)
    qd = bh_fdr(pvals_d)
    for fr, q1, q2 in zip(fam_rows, qg, qd):
        fr["global_fdr_q"] = round(q1, 5)
        fr["dom_fdr_q"] = round(q2, 5)
    fam_rows.sort(key=lambda x: -x["global_gt3_pct"])

    # Context stratification with EXACT endpoint-specific denominators
    context_stats = {}
    for cname, pred in [
        ("apo_monomer", lambda r: not r["has_drug_or_cofactor_ligand"] and not r["is_complex"]),
        ("ligand_monomer", lambda r: r["has_drug_or_cofactor_ligand"] and not r["is_complex"]),
        ("oligomer_or_complex", lambda r: r["is_complex"]),
        ("xray", lambda r: r["method"] == "X-ray"),
        ("cryo_em", lambda r: r["method"] == "EM"),
    ]:
        sub_g = [r for r in prim90 if pred(r)]
        sub_d = [r for r in sub_g if r.get("max_domain_rmsd_90") is not None]
        kg = sum(1 for r in sub_g if r["rmsd_plddt90"] > 3.0)
        kd = sum(1 for r in sub_d if r["max_domain_rmsd_90"] > 3.0)
        cig = wilson_ci(kg, len(sub_g))
        cid = wilson_ci(kd, len(sub_d))
        context_stats[cname] = {
            "n_global": len(sub_g),
            "median_rmsd90": round(float(np.median([r["rmsd_plddt90"] for r in sub_g])), 3),
            "global_gt3_count": kg,
            "global_gt3_pct": round(100.0 * kg / len(sub_g), 2),
            "global_gt3_ci95": [round(100.0 * cig[0], 2), round(100.0 * cig[1], 2)],
            "n_dom_evaluable": len(sub_d),
            "rigid_dom_gt3_count": kd,
            "rigid_dom_gt3_pct": round(100.0 * kd / len(sub_d), 2),
            "rigid_dom_gt3_ci95": [round(100.0 * cid[0], 2), round(100.0 * cid[1], 2)],
        }

    # Paired within-protein apo vs holo
    paired_diffs = []
    for u, grp in by_u.items():
        g90 = [r for r in grp if r.get("rmsd_plddt90") is not None]
        apos = [r for r in g90 if not r["has_drug_or_cofactor_ligand"] and not r["is_complex"]]
        holos = [r for r in g90 if r["has_drug_or_cofactor_ligand"] or r["is_complex"]]
        if apos and holos:
            a_best = min(apos, key=lambda x: x["resolution"])
            h_best = min(holos, key=lambda x: x["resolution"])
            paired_diffs.append({
                "uniprot": u, "gene": a_best.get("uniprot_gene"),
                "apo_pdb": a_best["pdb_id"], "holo_pdb": h_best["pdb_id"],
                "apo_rmsd90": round(a_best["rmsd_plddt90"], 3),
                "holo_rmsd90": round(h_best["rmsd_plddt90"], 3),
                "delta_holo_minus_apo": round(h_best["rmsd_plddt90"] - a_best["rmsd_plddt90"], 3),
            })
    diffs_arr = np.array([d["delta_holo_minus_apo"] for d in paired_diffs])
    _, w_p = wilcoxon(diffs_arr) if len(diffs_arr) > 0 and np.any(diffs_arr != 0) else (None, None)
    paired_summary = {
        "n_paired_proteins": len(paired_diffs),
        "median_apo_rmsd90": round(float(np.median([d["apo_rmsd90"] for d in paired_diffs])), 3),
        "median_holo_rmsd90": round(float(np.median([d["holo_rmsd90"] for d in paired_diffs])), 3),
        "median_delta": round(float(np.median(diffs_arr)), 3),
        "wilcoxon_p": round(float(w_p), 5) if w_p is not None else None,
        "top_switches": sorted(paired_diffs, key=lambda x: -abs(x["delta_holo_minus_apo"]))[:8],
    }

    rigid_flagged = [r for r in prim90 if r.get("max_domain_rmsd_90") is not None and r["max_domain_rmsd_90"] > 3.0]
    rigid_flagged.sort(key=lambda x: -x["max_domain_rmsd_90"])

    summary_out = {
        "version": "v2_ref_seq_mapped_court_revised",
        "promoted_primary_fallbacks": promoted_fallbacks,
        "afdb_model_created_dates_all": afdb_dates_all,
        "afdb_model_created_dates_primary": afdb_dates_prim,
        "cohort_primary_uniprot": sum_primary,
        "cohort_all_chains": sum_all,
        "descriptive_calendar_sensitivity": calendar_checks,
        "context_stratification_primary": context_stats,
        "family_enrichment_primary": fam_rows,
        "paired_apo_vs_holo": paired_summary,
        "n_rigid_domain_flagged_primary": len(rigid_flagged),
    }

    with open(DATA_DIR / "census_summary.json", "w") as f:
        json.dump(summary_out, f, indent=2)
    with open(DATA_DIR / "enriched_results.json", "w") as f:
        json.dump({"results": rows}, f, indent=2)
    with open(DATA_DIR / "top_flagged_for_court.json", "w") as f:
        json.dump({"rigid_domain_flagged_all_primary": rigid_flagged}, f, indent=2)

    print("=== V2 PRIMARY (1-per-UniProt) ===")
    print(json.dumps(sum_primary, indent=2))
    print("\n=== V2 ALL CHAINS ===")
    print(json.dumps(sum_all, indent=2))
    print("\n=== V2 AFDB DATES & CALENDAR SENSITIVITY ===")
    print("Dates (all):", afdb_dates_all, "Dates (primary):", afdb_dates_prim)
    print(json.dumps(calendar_checks, indent=2))
    print(f"\n=== V2 RIGID-DOMAIN (avg 5A) FLAGGED CASES (n={len(rigid_flagged)}) ===")
    for r in rigid_flagged:
        print(f"  {r['pdb_id']} | {r['uniprot']} ({r.get('uniprot_gene')}) | res={r['resolution']}A {r['method']} | "
              f"RMSD90={r['rmsd_plddt90']:.3f}A avg5={r['max_domain_rmsd_90']:.3f}A avg3={r['max_domain_rmsd_90_avg3']} comp5={r['max_domain_rmsd_90_comp5']} | "
              f"lDDT90={r['lddt_plddt90']:.4f} | span={r['af_res_span']} n90={r['n_plddt90']} | oligo={r['oligomeric_details']}")
    print("\n=== V2 FAMILY ENRICHMENT (min q_global =", min(x["global_fdr_q"] for x in fam_rows), ", min q_dom =", min(x["dom_fdr_q"] for x in fam_rows), ") ===")
    for fr in fam_rows:
        print(f"  {fr['family']:48s} n={fr['n_proteins']:3d} | g>3A={fr['global_gt3_count']:2d} ({fr['global_gt3_pct']:5.1f}%, q={fr['global_fdr_q']:.3f}) | d>3A={fr['rigid_dom_gt3_count']:2d} ({fr['rigid_dom_gt3_pct']:4.1f}%, q={fr['dom_fdr_q']:.3f})")

if __name__ == "__main__":
    main()
