#!/usr/bin/env python3
"""
Step 4: Render publication-grade warm-white Nature-style 4-panel summary figure
for the 2024-2026 Human Proteome AlphaFold DB vs. RCSB PDB Structural Census.
"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data"
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

BG = "#FDFCFA"
NAVY = "#1B365D"
TEAL = "#0E7C7B"
CORAL = "#C0392B"
AMBER = "#D97706"
SLATE = "#475569"
LIGHT_GRAY = "#E2E8F0"
DARK_TEXT = "#0F172A"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica Neue", "Arial", "DejaVu Sans"],
    "axes.edgecolor": "#CBD5E1",
    "axes.linewidth": 0.9,
    "xtick.color": SLATE,
    "ytick.color": SLATE,
    "text.color": DARK_TEXT,
})

def main():
    with open(DATA_DIR / "census_summary.json") as f:
        s = json.load(f)
    with open(DATA_DIR / "enriched_results.json") as f:
        all_rows = json.load(f)["results"]
    with open(DATA_DIR / "forensic_dossiers_v2_contact_replacement.json") as f:
        d10 = json.load(f)

    prim = [r for r in all_rows if r.get("is_primary_uniprot_rep_v2") and r.get("rmsd_plddt90") is not None]
    r_glob = np.array([r["rmsd_plddt90"] for r in prim])
    r_dom = np.array([r["max_domain_rmsd_90"] for r in prim if r.get("max_domain_rmsd_90") is not None])

    fig = plt.figure(figsize=(15.5, 10.2), dpi=150, facecolor=BG)
    gs = gridspec.GridSpec(2, 2, hspace=0.38, wspace=0.38, left=0.06, right=0.97, top=0.885, bottom=0.075)

    # Super-title
    fig.text(
        0.065, 0.952,
        "Human Proteome AlphaFold DB vs. 2024-2026 Experimental Structures (<= 2.0 A)",
        fontsize=17, fontweight="bold", color=DARK_TEXT
    )
    fig.text(
        0.065, 0.922,
        "2,093 reference-mapped chains across 835 unique human proteins (800 with pLDDT >= 90 core): "
        "PAE clustering cuts > 3 A disagreements 3.2x (4.00% -> 1.26%); 10/10 rigid-domain cases are quaternary switches",
        fontsize=10.3, color=SLATE
    )

    # ---------------- PANEL A: Global vs PAE-Clustered RMSD CDF / Histogram ----------------
    axA = fig.add_subplot(gs[0, 0], facecolor=BG)
    bins = np.linspace(0, 6.0, 49)
    r_glob_clip = np.clip(r_glob, 0, 5.99)
    r_dom_clip = np.clip(r_dom, 0, 5.99)
    axA.hist(r_glob_clip, bins=bins, density=True, alpha=0.32, color=CORAL, label="Global pLDDT >= 90 (4.00% > 3 A)")
    axA.hist(r_dom_clip, bins=bins, density=True, alpha=0.55, color=TEAL, label="PAE <= 5 A cluster (1.26% > 3 A)")
    axA.axvline(3.0, color=CORAL, linestyle="--", linewidth=1.4)
    axA.axvline(np.median(r_glob), color=NAVY, linestyle=":", linewidth=1.3)
    axA.text(3.08, axA.get_ylim()[1] * 0.72, "3.0 A cutoff\nGlobal: 32/800 (4.00%)\nPAE cluster: 10/796 (1.26%)",
             fontsize=8.6, color=CORAL, fontweight="bold", va="top")
    axA.text(0.65, axA.get_ylim()[1] * 0.90, f"Median: {np.median(r_glob):.3f} A\n(IQR 0.43-0.87 A)",
             fontsize=8.6, color=NAVY, fontweight="bold", va="top")
    axA.set_title("A. C-alpha RMSD Distribution (pLDDT >= 90 Core, 1-per-UniProt)", fontsize=11.5, fontweight="bold", loc="left", pad=8)
    axA.set_xlabel("C-alpha RMSD (A, clipped at 6 A for display)", fontsize=9.5)
    axA.set_ylabel("Density", fontsize=9.5)
    axA.legend(frameon=False, fontsize=8.5, loc="upper right")
    axA.spines["top"].set_visible(False)
    axA.spines["right"].set_visible(False)
    axA.grid(axis="y", color=LIGHT_GRAY, linewidth=0.6)

    # ---------------- PANEL B: Decomposition of All 32 Global > 3 A Disagreements ----------------
    axB = fig.add_subplot(gs[0, 1], facecolor=BG)
    cats = [
        "PAE-expected hinge / tail\nflexibility (dom <= 2 A)",
        "Domain-swapped oligomer /\ncrystal strand exchange",
        "Intermediate / unclustered\nPAE shift (SUPT5H, PAF1)",
        "Pathogenic amyloid fibril\nfold-switch (9WL6 LECT2)",
        "Demonstrated native-\nmonomer AFDB misfold",
    ]
    counts = [20, 9, 2, 1, 0]
    colors = ["#64748B", AMBER, "#94A3B8", CORAL, NAVY]
    y_pos = np.arange(len(cats))[::-1]
    bars = axB.barh(y_pos, counts, height=0.62, color=colors, edgecolor="none")
    for y, c in zip(y_pos, counts):
        pct = 100.0 * c / 32.0
        lbl = f" {c} / 32 ({pct:.1f}%)" if c > 0 else " 0 / 32 (0.0%; upper 95% CI 0.48% of 796)"
        axB.text(c + 0.35, y, lbl, va="center", ha="left", fontsize=8.8, fontweight="bold",
                 color=CORAL if c == 1 else (NAVY if c == 0 else DARK_TEXT))
    axB.set_yticks(y_pos)
    axB.set_yticklabels(cats, fontsize=8.8)
    axB.set_xlim(0, 29.5)
    axB.set_xlabel("Number of Unique Human Proteins (out of 32 global > 3 A hits)", fontsize=9.5)
    axB.set_title("B. Forensic Adjudication of All 32 Global > 3 A Disagreements", fontsize=11.5, fontweight="bold", loc="left", pad=8)
    axB.spines["top"].set_visible(False)
    axB.spines["right"].set_visible(False)
    axB.grid(axis="x", color=LIGHT_GRAY, linewidth=0.6)

    # ---------------- PANEL C: CA-Only Intrachain-to-Interchain Contact Replacement ----------------
    axC = fig.add_subplot(gs[1, 0], facecolor=BG)
    xs = [100.0 * (d["frac_exact_domain_swap_replacement"] or 0.0) for d in d10]
    ys = [d["max_domain_rmsd_90_avg5"] for d in d10]
    lddts = [d["lddt_plddt90"] for d in d10]
    labels = [f"{d['gene']} ({d['pdb_id']})" for d in d10]

    sc = axC.scatter(xs, ys, c=lddts, cmap="viridis", vmin=0.45, vmax=1.0, s=95, edgecolors=DARK_TEXT, linewidth=0.7, zorder=4)
    cbar = fig.colorbar(sc, ax=axC, pad=0.02, fraction=0.045)
    cbar.set_label("lDDT-CA (pLDDT >= 90)", fontsize=8.5)
    cbar.ax.tick_params(labelsize=8)

    # Manual non-overlapping offsets for the 10 points
    offsets = {
        "LECT2": (8, -3),
        "COMMD10": (-92, 6),
        "CRYBB2": (-72, -16),
        "PTK6": (-34, 12),
        "TJP1": (-92, -16),
        "KCMF1": (-88, -6),
        "FN3K": (-94, 14),
        "BCL2L1": (-102, -4),
        "TFG": (-78, -16),
        "ULK2": (-82, -12),
    }
    for d, x, y, lbl in zip(d10, xs, ys, labels):
        dx, dy = offsets.get(d["gene"], (5, 4))
        axC.annotate(
            lbl, (x, y), xytext=(dx, dy), textcoords="offset points",
            fontsize=8.0, fontweight="bold",
            color=CORAL if d["gene"] == "LECT2" else DARK_TEXT,
            arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.6) if abs(dx) > 20 else None
        )

    axC.axvspan(60, 104, color="#FEF3C7", alpha=0.45, zorder=1)
    axC.text(82, 22.8, "9/10 Domain-Swapped /\nStrand-Exchanged Oligomers\n(68-98% exact partner repl.)",
             fontsize=8.2, color="#92400E", ha="center", va="top", fontweight="bold")
    axC.text(14, 18.0, "1/10 Amyloid Fold-Switch\n(0/308 broken contacts replaced,\nlDDT = 0.450)",
             fontsize=8.2, color=CORAL, ha="left", va="top", fontweight="bold")
    axC.set_xlim(-5, 105)
    axC.set_ylim(3.0, 24.5)
    axC.set_xlabel("Broken AFDB Intrachain CA-CA Contacts Replaced by Exact Interchain Partner (%)", fontsize=9.0)
    axC.set_ylabel("PAE-Cluster C-alpha RMSD (A)", fontsize=9.5)
    axC.set_title("C. Exact CA-CA Contact-Replacement Test (All 10 Rigid-Domain Hits)", fontsize=11.5, fontweight="bold", loc="left", pad=8)
    axC.spines["top"].set_visible(False)
    axC.spines["right"].set_visible(False)
    axC.grid(color=LIGHT_GRAY, linewidth=0.6)

    # ---------------- PANEL D: PAE Sensitivity + Curated Family Audit (Null FDR) ----------------
    axD = fig.add_subplot(gs[1, 1], facecolor=BG)
    sens = s["cohort_primary_uniprot"]["pae_clustering_sensitivity"]
    sens_labels = [
        "Global pLDDT >= 90\n(no PAE split)",
        "PAE avg <= 7 A",
        "PAE complete <= 5 A",
        "PAE avg <= 5 A\n(primary)",
        "PAE avg <= 3 A",
    ]
    rates = [
        s["cohort_primary_uniprot"]["rmsd_plddt90_gt3_pct"],
        sens["avg_7A"]["gt3_pct"],
        sens["complete_5A"]["gt3_pct"],
        sens["avg_5A_primary"]["gt3_pct"],
        sens["avg_3A"]["gt3_pct"],
    ]
    lo = [
        s["cohort_primary_uniprot"]["rmsd_plddt90_gt3_pdb_boot95"][0],
        sens["avg_7A"]["pdb_cluster_boot95"][0],
        sens["complete_5A"]["pdb_cluster_boot95"][0],
        sens["avg_5A_primary"]["pdb_cluster_boot95"][0],
        sens["avg_3A"]["pdb_cluster_boot95"][0],
    ]
    hi = [
        s["cohort_primary_uniprot"]["rmsd_plddt90_gt3_pdb_boot95"][1],
        sens["avg_7A"]["pdb_cluster_boot95"][1],
        sens["complete_5A"]["pdb_cluster_boot95"][1],
        sens["avg_5A_primary"]["pdb_cluster_boot95"][1],
        sens["avg_3A"]["pdb_cluster_boot95"][1],
    ]
    yp = np.arange(len(sens_labels))[::-1]
    bar_cols = [CORAL, "#64748B", "#64748B", TEAL, NAVY]
    axD.barh(yp, rates, height=0.55, color=bar_cols, alpha=0.88)
    xerr = [np.array(rates) - np.array(lo), np.array(hi) - np.array(rates)]
    axD.errorbar(rates, yp, xerr=xerr, fmt="none", ecolor=DARK_TEXT, elinewidth=1.2, capsize=3.5, zorder=5)
    for y, r_val, h_val in zip(yp, rates, hi):
        axD.text(h_val + 0.14, y, f"{r_val:.2f}%", va="center", ha="left", fontsize=9.0, fontweight="bold")
    axD.set_yticks(yp)
    axD.set_yticklabels(sens_labels, fontsize=8.8)
    axD.set_xlim(0, 6.8)
    axD.set_xlabel("Proteins with C-alpha RMSD > 3.0 A (%, PDB-clustered bootstrap 95% CI)", fontsize=9.0)
    axD.set_title("D. Clustering Sensitivity & Family Null Result (All 12 Families FDR q >= 0.70)", fontsize=11.5, fontweight="bold", loc="left", pad=8)
    axD.text(
        0.97, 0.08,
        "Calendar split (2025-08-01):\n"
        "  Deposit <= vs >: 3.86% vs 4.30% (p = 0.85)\n"
        "  Release <= vs >: 4.84% vs 3.52% (p = 0.35)\n"
        "Curated family enrichment (12 families):\n"
        "  No family significant (min BH-FDR q = 0.70)",
        transform=axD.transAxes, ha="right", va="bottom", fontsize=8.1,
        bbox=dict(boxstyle="round,pad=0.45", facecolor="#F8FAFC", edgecolor="#CBD5E1", lw=0.8)
    )
    axD.spines["top"].set_visible(False)
    axD.spines["right"].set_visible(False)
    axD.grid(axis="x", color=LIGHT_GRAY, linewidth=0.6)

    # Subtle bottom-right @rpinho_sci watermark + provenance footer
    fig.text(
        0.065, 0.015,
        "Source: RCSB PDB (2024-2026, <= 2.0 A, Homo sapiens) paired via mmCIF _struct_ref_seq to AlphaFold DB v6 (AlphaFold Monomer v2.0). Cross-lab audited.",
        fontsize=8.0, color="#64748B"
    )
    fig.text(
        0.965, 0.015,
        "@rpinho_sci",
        fontsize=9.5, fontweight="bold", color="#64748B", alpha=0.85, ha="right"
    )

    raw_png = FIG_DIR / "human_afdb_vs_pdb_audit_v1_raw.png"
    fig.savefig(raw_png, dpi=150, facecolor=BG)
    plt.close(fig)
    print("Saved raw PNG:", raw_png, raw_png.stat().st_size, "bytes")

if __name__ == "__main__":
    main()
