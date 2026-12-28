#!/usr/bin/env python3
"""
Step 6: Render a publication-grade warm-white Nature-style multi-panel summary
figure for the 2022-2026 Large-Scale OA Biomedical RCT Statistical Forensics
Census (N = 4,612), then quantize to lossless 256-color indexed PNG (pal256)
and verify the lossless byte-size gate (< 50% of sips Q85 JPEG).
"""

import json
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data"
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def main():
    d = json.loads((DATA_DIR / "consensus_verified_findings.json").read_text(encoding="utf-8"))

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "axes.edgecolor": "#CBD5E1",
        "axes.linewidth": 0.9,
        "figure.facecolor": "#FAF9F6",
        "axes.facecolor": "#FAF9F6",
    })

    fig = plt.figure(figsize=(16.2, 9.2), dpi=200)

    # Grid layout: Top-Left (Panel A), Bottom-Left (Panel B1 Tier + Panel B2 Year), Right (Panel C Specialties)
    gs_a = fig.add_gridspec(1, 1, left=0.175, right=0.535, top=0.815, bottom=0.505)
    gs_b1 = fig.add_gridspec(1, 1, left=0.175, right=0.355, top=0.395, bottom=0.115)
    gs_b2 = fig.add_gridspec(1, 1, left=0.405, right=0.555, top=0.395, bottom=0.115)
    gs_c = fig.add_gridspec(1, 1, left=0.735, right=0.965, top=0.815, bottom=0.115)

    # Global Header
    fig.text(
        0.025, 0.942,
        "2022-2026 Open-Access Biomedical RCT Statistical Forensics Census (N = 4,612)",
        fontsize=16.0, fontweight="bold", color="#0F172A",
    )
    fig.text(
        0.025, 0.900,
        "Deterministic 4-check mathematical & ClinicalTrials.gov v2 audit of 4,612 PMC JATS XML RCTs (from 23,105 population), blindly refereed by Opus 5.6 + GPT-6.3 Astra",
        fontsize=10.0, color="#475569",
    )

    # ================= PANEL A: Prevalence by Forensic Check =================
    ax_a = fig.add_subplot(gs_a[0, 0])
    prev = d["prevalence"]
    irr = d["inter_rater_reliability"]

    check_rows = [
        ("Any Unanimous\nDiscrepancy (Overall)", prev["overall_any_check"], "#0F172A"),
        ("Check 2: Fraction / %\nTable Impossibility", prev["check_2"], "#B91C1C"),
        ("Check 4: Primary-Outcome\nSwitch (n=1,603 eval.)", prev["check_4_of_evaluable"], "#D97706"),
        ("Check 1: Estimate Outside\n95% CI / Inverted CI", prev["check_1"], "#2563EB"),
        ("Check 3: Recalculated\np-Value Flip (2-Sample)", prev["check_3"], "#7C3AED"),
    ]
    y_a = np.arange(len(check_rows))[::-1]
    vals_a = [r[1]["pct"] for r in check_rows]
    lo_a = [max(0.0, r[1]["pct"] - r[1]["boot_ci_lo"]) for r in check_rows]
    hi_a = [max(0.0, r[1]["boot_ci_hi"] - r[1]["pct"]) for r in check_rows]
    cols_a = [r[2] for r in check_rows]

    bars_a = ax_a.barh(y_a, vals_a, height=0.58, color=cols_a, alpha=0.90, edgecolor="none")
    ax_a.errorbar(vals_a, y_a, xerr=[lo_a, hi_a], fmt="none", ecolor="#1E293B", elinewidth=1.4, capsize=3.5)

    ax_a.set_yticks(y_a)
    ax_a.set_yticklabels([r[0] for r in check_rows], fontsize=8.8, color="#1E293B")
    ax_a.set_xlim(0, 2.75)
    ax_a.set_xlabel("Unanimous 2/2 Verified Prevalence (%, 10,000-Resample Bootstrap 95% CI)", fontsize=8.8, color="#334155")
    ax_a.set_title("A. Unanimous Bulletproof Prevalence Across All 4 Forensic Checks", fontsize=11.0, fontweight="bold", color="#0F172A", loc="left", pad=10)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.grid(axis="x", linestyle="--", alpha=0.35, color="#94A3B8")
    ax_a.set_axisbelow(True)

    for yi, (_, stat, _) in zip(y_a, check_rows):
        x_txt = stat["boot_ci_hi"] + 0.06
        ax_a.text(
            x_txt, yi,
            f"{stat['pct']:.2f}%  ({stat['k']}/{stat['n']:,})",
            va="center", ha="left", fontsize=8.8, fontweight="bold", color="#0F172A",
        )

    # Cross-Lab IRR Callout inside Panel A bottom-right
    ov = irr["overall_all_4_checks"]
    irr_txt = (
        f"Cross-Lab Blue/Red Court (277 flags)\n"
        f"Exact agree: {ov['exact_agreement_pct']:.1f}% | κ = {ov['cohens_kappa']:.3f}\n"
        f"Rejected as benign/nuance: {ov['unanimous_reject']}/277 (66.4%)\n"
        f"Excluded 1/2 splits: {ov['opus_only'] + ov['gpt_only']} | Unanimous: {ov['unanimous_confirm']}"
    )
    ax_a.text(
        0.98, 0.04, irr_txt,
        transform=ax_a.transAxes, fontsize=7.6, color="#1E293B",
        va="bottom", ha="right",
        bbox=dict(boxstyle="round,pad=0.45", facecolor="#F1F5F9", edgecolor="#CBD5E1", lw=0.85),
    )

    # ================= PANEL B1: Prevalence by Journal Tier =================
    ax_b1 = fig.add_subplot(gs_b1[0, 0])
    tier_order = [
        ("Tier 1: Top General Medical", "Tier 1\nTop General\n(n=66)"),
        ("Tier 2: High-Impact Specialty", "Tier 2\nHigh-Impact\n(n=574)"),
        ("Tier 3: Peer-Reviewed Specialty", "Tier 3\nSpecialty\n(n=2,661)"),
        ("Tier 4: Broad / Mega-OA", "Tier 4\nBroad/Mega\n(n=1,311)"),
    ]
    y_t = np.arange(len(tier_order))[::-1]
    t_vals = [d["by_journal_tier"][k]["any_check"]["pct"] for k, _ in tier_order]
    t_lo = [max(0.0, d["by_journal_tier"][k]["any_check"]["pct"] - d["by_journal_tier"][k]["any_check"]["boot_ci_lo"]) for k, _ in tier_order]
    t_hi = [max(0.0, d["by_journal_tier"][k]["any_check"]["boot_ci_hi"] - d["by_journal_tier"][k]["any_check"]["pct"]) for k, _ in tier_order]
    t_cols = ["#1D4ED8", "#3B82F6", "#64748B", "#94A3B8"]

    ax_b1.barh(y_t, t_vals, height=0.55, color=t_cols, alpha=0.90)
    ax_b1.errorbar(t_vals, y_t, xerr=[t_lo, t_hi], fmt="none", ecolor="#0F172A", elinewidth=1.2, capsize=3.0)
    ax_b1.axvline(prev["overall_any_check"]["pct"], color="#B91C1C", linestyle=":", linewidth=1.2, alpha=0.8)
    ax_b1.set_yticks(y_t)
    ax_b1.set_yticklabels([lbl for _, lbl in tier_order], fontsize=8.0, color="#1E293B")
    ax_b1.set_xlim(0, 9.2)
    ax_b1.set_xlabel("Prevalence (%)", fontsize=8.5, color="#334155")
    p_tier = d["homogeneity_tests"]["journal_tier_p"]
    ax_b1.set_title(f"B. By Journal Tier (χ² p = {p_tier:.2f})", fontsize=10.5, fontweight="bold", color="#0F172A", loc="left", pad=8)
    ax_b1.spines["top"].set_visible(False)
    ax_b1.spines["right"].set_visible(False)
    ax_b1.grid(axis="x", linestyle="--", alpha=0.35, color="#94A3B8")
    ax_b1.set_axisbelow(True)

    for yi, (k, _) in zip(y_t, tier_order):
        st = d["by_journal_tier"][k]["any_check"]
        ax_b1.text(st["boot_ci_hi"] + 0.18, yi, f"{st['pct']:.2f}% ({st['k']})", va="center", ha="left", fontsize=8.0, fontweight="bold", color="#0F172A")

    # ================= PANEL B2: Prevalence by Publication Year =================
    ax_b2 = fig.add_subplot(gs_b2[0, 0])
    years = sorted(d["by_year"].keys())
    x_y = np.arange(len(years))
    y_vals = [d["by_year"][yr]["any_check"]["pct"] for yr in years]
    y_lo = [max(0.0, d["by_year"][yr]["any_check"]["pct"] - d["by_year"][yr]["any_check"]["boot_ci_lo"]) for yr in years]
    y_hi = [max(0.0, d["by_year"][yr]["any_check"]["boot_ci_hi"] - d["by_year"][yr]["any_check"]["pct"]) for yr in years]

    ax_b2.bar(x_y, y_vals, width=0.58, color="#334155", alpha=0.88)
    ax_b2.errorbar(x_y, y_vals, yerr=[y_lo, y_hi], fmt="none", ecolor="#0F172A", elinewidth=1.2, capsize=3.0)
    ax_b2.axhline(prev["overall_any_check"]["pct"], color="#B91C1C", linestyle=":", linewidth=1.2, alpha=0.8)
    ax_b2.set_xticks(x_y)
    ax_b2.set_xticklabels([f"{yr}\n({d['by_year'][yr]['any_check']['n']})" for yr in years], fontsize=7.8, color="#1E293B")
    ax_b2.set_ylim(0, 3.6)
    ax_b2.set_ylabel("Prevalence (%)", fontsize=8.5, color="#334155")
    p_yr = d["homogeneity_tests"]["year_p"]
    ax_b2.set_title(f"C. By Year (χ² p = {p_yr:.2f})", fontsize=10.5, fontweight="bold", color="#0F172A", loc="left", pad=8)
    ax_b2.spines["top"].set_visible(False)
    ax_b2.spines["right"].set_visible(False)
    ax_b2.grid(axis="y", linestyle="--", alpha=0.35, color="#94A3B8")
    ax_b2.set_axisbelow(True)

    for xi, yr in zip(x_y, years):
        st = d["by_year"][yr]["any_check"]
        ax_b2.text(xi, st["boot_ci_hi"] + 0.12, f"{st['pct']:.2f}%", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#0F172A")

    # ================= PANEL C: Prevalence by Clinical Specialty =================
    ax_c = fig.add_subplot(gs_c[0, 0])
    specs = sorted(
        d["by_specialty"].items(),
        key=lambda kv: (kv[1]["any_check"]["pct"], kv[1]["any_check"]["k"]),
        reverse=True,
    )
    y_s = np.arange(len(specs))[::-1]
    s_vals = [v["any_check"]["pct"] for _, v in specs]
    s_lo = [max(0.0, v["any_check"]["pct"] - v["any_check"]["boot_ci_lo"]) for _, v in specs]
    s_hi = [max(0.0, v["any_check"]["boot_ci_hi"] - v["any_check"]["pct"]) for _, v in specs]
    s_cols = ["#B91C1C" if v >= 2.0 else "#334155" for v in s_vals]

    ax_c.barh(y_s, s_vals, height=0.62, color=s_cols, alpha=0.88)
    ax_c.errorbar(s_vals, y_s, xerr=[s_lo, s_hi], fmt="none", ecolor="#0F172A", elinewidth=1.15, capsize=2.8)
    ax_c.axvline(prev["overall_any_check"]["pct"], color="#B91C1C", linestyle=":", linewidth=1.2, alpha=0.8)
    ax_c.set_yticks(y_s)
    ax_c.set_yticklabels([k for k, _ in specs], fontsize=8.4, color="#1E293B")
    ax_c.set_xlim(0, 6.4)
    ax_c.set_xlabel("Unanimous Discrepancy Prevalence (%, Bootstrap 95% CI)", fontsize=8.6, color="#334155")
    ax_c.set_title("D. Prevalence Across 12 Clinical Specialties", fontsize=11.0, fontweight="bold", color="#0F172A", loc="left", pad=10)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    ax_c.grid(axis="x", linestyle="--", alpha=0.35, color="#94A3B8")
    ax_c.set_axisbelow(True)

    for yi, (_, v) in zip(y_s, specs):
        st = v["any_check"]
        ax_c.text(
            st["boot_ci_hi"] + 0.10, yi,
            f"{st['pct']:.2f}% ({st['k']}/{st['n']})",
            va="center", ha="left", fontsize=8.0, fontweight="bold", color="#0F172A",
        )

    # Footer & Subtle @rpinho_sci Watermark (bottom-right)
    fig.text(
        0.025, 0.022,
        "Sources: Europe PMC OA JATS XML + ClinicalTrials.gov v2 (2022-2026; fixed-seed N = 4,612 strictly new RCTs, 0 overlap with prior N = 293 pilot). Objective discrepancies only; no allegation of misconduct.",
        fontsize=7.8, color="#64748B",
    )
    fig.text(
        0.975, 0.022,
        "@rpinho_sci",
        fontsize=9.5, fontweight="bold", color="#64748B", alpha=0.75, ha="right",
    )

    raw_png = FIG_DIR / "rct_forensics_census_summary_raw.png"
    final_png = FIG_DIR / "rct_forensics_census_summary_v1.png"
    pal_png = FIG_DIR / "_palette.png"
    jpg_cmp = FIG_DIR / "_cmp_q85.jpg"

    fig.savefig(raw_png, dpi=200, facecolor="#FAF9F6")
    plt.close(fig)

    # Quantize to lossless 256-color indexed PNG (pal256)
    subprocess.run(
        ["ffmpeg", "-y", "-i", str(raw_png), "-vf", "palettegen=max_colors=256:stats_mode=single", str(pal_png)],
        check=True, capture_output=True,
    )
    subprocess.run(
        ["ffmpeg", "-y", "-i", str(raw_png), "-i", str(pal_png), "-lavfi", "paletteuse=dither=none", str(final_png)],
        check=True, capture_output=True,
    )
    subprocess.run(
        ["sips", "-s", "format", "jpeg", "-s", "formatOptions", "85", str(raw_png), "--out", str(jpg_cmp)],
        check=True, capture_output=True,
    )

    png_bytes = final_png.stat().st_size
    jpg_bytes = jpg_cmp.stat().st_size
    ratio = png_bytes / jpg_bytes
    print(f"Rendered {final_png.name}: pal256={png_bytes:,} B vs sips_Q85_JPG={jpg_bytes:,} B (ratio={ratio:.3f})")
    assert ratio < 0.50, f"Byte gate FAILED: {ratio:.3f} >= 0.50"
    print("Lossless pal256 byte gate: PASS (< 0.50)")

    # Clean temporary files
    for tmp in (raw_png, pal_png, jpg_cmp):
        if tmp.exists():
            tmp.unlink()


if __name__ == "__main__":
    main()
