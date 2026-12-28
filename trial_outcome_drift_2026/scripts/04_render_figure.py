#!/usr/bin/env python3
"""
Step 4: Render a warm-white Nature-style 2-panel summary figure of the
2024-2026 Phase 3 RCT ClinicalTrials.gov vs. PubMed Central Forensic Audit,
then quantize to lossless 256-color indexed PNG (pal256) and verify byte gate.
"""

import json
import subprocess
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data"
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def main():
    with open(DATA_DIR / "consensus_verified_findings.json") as f:
        cons = json.load(f)

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "axes.edgecolor": "#CBD5E1",
        "axes.linewidth": 0.9,
        "figure.facecolor": "#FAF9F6",
        "axes.facecolor": "#FAF9F6",
    })

    fig = plt.figure(figsize=(15.5, 8.2), dpi=200)
    gs_left = fig.add_gridspec(1, 1, left=0.145, right=0.455, top=0.80, bottom=0.24)
    gs_right = fig.add_gridspec(1, 1, left=0.485, right=0.975, top=0.80, bottom=0.10)

    # Global Header
    fig.text(
        0.035, 0.935,
        "2024–2026 Phase 3 Clinical Trial Forensics: ClinicalTrials.gov v2 vs. PubMed Central",
        fontsize=15.5, fontweight="bold", color="#0F172A",
    )
    fig.text(
        0.035, 0.888,
        "Deterministic arithmetic & primary-outcome audit of 293 open-access Phase 3 RCTs (from N = 2,138 census), refereed by Opus 5.6 + GPT-6.3 Astra",
        fontsize=10.2, color="#475569",
    )

    # ================= PANEL A: Audit Funnel & Blue/Red Filtering =================
    ax1 = fig.add_subplot(gs_left[0, 0])
    stages = [
        "CT.gov Phase 3 RCT\nCensus (2024–2026)",
        "Linked RESULT /\nDERIVED PMID",
        "1-to-1 Open-Access\nPMC Full-Text XML",
        "Automated Flags\n(7 Check A + 67 Check B)",
        "Unanimous 2/2\nBulletproof Cases",
    ]
    counts = [2138, 829, 293, 74, 8]
    colors = ["#94A3B8", "#64748B", "#334155", "#D97706", "#B91C1C"]

    y_pos = np.arange(len(stages))[::-1]
    # Use log10 scale for visual clarity across 2138 -> 8, with exact counts labeled
    bar_vals = [np.log10(c) for c in counts]
    bars = ax1.barh(y_pos, bar_vals, height=0.56, color=colors, edgecolor="none", alpha=0.93)

    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(stages, fontsize=9.2, color="#1E293B")
    ax1.set_xlim(0, 4.75)
    ax1.set_xticks([0, 1, 2, 3])
    ax1.set_xticklabels(["1", "10", "100", "1,000"], fontsize=9, color="#475569")
    ax1.set_xlabel("Number of Phase 3 RCTs (log10 scale)", fontsize=9.5, color="#334155", labelpad=6)
    ax1.set_title("A. Cohort Funnel & Cross-Lab Filtering", fontsize=11.5, fontweight="bold", color="#0F172A", loc="left", pad=12)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.grid(axis="x", linestyle="--", alpha=0.35, color="#94A3B8")
    ax1.set_axisbelow(True)

    notes = [
        "2,138 (100%)",
        "829 (38.8%)",
        "293 (13.7%)",
        "74 (25.3% of OA)",
        "8 (2.73% of OA)",
    ]
    for bar, note in zip(bars, notes):
        w = bar.get_width()
        ax1.text(w + 0.08, bar.get_y() + bar.get_height() / 2, note,
                 va="center", ha="left", fontsize=9.5, fontweight="bold", color="#0F172A")

    # Inter-rater agreement callout box below Panel A
    callout_text = (
        "Cross-Lab Blue/Red Court (Opus 5.6 + GPT-6.3 Astra)\n"
        "• Check A (Arithmetic / CI):  7/7 agree (100%, κ = 1.00)  →  6 confirmed\n"
        "• Check B (Outcome Switch):  66/67 agree (98.5%, κ = 0.79)  →  2 confirmed\n"
        "• 89% of automated flags (66/74) rejected as benign or nuance"
    )
    fig.text(
        0.035, 0.088, callout_text,
        fontsize=8.4, color="#1E293B", va="bottom", ha="left",
        bbox=dict(boxstyle="round,pad=0.55", facecolor="#F1F5F9", edgecolor="#CBD5E1", lw=0.9),
    )

    # ================= PANEL B: All 8 Unanimous Bulletproof Cases =================
    ax2 = fig.add_subplot(gs_right[0, 0])
    ax2.set_xlim(0, 10)
    ax2.set_ylim(-0.6, 8.6)
    ax2.axis("off")
    ax2.set_title("B. All 8 Unanimous Cross-Lab Verified Discrepancies (0 Speculation)", fontsize=11.5, fontweight="bold", color="#0F172A", loc="left", pad=12)

    cases = [
        ("NCT06242145", "PMC12267345", "Check A · CI", "#B91C1C",
         "6 HRs outside 95% CIs in Tables 2–3 (e.g., HR 0.41 [0.43–1.10], HR 0.21 [0.51–1.09])"),
        ("NCT06242132", "PMC12089640", "Check A · CI", "#B91C1C",
         "Multiple HRs outside 95% CIs in Table 4 (HR 0.69 [0.72–1.24], HR 0.22 [0.31–0.78])"),
        ("NCT04336189", "PMC12445490", "Check A · CI", "#B91C1C",
         "Inverted 95% CI & point est. outside bounds: RR 2.35 [95% CI 1.34–0.10], p = 0.0026"),
        ("NCT03055377", "PMC11914066", "Check A · CI", "#B91C1C",
         "Point estimate strictly outside 95% CI: RR = 0.81 (95% CI: 0.86, 0.91), p = 0.002"),
        ("NCT04966702", "PMC11948683", "Check A · %", "#C2410C",
         "Table 1 fraction-percent error: 78/307 reported as 50.6% (exact = 25.4%; col sum >125%)"),
        ("NCT03485417", "PMC13506957", "Check A · %", "#C2410C",
         "Table 3 responder rate error: 15/24 reported as 71.43% (exact = 62.50%; 15/21 = 71.43%)"),
        ("NCT05988528", "PMC12226995", "Check B · Switch", "#1D4ED8",
         "CT.gov primary: IBDQ quality of life  →  Published primary: Partial Mayo score (IBDQ demoted)"),
        ("NCT06140108", "PMC12628823", "Check B · Switch", "#1D4ED8",
         "CT.gov primary: Irregular menstruation  →  Published primary: Weight & lipids (CT.gov secondary)"),
    ]

    # Column headers
    ax2.text(0.05, 8.22, "Trial / Article", fontsize=8.8, fontweight="bold", color="#475569")
    ax2.text(2.12, 8.22, "Category", fontsize=8.8, fontweight="bold", color="#475569")
    ax2.text(3.92, 8.22, "Primary-Source Verified Mathematical or Registry Discrepancy", fontsize=8.8, fontweight="bold", color="#475569")
    ax2.plot([0.0, 9.95], [8.02, 8.02], color="#CBD5E1", lw=1.0)

    for idx, (nct, pmc, tag, col, desc) in enumerate(cases):
        y = 7.38 - idx * 0.95
        # Subtle alternating row band
        if idx % 2 == 0:
            rect = patches.FancyBboxPatch((0.0, y - 0.36), 9.95, 0.78, boxstyle="round,pad=0.04",
                                          facecolor="#F1F5F9", edgecolor="none", alpha=0.65)
            ax2.add_patch(rect)
        # Trial ID + PMCID
        ax2.text(0.08, y + 0.10, nct, fontsize=8.8, fontweight="bold", color="#0F172A", family="monospace")
        ax2.text(0.08, y - 0.20, pmc, fontsize=7.8, color="#64748B", family="monospace")
        # Category pill
        pill = patches.FancyBboxPatch((2.08, y - 0.16), 1.62, 0.38, boxstyle="round,pad=0.05",
                                      facecolor=col, edgecolor="none", alpha=0.14)
        ax2.add_patch(pill)
        ax2.text(2.89, y + 0.03, tag, fontsize=7.7, fontweight="bold", color=col, ha="center", va="center")
        # Description (wrap at ~58 chars cleanly)
        if len(desc) > 62:
            split_at = desc.rfind(" ", 0, 60)
            if split_at == -1:
                split_at = 60
            l1, l2 = desc[:split_at], desc[split_at + 1:]
            ax2.text(3.92, y + 0.13, l1, fontsize=8.1, color="#1E293B", va="center")
            ax2.text(3.92, y - 0.17, l2, fontsize=8.1, color="#1E293B", va="center")
        else:
            ax2.text(3.92, y + 0.02, desc, fontsize=8.1, color="#1E293B", va="center")

    # Footnote + watermark
    fig.text(
        0.035, 0.024,
        "Sources: ClinicalTrials.gov v2 REST API (2024–2026 completed Phase 3 randomized trials) & NCBI/Europe PMC JATS XML. Objective discrepancies only; no misconduct implied. 1 borderline 1/2-split case (NCT06276569) excluded.",
        fontsize=7.7, color="#64748B",
    )
    fig.text(
        0.975, 0.022,
        "@rpinho_sci",
        fontsize=9.5, fontweight="bold", color="#64748B", alpha=0.80, ha="right",
    )

    raw_png = FIG_DIR / "_raw_summary.png"
    pal_png = FIG_DIR / "trial_outcome_drift_summary_v2.png"
    tmp_pal = FIG_DIR / "_palette.png"
    tmp_jpg = FIG_DIR / "_sips_q85.jpg"

    fig.savefig(raw_png, dpi=200, facecolor=fig.get_facecolor())
    plt.close(fig)

    # Quantize to lossless 256-color indexed PNG (pal256)
    subprocess.run(
        ["ffmpeg", "-y", "-loglevel", "error", "-i", str(raw_png),
         "-vf", "palettegen=max_colors=256:stats_mode=full", str(tmp_pal)],
        check=True,
    )
    subprocess.run(
        ["ffmpeg", "-y", "-loglevel", "error", "-i", str(raw_png), "-i", str(tmp_pal),
         "-lavfi", "paletteuse=dither=none", str(pal_png)],
        check=True,
    )
    # Check byte gate vs sips Q85 JPEG
    subprocess.run(
        ["sips", "-s", "format", "jpeg", "-s", "formatOptions", "85", str(raw_png), "--out", str(tmp_jpg)],
        check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )
    png_bytes = pal_png.stat().st_size
    jpg_bytes = tmp_jpg.stat().st_size
    ratio = png_bytes / jpg_bytes
    print(f"[PNG Gate] pal256 PNG = {png_bytes:,} bytes | sips Q85 JPG = {jpg_bytes:,} bytes | ratio = {ratio:.3f} (gate < 0.50: {'PASS' if ratio < 0.50 else 'FAIL'})")

    for tmp in (raw_png, tmp_pal, tmp_jpg):
        if tmp.exists():
            tmp.unlink()


if __name__ == "__main__":
    main()
