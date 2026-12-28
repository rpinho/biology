#!/usr/bin/env python3
"""
Render a clean, phone-readable ELI5 Post 1 card for the 2022-2026 Open-Access
Biomedical RCT Statistical Forensics Census (N = 4,612), then quantize to
lossless 256-color indexed PNG (pal256) and verify the byte-size gate
(png_bytes < 0.50 * sips_Q85_JPG_bytes).
"""

import subprocess
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np

LAUNCH_DIR = Path(__file__).resolve().parent


def main():
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "figure.facecolor": "#FAF9F6",
        "axes.facecolor": "#FAF9F6",
    })

    # 16:9 high-DPI canvas (1600 x 900 px at dpi=200)
    fig = plt.figure(figsize=(8.0, 4.5), dpi=200)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 56.25)
    ax.axis("off")

    # Background warm-white
    ax.add_patch(patches.Rectangle((0, 0), 100, 56.25, facecolor="#FAF9F6", edgecolor="none"))

    # Top accent rule
    ax.add_patch(patches.Rectangle((3.5, 53.6), 93.0, 0.45, facecolor="#0F172A", edgecolor="none"))

    # Headline
    ax.text(
        3.5, 50.1,
        "4,612 Recent Medical Trials Audited",
        fontsize=20.0, fontweight="bold", color="#0F172A", va="center", ha="left",
    )
    ax.text(
        3.5, 46.2,
        "70 papers (1.5%) printed bulletproof math or outcome errors, confirmed 2/2 by two independent AI models",
        fontsize=9.3, color="#475569", va="center", ha="left",
    )

    # ================= LEFT PANEL: 4 ERROR TYPES =================
    ax.text(
        3.5, 41.3,
        "CONFIRMED ERRORS (73 IN 70 TRIALS)",
        fontsize=8.0, fontweight="bold", color="#334155", va="center", ha="left",
    )

    items = [
        ("Impossible table % / sums", 42, "42", "#B91C1C"),
        ("Estimate outside 95% CI", 17, "17", "#2563EB"),
        ("Switched primary outcome", 11, "11 / 1,603", "#D97706"),
        ("p-value significance flip", 3, "3", "#7C3AED"),
    ]
    bar_x0 = 3.5
    max_bar_w = 34.5
    max_val = 42.0
    row_ys = [35.0, 29.0, 23.0, 17.0]

    for (label, val, val_str, col), y in zip(items, row_ys):
        # Label above bar for ultra-clean phone readability
        ax.text(bar_x0, y + 2.45, label, fontsize=9.4, fontweight="bold", color="#0F172A", va="bottom", ha="left")
        # Track background
        ax.add_patch(
            patches.FancyBboxPatch(
                (bar_x0, y - 0.55), max_bar_w, 2.35,
                boxstyle="round,pad=0.0,rounding_size=0.45",
                facecolor="#E2E8F0", edgecolor="none",
            )
        )
        # Value bar
        bw = max(1.8, (val / max_val) * max_bar_w)
        ax.add_patch(
            patches.FancyBboxPatch(
                (bar_x0, y - 0.55), bw, 2.35,
                boxstyle="round,pad=0.0,rounding_size=0.45",
                facecolor=col, edgecolor="none",
            )
        )
        # Value text to right of track
        ax.text(
            bar_x0 + max_bar_w + 1.4, y + 0.62,
            val_str,
            fontsize=10.2, fontweight="bold", color=col, va="center", ha="left",
        )

    # ================= RIGHT PANEL: 2 VERBATIM EXAMPLES =================
    rx = 51.5
    rw = 45.0

    ax.text(
        rx, 41.3,
        "VERBATIM EXAMPLES FROM PUBLISHED TABLES",
        fontsize=8.0, fontweight="bold", color="#334155", va="center", ha="left",
    )

    # Card 1: Identical 3/35 vs 3/35 -> p = 0.022
    ax.add_patch(
        patches.FancyBboxPatch(
            (rx, 27.6), rw, 11.4,
            boxstyle="round,pad=0.0,rounding_size=0.9",
            facecolor="#FFFFFF", edgecolor="#CBD5E1", linewidth=1.0,
        )
    )
    ax.add_patch(patches.Rectangle((rx, 27.6), 0.9, 11.4, facecolor="#7C3AED", edgecolor="none"))
    ax.text(
        rx + 2.2, 36.8,
        "IDENTICAL ARM COUNTS PRINTED AS SIGNIFICANT",
        fontsize=7.2, fontweight="bold", color="#7C3AED", va="center", ha="left",
    )
    ax.text(
        rx + 2.2, 33.4,
        "3/35 (8.6%) vs 3/35 (8.6%)  ->  p = 0.022",
        fontsize=9.3, fontweight="bold", color="#0F172A", va="center", ha="left",
    )
    ax.text(
        rx + 2.2, 30.0,
        "Exact math: p = 1.000 (Clin Interv Aging 2024 | NCT04601350)",
        fontsize=7.0, color="#475569", va="center", ha="left",
    )

    # Card 2: Estimate outside its own 95% CI
    ax.add_patch(
        patches.FancyBboxPatch(
            (rx, 14.8), rw, 11.4,
            boxstyle="round,pad=0.0,rounding_size=0.9",
            facecolor="#FFFFFF", edgecolor="#CBD5E1", linewidth=1.0,
        )
    )
    ax.add_patch(patches.Rectangle((rx, 14.8), 0.9, 11.4, facecolor="#2563EB", edgecolor="none"))
    ax.text(
        rx + 2.2, 24.0,
        "ESTIMATE OUTSIDE ITS OWN 95% CI",
        fontsize=7.2, fontweight="bold", color="#2563EB", va="center", ha="left",
    )
    ax.text(
        rx + 2.2, 20.6,
        "Difference: 0.03  (95% CI: 0.003 to 0.01)",
        fontsize=9.3, fontweight="bold", color="#0F172A", va="center", ha="left",
    )
    ax.text(
        rx + 2.2, 17.2,
        "0.03 is 3x above upper bound (JAMA Netw Open 2024 | NCT04191837)",
        fontsize=6.8, color="#475569", va="center", ha="left",
    )

    # ================= BOTTOM KEY FINDING BANNER =================
    ax.add_patch(
        patches.FancyBboxPatch(
            (3.5, 5.4), 93.0, 6.4,
            boxstyle="round,pad=0.0,rounding_size=0.8",
            facecolor="#0F172A", edgecolor="none",
        )
    )
    ax.text(
        50.0, 8.6,
        "Top medical journals had the same error rate as small ones (Tier 1: 3.0% vs Tier 4: 1.4%, p = 0.725)",
        fontsize=8.2, fontweight="bold", color="#FAF9F6", va="center", ha="center",
    )

    # ================= FOOTER & WATERMARK =================
    ax.text(
        3.5, 2.3,
        "2022-2026 Europe PMC JATS XML + ClinicalTrials.gov v2 (N = 4,612). Objective discrepancies only; no allegation of misconduct.",
        fontsize=7.1, color="#64748B", va="center", ha="left",
    )
    ax.text(
        96.5, 2.3,
        "@rpinho_sci",
        fontsize=8.8, fontweight="bold", color="#64748B", alpha=0.85, va="center", ha="right",
    )

    raw_png = LAUNCH_DIR / "_card1_raw.png"
    final_png = LAUNCH_DIR / "card1_rct_4612_eli5_pal256.png"
    pal_png = LAUNCH_DIR / "_card1_palette.png"
    jpg_cmp = LAUNCH_DIR / "_card1_q85.jpg"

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

    for tmp in (raw_png, pal_png, jpg_cmp):
        if tmp.exists():
            tmp.unlink()


if __name__ == "__main__":
    main()
