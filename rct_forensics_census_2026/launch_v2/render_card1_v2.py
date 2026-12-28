#!/usr/bin/env python3
"""
Render an ultra-clean, 2-second phone-readable Post 1 card (launch_v2) for the
4,612 Medical Trials Audit, then quantize to lossless 256-color indexed PNG
(pal256) and verify the byte-size gate (png_bytes < 0.50 * sips_Q85_JPG_bytes).
"""

import shutil
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches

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

    # Warm-white Nature background
    ax.add_patch(patches.Rectangle((0, 0), 100, 56.25, facecolor="#FAF9F6", edgecolor="none"))

    # Top accent bar
    ax.add_patch(patches.Rectangle((4.0, 53.5), 92.0, 0.5, facecolor="#0F172A", edgecolor="none"))

    # Big, dead-simple headline + 1-line subtitle
    ax.text(
        4.0, 49.4,
        "4,612 Recent Medical Trials Audited",
        fontsize=22.0, fontweight="bold", color="#0F172A", va="center", ha="left",
    )
    ax.text(
        4.0, 44.8,
        "70 papers (1.5%) printed math or outcome errors. Top journals matched small ones.",
        fontsize=11.0, color="#475569", va="center", ha="left",
    )

    # ================= SINGLE CLEAN HORIZONTAL BAR CHART =================
    items = [
        ("Table numbers do not add up", 42, "42", "#B91C1C"),
        ("Result outside its 95% CI", 17, "17", "#2563EB"),
        ("Switched primary outcome", 11, "11", "#D97706"),
        ("p-value significance flip", 3, "3", "#7C3AED"),
    ]

    label_x = 4.0
    bar_x0 = 39.0
    max_bar_w = 48.0
    max_val = 42.0
    row_ys = [37.5, 32.0, 26.5, 21.0]

    for (label, val, val_str, col), y in zip(items, row_ys):
        ax.text(
            label_x, y,
            label,
            fontsize=11.5, fontweight="bold", color="#0F172A", va="center", ha="left",
        )
        # Track
        ax.add_patch(
            patches.FancyBboxPatch(
                (bar_x0, y - 1.55), max_bar_w, 3.1,
                boxstyle="round,pad=0.0,rounding_size=0.6",
                facecolor="#E2E8F0", edgecolor="none",
            )
        )
        # Value bar
        bw = max(2.4, (val / max_val) * max_bar_w)
        ax.add_patch(
            patches.FancyBboxPatch(
                (bar_x0, y - 1.55), bw, 3.1,
                boxstyle="round,pad=0.0,rounding_size=0.6",
                facecolor=col, edgecolor="none",
            )
        )
        # Big number on the right
        ax.text(
            bar_x0 + max_bar_w + 2.0, y,
            val_str,
            fontsize=13.5, fontweight="bold", color=col, va="center", ha="left",
        )

    # ================= SINGLE BOLD REAL-WORLD EXAMPLE STRIP =================
    ax.add_patch(
        patches.FancyBboxPatch(
            (4.0, 6.2), 92.0, 10.6,
            boxstyle="round,pad=0.0,rounding_size=1.0",
            facecolor="#FFFFFF", edgecolor="#CBD5E1", linewidth=1.2,
        )
    )
    ax.add_patch(patches.Rectangle((4.0, 6.2), 1.1, 10.6, facecolor="#0F172A", edgecolor="none"))

    ax.text(
        7.0, 14.3,
        "EXAMPLE FROM A PUBLISHED TABLE",
        fontsize=8.5, fontweight="bold", color="#B91C1C", va="center", ha="left",
    )
    ax.text(
        7.0, 10.6,
        "3/35 (8.6%) vs 3/35 (8.6%)  ->  printed p = 0.022",
        fontsize=14.0, fontweight="bold", color="#0F172A", va="center", ha="left",
    )
    ax.text(
        7.0, 7.6,
        "Exact math: p = 1.000   |   Clin Interv Aging (2024)",
        fontsize=9.2, color="#475569", va="center", ha="left",
    )

    # ================= FOOTER & WATERMARK =================
    ax.text(
        4.0, 2.5,
        "2022-2026 Europe PMC + ClinicalTrials.gov (N = 4,612). Objective discrepancies only.",
        fontsize=8.2, color="#64748B", va="center", ha="left",
    )
    ax.text(
        96.0, 2.5,
        "@rpinho_sci",
        fontsize=9.5, fontweight="bold", color="#64748B", alpha=0.85, va="center", ha="right",
    )

    raw_png = LAUNCH_DIR / "_card1_v2_raw.png"
    final_png = LAUNCH_DIR / "card1_rct_4612_v2_pal256.png"
    eli5_alias = LAUNCH_DIR / "card1_rct_4612_v2_eli5_pal256.png"
    pal_png = LAUNCH_DIR / "_card1_v2_palette.png"
    jpg_cmp = LAUNCH_DIR / "_card1_v2_q85.jpg"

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

    shutil.copy2(final_png, eli5_alias)

    for tmp in (raw_png, pal_png, jpg_cmp):
        if tmp.exists():
            tmp.unlink()


if __name__ == "__main__":
    main()
