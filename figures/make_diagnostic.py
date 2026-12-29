#!/usr/bin/env python3
"""
Reproducible generator for figures/diagnostic.png.
Reads witnesses/witness.json to confirm g = 30/47 and plots:
  (A) Certified dimer-phase ground-state energy density e_0(g) = -3/8 vs.
      Huber et al. (2024, Eqs. (17) and (24)) relaxed minimum upper bound
      -1/4 - g/4, with certified and numerical g_d benchmarks.
  (B) Exact 128-bit integer Cholesky-Gershgorin lower bounds (m_s / 2^48)
      across all 8 Z_2^3 sectors (48,619 nonvacuum S_z = 0 directions)
      certified by verification/audit_2_positivity.cpp.
"""

import io
import json
from fractions import Fraction
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parent.parent
WITNESS_PATH = ROOT / "witnesses" / "witness.json"
OUT_PATH = ROOT / "figures" / "diagnostic.png"

# Exact __int128 Gershgorin margins from verification/audit_2_positivity.cpp (S = 2^24, S^2 = 2^48)
SECTOR_MARGINS = [
    ("+++", 6194, 136948362094643401226),
    ("++-", 6066, 2305554866358070705356),
    ("+-+", 6031, 106901065196648773275),
    ("+--", 6159, 122206089193769458418),
    ("-++", 5996, 69033812379399049046),
    ("-+-", 6123, 130105065328301984281),
    ("--+", 6089, 61469174667044623655),
    ("---", 5961, 6151910450950251527266),
]


def main():
    w = json.loads(WITNESS_PATH.read_text())
    g_frac = Fraction(w["exchange"], w["unit"])
    assert g_frac == Fraction(30, 47), f"Unexpected g = {g_frac}"
    g_val = float(g_frac)

    mpl.rcParams.update({
        "font.size": 9.5,
        "font.family": "DejaVu Sans",
        "text.color": "#13293d",
        "axes.labelcolor": "#13293d",
        "axes.titleweight": "bold",
        "axes.titlepad": 12,
        "axes.titlesize": 11.2,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#8ea2ad",
        "xtick.color": "#3d5361",
        "ytick.color": "#3d5361",
        "axes.unicode_minus": False,
    })

    navy = "#163c5c"
    teal = "#007a72"
    orange = "#b8541e"
    slate = "#5c707d"

    fig, (ax, bx) = plt.subplots(
        1, 2, figsize=(10.8, 4.8), gridspec_kw={"width_ratios": [1.38, 1.0]}
    )
    fig.subplots_adjust(left=0.092, right=0.968, top=0.765, bottom=0.22, wspace=0.34)

    fig.text(
        0.045,
        0.922,
        r"2D Spin-1/2 Shastry-Sutherland Dimer-Phase Bound: $g_d \geq 30/47$",
        weight="bold",
        size=14.8,
    )
    fig.text(
        0.046,
        0.864,
        r"Exact ground-state energy $e_0(g) = -3/8$ per site on all even $L \times L$ tori ($L \geq 4$) and thermodynamic limit",
        color="#476072",
        size=10.0,
    )

    # Panel A: Certified energy density and phase-boundary benchmarks
    ax.set_title("A  Certified Energy Density and Bounds", loc="left")
    x_cert = np.linspace(0.50, g_val, 200)
    x_ext = np.linspace(g_val, 0.70, 80)

    ax.fill_between(x_cert, -0.375, -0.25 - x_cert / 4.0, color="#e3f1ef", zorder=1)
    ax.plot(x_cert, -0.25 - x_cert / 4.0, lw=2.0, color=navy, ls="--", zorder=3)
    ax.plot(x_ext, -0.25 - x_ext / 4.0, lw=1.4, color=navy, ls="--", alpha=0.45, zorder=2)
    ax.plot(x_cert, np.full_like(x_cert, -0.375), lw=3.0, color=teal, zorder=4)
    ax.scatter([g_val], [-0.375], s=50, color=teal, zorder=6)

    # Vertical reference benchmarks
    ax.vlines(0.5914, -0.422, -0.375, color=slate, ls=":", lw=1.2, zorder=2)
    ax.vlines(0.6300, -0.422, -0.375, color=orange, ls=":", lw=1.5, zorder=3)
    ax.vlines(0.6750, -0.422, -0.368, color="#7d8f99", ls="-.", lw=1.1, zorder=2)
    ax.vlines(0.6970, -0.422, -0.368, color=navy, ls=":", lw=1.2, zorder=2)

    ax.text(0.503, -0.3718, r"Exact dimer energy $e_0 = -3/8$", color=teal, weight="bold", size=9.1)
    ax.annotate(
        "30/47 (~0.6383)",
        xy=(g_val, -0.375),
        xytext=(0.648, -0.3692),
        color=teal,
        weight="bold",
        size=8.6,
        ha="center",
        va="center",
        arrowprops=dict(arrowstyle="->", color=teal, lw=1.0, shrinkA=2, shrinkB=4),
    )

    # Proved separation arrow exactly at g = 30/47 (between -3/8 and -77/188)
    y_huber = -0.25 - g_val / 4.0
    ax.annotate(
        "",
        xy=(g_val, -0.3758),
        xytext=(g_val, y_huber + 0.0005),
        arrowprops=dict(arrowstyle="<->", color=navy, lw=1.25),
        zorder=5,
    )
    ax.text(
        0.642,
        0.5 * (-0.375 + y_huber),
        "Proved\ngap\n>= 13/376",
        ha="left",
        va="center",
        size=8.2,
        color=navy,
        weight="bold",
    )

    ax.text(
        0.503,
        -0.4135,
        "Huber et al. (2024) Eq. (24)\nfeasible upper bound: -1/4 - g/4",
        color=navy,
        size=8.4,
    )

    ax.text(0.5895, -0.4208, "LM01\n0.5914", color=slate, ha="right", va="bottom", size=7.8)
    ax.text(0.6280, -0.4208, "D20\n0.63", color=orange, ha="right", va="bottom", weight="bold", size=8.0)
    ax.text(0.6772, -0.394, r"$g_c \approx 0.675$", color="#5d707b", ha="left", va="center", rotation=90, size=7.9)
    ax.text(0.6992, -0.394, r"$g_d \leq 697/1000$", color=navy, ha="left", va="center", rotation=90, size=7.9)

    ax.set_xlim(0.496, 0.712)
    ax.set_ylim(-0.422, -0.365)
    ax.set_xticks([0.50, 0.55, 0.60, g_val, 0.675, 0.697])
    ax.set_xticklabels(["0.50", "0.55", "0.60", "30/47", "0.675", "0.697"], size=8.4)
    ax.set_xlabel(r"Square-lattice exchange coupling $g = J / J_D$", labelpad=7)
    ax.set_ylabel("Ground-state energy per site")
    ax.grid(axis="y", color="#e4eaee", lw=0.8)
    ax.set_axisbelow(True)

    # Panel B: Exact __int128 certified lower bounds lambda_min(A_s) >= m_s / 2^48
    bx.set_title("B  Exact 128-Bit Positivity Margins", loc="left")
    scale_sq = float(1 << 48)
    labels = [f"{tag} ({dim})" for tag, dim, _ in SECTOR_MARGINS]
    lmin_bounds = [m / scale_sq for _, _, m in SECTOR_MARGINS]
    min_val = min(lmin_bounds)
    colors = [orange if v == min_val else teal for v in lmin_bounds]

    y_pos = np.arange(len(SECTOR_MARGINS))
    bx.barh(y_pos, lmin_bounds, color=colors, height=0.58)
    bx.set_xscale("log")
    bx.set_xlim(1.0e4, 2.5e8)

    for i, v in enumerate(lmin_bounds):
        suffix = " (min)" if v == min_val else ""
        bx.text(
            v * 1.18,
            i,
            f"{v:.2e}{suffix}",
            va="center",
            size=8.2,
            color=orange if v == min_val else "#13293d",
            weight="bold" if v == min_val else "normal",
        )

    bx.set_yticks(y_pos, labels, family="DejaVu Sans Mono", size=8.4)
    bx.invert_yaxis()
    bx.set_xlabel(r"Certified $\lambda_{\min}(A_s) \geq m_s / 2^{48}$  (log scale)", labelpad=7)
    bx.grid(axis="x", which="major", color="#e4eaee", lw=0.8)
    bx.set_axisbelow(True)

    fig.text(
        0.046,
        0.038,
        "A: LM01 = Low & Muller-Hartmann (2001); D20 = OpenRSI-Physics D20 (63/100); upper bound 697/1000 from McBee (2026, Zenodo 25643697).\n"
        "B: Z_2^3 signs (R_X, R_Y, Z) and sector dimensions (48,619 nonvacuum S_z = 0 directions); all 8 sectors strictly positive definite in exact __int128.",
        size=8.1,
        color="#476072",
    )

    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=180, facecolor="white")
    buf.seek(0)
    img = Image.open(buf).convert("RGB").quantize(colors=128, method=Image.Quantize.FASTOCTREE, dither=Image.Dither.NONE)
    img.save(OUT_PATH, format="PNG", optimize=True)

    size_bytes = OUT_PATH.stat().st_size
    print(f"Wrote {OUT_PATH} ({size_bytes} bytes)")
    assert size_bytes <= 150_000, f"Figure too large: {size_bytes} bytes"


if __name__ == "__main__":
    main()
