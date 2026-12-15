#!/usr/bin/env python3
"""Generate publication-quality vector PDF and 300-DPI inspection PNG figures
from results/verification_report.json.

Run deterministically in WSL2 Ubuntu-24.04:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  NUMEXPR_NUM_THREADS=1 PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1 \
  LC_ALL=C.UTF-8 MPLBACKEND=Agg /usr/bin/python3 -u -B -W error scripts/generate_figures.py
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


# Okabe-Ito colorblind-safe palette
C_BLUE = "#0072B2"
C_VERMILION = "#D55E00"
C_GREEN = "#009E73"
C_PURPLE = "#CC79A7"
C_ORANGE = "#E69F00"
C_SKY = "#56B4E9"
C_DARK = "#222222"
C_GRAY = "#777777"


def configure_style() -> None:
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["DejaVu Serif", "Times New Roman", "Computer Modern Roman"],
        "mathtext.fontset": "cm",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.0,
        "axes.linewidth": 0.8,
        "lines.linewidth": 1.6,
        "savefig.dpi": 300,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def make_fig1(data: dict, fig_dir: Path) -> None:
    """Fig 1: (a) (d_S, d_A) dimension landscape & shadow obstructions; (b) Minimal total dimension reversal."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.25), gridspec_kw={"width_ratios": [1.15, 1.0]})

    # --- Panel (a): (d_S, d_A) landscape ---
    # Subtle prime-dS vertical shading where L5 is algebraically forbidden
    for p in (2, 3, 5, 7):
        ax1.axvspan(p - 0.16, p + 0.16, color="#EBF3FA", alpha=0.85, zorder=0)
    ax1.text(2.0, 17.6, "prime", ha="center", va="top", fontsize=7.2, color=C_BLUE, style="italic")
    ax1.text(3.0, 17.6, "prime", ha="center", va="top", fontsize=7.2, color=C_BLUE, style="italic")
    ax1.text(5.0, 17.6, "prime", ha="center", va="top", fontsize=7.2, color=C_BLUE, style="italic")
    ax1.text(7.0, 17.6, "prime", ha="center", va="top", fontsize=7.2, color=C_BLUE, style="italic")

    xs = np.linspace(1.7, 7.3, 200)
    ax1.plot(xs, xs, "--", color=C_GRAY, lw=1.0, label=r"$\mathcal{L}_2^{\mathrm{ext}}$ ($d_A = d_S$)", zorder=1)
    ax1.plot(xs, xs ** 2, "-", color=C_BLUE, lw=1.2, alpha=0.55, label=r"$\mathcal{L}_6^{(2)}$ curve ($d_A = d_S^2$)", zorder=1)
    xs3 = np.linspace(1.7, 2.65, 100)
    ax1.plot(xs3, xs3 ** 3, ":", color=C_SKY, lw=1.4, label=r"$\mathcal{L}_6^{(3)}$ curve ($d_A = d_S^3$)", zorder=1)

    # Shadow-forbidden L5 candidates: (4,4) and (4,6)
    ax1.scatter([4, 4], [4, 6], marker="x", s=62, lw=1.8, color=C_VERMILION, zorder=4,
                label=r"$\mathcal{L}_5$ shadow-forbidden ($S_\emptyset < 0$)")
    ax1.annotate(r"$(4,4)$", (4, 4), xytext=(4.25, 3.3), fontsize=7.8, color=C_VERMILION)
    ax1.annotate(r"$(4,6)$", (4, 6), xytext=(4.25, 5.5), fontsize=7.8, color=C_VERMILION)

    # Minimal L5 realizations: (4,8) and (6,6)
    ax1.scatter([4, 6], [8, 6], marker="s", s=58, color=C_ORANGE, edgecolor=C_DARK, lw=0.7, zorder=5,
                label=r"$\mathcal{L}_5$ minimal: $(4,8), (6,6)$")
    ax1.annotate(r"$\mathcal{L}_5\ (4,8)$" + "\n" + r"$U(32)$", (4, 8), xytext=(3.12, 5.7),
                 fontsize=7.8, color="#A86600", fontweight="bold", ha="center",
                 arrowprops={"arrowstyle": "->", "color": "#A86600", "lw": 0.75})
    ax1.annotate(r"$\mathcal{L}_5\ (6,6)$" + "\n" + r"$U(36)$", (6, 6), xytext=(6.0, 2.3),
                 fontsize=7.8, color="#A86600", fontweight="bold", ha="center",
                 arrowprops={"arrowstyle": "->", "color": "#A86600", "lw": 0.75})

    # Symmetric-subspace 6D witness (2,3) in U(6)
    ax1.scatter([2], [3], marker="*", s=110, color="#882255", edgecolor=C_DARK, lw=0.6, zorder=6,
                label=r"$\mathrm{Sym}^2$ reflection: $(2,3)\in U(6)$")
    ax1.annotate(r"$\mathrm{Sym}^2\ (2,3)$" + "\n" + r"$U(6)$", (2, 3), xytext=(2.82, 1.3),
                 fontsize=7.6, color="#882255", fontweight="bold",
                 arrowprops={"arrowstyle": "->", "color": "#882255", "lw": 0.75})

    # Certified L6 tower points: (2,4), (2,8), (3,9)
    ax1.scatter([2, 2, 3], [4, 8, 9], marker="o", s=72, color=C_BLUE, edgecolor="white", lw=0.9, zorder=6,
                label=r"$\mathcal{L}_6^{(k)}$ certified: $(2,4), (2,8), (3,9)$")
    ax1.annotate(r"$\mathcal{L}_6^{(2)}\ (2,4)$" + "\n" + r"$U(8)$", (2, 4), xytext=(1.28, 1.3),
                 fontsize=7.9, color=C_BLUE, fontweight="bold",
                 arrowprops={"arrowstyle": "->", "color": C_BLUE, "lw": 0.8})
    ax1.annotate(r"$\mathcal{L}_6^{(3)}\ (2,8)$" + "\n" + r"$U(16)$", (2, 8), xytext=(1.28, 10.6),
                 fontsize=7.8, color=C_BLUE, fontweight="bold",
                 arrowprops={"arrowstyle": "->", "color": C_BLUE, "lw": 0.8})
    ax1.annotate(r"$\mathcal{L}_6^{(2)}\ (3,9)$" + "\n" + r"$U(27)$", (3, 9), xytext=(2.48, 12.6),
                 fontsize=7.8, color=C_BLUE, fontweight="bold",
                 arrowprops={"arrowstyle": "->", "color": C_BLUE, "lw": 0.8})

    # Composite tower point: (4, 16)
    ax1.scatter([4], [16], marker="D", s=60, color=C_GREEN, edgecolor=C_DARK, lw=0.7, zorder=6,
                label=r"$\mathcal{L}_1^{\mathrm{depol}}\!\otimes\!\mathcal{L}_6^{(2)}$: $(4,16)$")
    ax1.annotate(r"$\mathcal{L}_1\!\otimes\!\mathcal{L}_6^{(2)}\ (4,16)$" + "\n" + r"$U(64)$", (4, 16), xytext=(3.15, 14.3),
                 fontsize=7.6, color=C_GREEN, fontweight="bold", ha="center",
                 arrowprops={"arrowstyle": "->", "color": C_GREEN, "lw": 0.8})

    ax1.set_xlim(1.2, 7.5)
    ax1.set_ylim(0.5, 18.2)
    ax1.set_xticks([2, 3, 4, 5, 6, 7])
    ax1.set_xlabel(r"System dimension $d_S$")
    ax1.set_ylabel(r"CTC ancilla dimension $d_A$")
    ax1.set_title(r"(a) Dimension landscape & prime-$d_S$ obstructions")
    ax1.grid(True, linestyle=":", alpha=0.35)
    ax1.legend(loc="upper right", bbox_to_anchor=(0.99, 0.90), frameon=True, framealpha=0.95, fontsize=7.1)

    # --- Panel (b): Minimal total dimension D = d_S * d_A ---
    labels = [
        r"$\mathcal{L}_2^{\mathrm{ext}} = \mathcal{L}_6^{(1)}\ (2,2)$",
        r"$\mathrm{Sym}^2$ refl. $(2,3)$",
        r"$\mathcal{L}_4\ (2,4)$",
        r"$\mathcal{L}_6^{(2)}\ (2,4)$",
        r"$\mathcal{L}_6^{(3)}\ (2,8)$",
        r"$\mathcal{L}_6^{(2)}\ (3,9)$",
        r"$\mathcal{L}_5\ \mathrm{rect.}\ (4,8)$",
        r"$\mathcal{L}_5\ \mathrm{sq.}\ (6,6)$",
        r"$\mathcal{L}_1\!\otimes\!\mathcal{L}_6^{(2)}\ (4,16)$",
    ]
    dims = [4, 6, 8, 8, 16, 27, 32, 36, 64]
    colors = [C_GRAY, "#882255", C_PURPLE, C_BLUE, C_BLUE, C_BLUE, C_ORANGE, C_ORANGE, C_GREEN]
    y_pos = np.arange(len(labels))

    bars = ax2.barh(y_pos, dims, height=0.62, color=colors, edgecolor=C_DARK, linewidth=0.65, zorder=3)
    ax2.axvline(32, color=C_VERMILION, linestyle="--", lw=1.2, zorder=4)
    ax2.text(33.2, 0.55, r"$\mathcal{L}_5$ shadow floor" + "\n" + r"($D \geq 32$)",
             color=C_VERMILION, fontsize=7.8, va="bottom", fontweight="bold")

    for bar, dval in zip(bars, dims):
        if dval == 27:
            ax2.text(dval - 1.5, bar.get_y() + bar.get_height() / 2.0, f"$U({dval})$",
                     va="center", ha="right", fontsize=8.0, color="white", fontweight="bold")
        else:
            ax2.text(dval + 1.2, bar.get_y() + bar.get_height() / 2.0, f"$U({dval})$",
                     va="center", ha="left", fontsize=8.0, color=C_DARK)

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(labels, fontsize=8.0)
    ax2.invert_yaxis()
    ax2.set_xlim(0, 76)
    ax2.set_xlabel(r"Minimal total Hilbert-space dimension $D = d_S d_A$")
    ax2.set_title(r"(b) Construction floors ($U(6), U(8) < U(32), U(36)$)")
    ax2.grid(True, axis="x", linestyle=":", alpha=0.35)

    fig.tight_layout(w_pad=2.0)
    fig.savefig(fig_dir / "fig1_dimension_landscape.pdf", bbox_inches="tight")
    fig.savefig(fig_dir / "fig1_dimension_landscape.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig2(data: dict, fig_dir: Path) -> None:
    """Fig 2: (a) Output nonlinearity vs Fixed-Point nonlinearity regimes; (b) S_3-breaking sweep & NC2/NC3."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.25), gridspec_kw={"width_ratios": [1.08, 1.0]})

    bench = data["part5_taxonomy_and_shadow"]["class_benchmarks"]
    p1 = data["part1_L6_k2_2x4_U8"]
    p2 = data["part2_L6_k2_3x9_U27"]
    p3 = data["part3_L6_k3_2x8_U16"]
    p4 = data["part4_composite_L1_x_L6_4x16_U64"]
    p6_sym = data["part6_structural_extensions_and_counterexamples"]["dim6_symmetric_subspace_2x3"]

    # --- Panel (a): Sample output defect vs fixed-point midpoint defect ---
    ax1.axhspan(1e-17, 3e-14, color="#EEF7F2", alpha=0.75, zorder=0)
    ax1.text(3.0e-11, 1.4e-14, "Exact linear channel regime ($\\Delta_{\\mathrm{NL}} \\equiv 0$)",
             fontsize=7.5, color="#006B4E", va="top")

    # Affine-FP linear classes
    affine_pts = [
        (bench["L1_AME43_3x3"]["delta_FP"], bench["L1_AME43_3x3"]["delta_NL"]),
        (bench["L2ext_2x2"]["delta_FP"], bench["L2ext_2x2"]["delta_NL"]),
        (bench["L4_nested_2x4"]["delta_FP"], bench["L4_nested_2x4"]["delta_NL"]),
        (bench["L5_rect_4x8"]["delta_FP"], bench["L5_rect_4x8"]["delta_NL"]),
        (bench["L5_sq_6x6"]["delta_FP"], bench["L5_sq_6x6"]["delta_NL"]),
    ]
    for x, y in affine_pts:
        ax1.scatter([x], [y], marker="s", s=46, color=C_ORANGE, edgecolor=C_DARK, lw=0.6, zorder=5)

    ax1.annotate(
        r"Affine-FP classes" + "\n" + r"$\mathcal{L}_1, \mathcal{L}_2^{\mathrm{ext}}, \mathcal{L}_4, \mathcal{L}_5$" + "\n" + r"($\Delta_{\mathrm{FP}}^{\mathrm{ME}} = 0$)",
        xy=(6e-16, 3.3e-16), xytext=(2.5e-13, 2.5e-11),
        fontsize=7.7, color="#A86600", fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": "#A86600", "lw": 0.9},
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "#FFF9EB", "edgecolor": C_ORANGE, "lw": 0.7},
    )

    # Nonlinear-FP linear classes: (2,3) Sym^2, L6^(2), L6^(3), Composite (4,16)
    ax1.scatter([p6_sym["exact_orth_pure_delta_FP"]], [max(p6_sym["sample_max_delta_NL"], 1e-16)], marker="*", s=115,
                color="#882255", edgecolor=C_DARK, lw=0.6, zorder=7)
    ax1.scatter([p1["exact_orth_pure_delta_FP"]], [p1["sample_max_delta_NL"]], marker="o", s=74, color=C_BLUE,
                edgecolor="white", lw=0.8, zorder=6)
    ax1.scatter([p2["exact_orth_pure_delta_FP"]], [p2["sample_max_delta_NL"]], marker="o", s=58, color=C_SKY,
                edgecolor=C_DARK, lw=0.7, zorder=6)
    ax1.scatter([p3["exact_orth_pure_delta_FP"]], [p3["sample_max_delta_NL"]], marker="^", s=76, color=C_BLUE,
                edgecolor=C_DARK, lw=0.7, zorder=6)
    ax1.scatter([p4["exact_orth_pure_delta_FP"]], [p4["sample_max_delta_NL"]], marker="D", s=62, color=C_GREEN,
                edgecolor=C_DARK, lw=0.7, zorder=6)

    ax1.annotate(
        r"$\mathrm{Sym}^2\ (2,3)$ ($\frac{1}{3}$)," + "\n"
        + r"$\mathcal{L}_6^{(2)}\ (2,4),(3,9)$ & $\mathcal{L}_1\!\otimes\!\mathcal{L}_6^{(2)}$ ($\frac{1}{2}$)",
        xy=(0.50, p1["sample_max_delta_NL"]), xytext=(1.5e-7, 1.0e-11),
        fontsize=7.4, color=C_BLUE, fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": C_BLUE, "lw": 0.9},
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "#EEF6FC", "edgecolor": C_BLUE, "lw": 0.7},
    )
    ax1.annotate(
        r"$\mathcal{L}_6^{(3)}\ (2,8)$" + "\n" + r"($\Delta_{\mathrm{FP}}^{\mathrm{ME}} = 3/4$)",
        xy=(0.75, p3["sample_max_delta_NL"]), xytext=(0.012, 2.5e-9),
        fontsize=7.5, color=C_BLUE, fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": C_BLUE, "lw": 0.9},
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "#EEF6FC", "edgecolor": C_BLUE, "lw": 0.7},
    )

    # Generic Haar & NC1 S3-broken (V2 linear & V1 quadratic)
    ax1.scatter([bench["Haar_generic_2x4"]["delta_FP"]], [bench["Haar_generic_2x4"]["delta_NL"]],
                marker="X", s=70, color=C_VERMILION, edgecolor=C_DARK, lw=0.6, zorder=6)
    ax1.annotate(r"Haar generic $U(8)$", (bench["Haar_generic_2x4"]["delta_FP"], bench["Haar_generic_2x4"]["delta_NL"]),
                 xytext=(1.0e-7, 4.5e-2), fontsize=7.6, color=C_VERMILION, fontweight="bold",
                 arrowprops={"arrowstyle": "->", "color": C_VERMILION, "lw": 0.8})
    ax1.scatter([p1["nc1_broken_S3_V1_random_pair_delta_FP"]], [p1["nc1_broken_S3_V1_random_pair_delta_NL"]],
                marker="P", s=68, color="#882255", edgecolor=C_DARK, lw=0.6, zorder=6)
    ax1.annotate(r"NC1 ($V_1\!=\!Z_0$, $\varepsilon=0.35$, pair)",
                 (p1["nc1_broken_S3_V1_random_pair_delta_FP"], p1["nc1_broken_S3_V1_random_pair_delta_NL"]),
                 xytext=(2.0e-8, 1.4e-3), fontsize=7.4, color="#882255", fontweight="bold",
                 arrowprops={"arrowstyle": "->", "color": "#882255", "lw": 0.8})

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(6e-17, 2.5)
    ax1.set_ylim(8e-18, 2.5e-1)
    ax1.set_xlabel(r"Fixed-point midpoint defect (trace distance)")
    ax1.set_ylabel(r"Sample-pair output defect $D_{\mathrm{tr}}$")
    ax1.set_title(r"(a) Nonlinear fixed point, linear channel separation")
    ax1.grid(True, linestyle=":", alpha=0.35)

    # --- Panel (b): 2-body O(|eps|) vs 1-body O(eps^2) onset on (|0><0|, |+><+|) + NC2/NC3 ---
    sw1 = p1["nc1_perturbation_sweep_V1_Z0"]
    sw2 = p1["nc1_perturbation_sweep_V2_Z0Z1"]
    eps = np.array([row["eps"] for row in sw1])
    d1_0p = np.array([row["pair_0_plus_delta_NL"] for row in sw1])
    d2_0p = np.array([row["pair_0_plus_delta_NL"] for row in sw2])

    ax2.semilogy(eps[1:], d2_0p[1:], "s-", color=C_VERMILION, markersize=4.6, lw=1.6,
                 label=r"Generic 2-body $V_2 = Z_0 Z_1$ [$O(|\varepsilon|)$]", zorder=5)
    eps_ref = np.linspace(0.02, 0.55, 100)
    ax2.semilogy(eps_ref, 0.5 * eps_ref, "--", color=C_VERMILION, lw=1.0, alpha=0.75,
                 label=r"Exact 1st-order slope $\frac{1}{2}|\varepsilon|$", zorder=4)
    ax2.semilogy(eps[1:], d1_0p[1:], "o-", color=C_BLUE, markersize=4.6, lw=1.5,
                 label=r"1-body $V_1 = Z_0$ [$O(\varepsilon^2)$]", zorder=4)
    c_q = p1["nc1_asymptotic_scaling"][-1]["V1_Z0_D_over_eps2"]
    ax2.semilogy(eps_ref, c_q * (eps_ref ** 2), ":", color=C_BLUE, lw=1.1, alpha=0.8,
                 label=r"Asymptotic quadratic $\approx 0.19\,\varepsilon^2$", zorder=3)
    ax2.scatter([0.0], [max(d1_0p[0], 1e-16)], marker="*", s=115, color=C_GREEN, edgecolor=C_DARK, lw=0.6, zorder=6,
                label=r"Exact $\mathcal{L}_6^{(2)}$ ($\varepsilon = 0$: $\sim 10^{-16}$)")

    v2_35 = p1["nc1_broken_S3_V2_0plus_pair_delta_NL"]
    v1_35 = p1["nc1_broken_S3_V1_0plus_pair_delta_NL"]
    nc_box = (
        "Controls on $(2,4) \\in U(8)$ [pair $(|0\\rangle, |+\\rangle)$]:\n"
        f"• NC1 ($V_2=Z_0Z_1$, $\\varepsilon=0.35$): $D_{{\\mathrm{{tr}}}} = {v2_35:.4f}$ [$O(|\\varepsilon|)$]\n"
        f"• NC1 ($V_1=Z_0$, $\\varepsilon=0.35$): $D_{{\\mathrm{{tr}}}} = {v1_35:.4f}$ [$O(\\varepsilon^2)$]\n"
        "• NC2 ($A_1\\!\\leftrightarrow\\!A_2$ sym.): $\\dim\\mathcal{C}_A: 1 \\to 2$\n"
        "• NC3 ($e^{i\\phi_0}\\!\\in\\!\\mathrm{Spec}\\,U_{(2,1)}, Q\\!\\neq\\!0$): $\\dim\\mathcal{C}_A = 1$,\n"
        "   mixed nullity $= 1$, pure-state nullity: $1 \\to 4$"
    )
    ax2.text(
        0.10, 0.04, nc_box, transform=ax2.transAxes,
        fontsize=6.9, va="bottom", ha="left",
        bbox={"boxstyle": "round,pad=0.30", "facecolor": "#F8F9FA", "edgecolor": C_DARK, "lw": 0.7},
    )

    ax2.set_xlim(-0.03, 0.59)
    ax2.set_ylim(5e-17, 6e-1)
    ax2.set_xlabel(r"$S_3$-breaking perturbation strength $\varepsilon$")
    ax2.set_ylabel(r"Pair midpoint output defect $D_{\mathrm{tr}}(\varepsilon)$")
    ax2.set_title("(b) Perturbation scaling ($O(|\\varepsilon|)$ vs. $O(\\varepsilon^2)$) & NC1\u2013NC3")
    ax2.grid(True, linestyle=":", alpha=0.35)
    ax2.legend(loc="center right", bbox_to_anchor=(0.99, 0.54), frameon=True, framealpha=0.95, fontsize=6.9)

    fig.tight_layout(w_pad=2.0)
    fig.savefig(fig_dir / "fig2_certification_and_controls.pdf", bbox_inches="tight")
    fig.savefig(fig_dir / "fig2_certification_and_controls.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig3(data: dict, fig_dir: Path) -> None:
    """Fig 3: (a) Schur-Weyl unit-circle spectral no-resonance vs NC3; (b) 7-class invariant fingerprint."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.25), gridspec_kw={"width_ratios": [0.95, 1.15]})

    p1 = data["part1_L6_k2_2x4_U8"]
    p2 = data["part2_L6_k2_3x9_U27"]
    p3 = data["part3_L6_k3_2x8_U16"]
    p4 = data["part4_composite_L1_x_L6_4x16_U64"]
    bench = data["part5_taxonomy_and_shadow"]["class_benchmarks"]

    # --- Panel (a): Unit-circle spectrum of V_(3) vs U_(2,1) ---
    th = np.linspace(0, 2 * math.pi, 300)
    ax1.plot(np.cos(th), np.sin(th), "-", color="#CCCCCC", lw=1.0, zorder=1)
    ax1.axhline(0, color="#E0E0E0", lw=0.7, zorder=0)
    ax1.axvline(0, color="#E0E0E0", lw=0.7, zorder=0)

    sw = p1["schur_weyl_blocks"]
    z_sym = complex(*sw["phase_sym_V3_re_im"])
    z_e1 = complex(*sw["U21_eigs_re_im"][0])
    z_e2 = complex(*sw["U21_eigs_re_im"][1])

    # Certified L6^(2) (2,4)
    ax1.scatter([z_sym.real], [z_sym.imag], marker="*", s=155, color=C_BLUE, edgecolor=C_DARK, lw=0.7, zorder=6,
                label=r"Certified $e^{i\phi_0}$ on $V_{(3)}$")
    ax1.scatter([z_e1.real, z_e2.real], [z_e1.imag, z_e2.imag], marker="o", s=68, color=C_SKY, edgecolor=C_DARK, lw=0.8, zorder=5,
                label=r"Certified $\mathrm{Spec}(U_{(2,1)})$")
    # Gap line from z_sym to closest eigenvalue z_e1
    d1, d2 = abs(z_sym - z_e1), abs(z_sym - z_e2)
    z_near = z_e1 if d1 < d2 else z_e2
    ax1.plot([z_sym.real, z_near.real], [z_sym.imag, z_near.imag], "--", color=C_BLUE, lw=1.1, zorder=4)
    mid = 0.5 * (z_sym + z_near)
    ax1.text(mid.real - 0.12, mid.imag + 0.18, r"$\delta_{\mathrm{res}} = 1.682$",
             fontsize=8.0, color=C_BLUE, fontweight="bold")

    # Resonant negative control NC3: z_sym = 1, U21 eigs = {1, e^{1.3i}}
    z_r1 = 1.0 + 0.0j
    z_r2 = np.exp(1.3j)
    ax1.scatter([z_r1.real], [z_r1.imag], marker="X", s=105, color=C_VERMILION, edgecolor=C_DARK, lw=0.7, zorder=7,
                label=r"NC3 collision: $e^{i\phi_0}\!=\!\mu_1\!=\!1$")
    ax1.scatter([z_r2.real], [z_r2.imag], marker="d", s=56, color=C_ORANGE, edgecolor=C_DARK, lw=0.7, zorder=5,
                label=r"NC3 second eig. $\mu_2 = e^{1.3i}$")

    ax1.annotate(r"pure nullity $= 4$" + "\n" + r"($\delta_{\mathrm{res}} = 0$)",
                 xy=(1.0, 0.0), xytext=(0.15, -0.52),
                 fontsize=7.6, color=C_VERMILION, fontweight="bold",
                 arrowprops={"arrowstyle": "->", "color": C_VERMILION, "lw": 0.9})

    ax1.set_aspect("equal", adjustable="box")
    ax1.set_xlim(-1.35, 1.38)
    ax1.set_ylim(-1.32, 1.35)
    ax1.set_xlabel(r"$\mathrm{Re}(\lambda)$")
    ax1.set_ylabel(r"$\mathrm{Im}(\lambda)$")
    ax1.set_title("(a) Schur\u2013Weyl spectral no-resonance in $U(8)$")
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.0)

    # --- Panel (b): 2D Non-Intersection Fingerprint (smin(U^{T_S}) vs max FP purity) ---
    # Shade forbidden/boundary reference lines
    ax2.axvline(0.0, color=C_PURPLE, linestyle=":", lw=1.1, alpha=0.8)
    ax2.axvline(1.0, color=C_GRAY, linestyle=":", lw=1.1, alpha=0.8)
    ax2.axhline(0.125, color=C_ORANGE, linestyle="--", lw=1.0, alpha=0.85)
    ax2.text(0.56, 0.145, r"$\mathcal{L}_5$ ceiling on $(4,16)$: $1/8$", fontsize=7.3, color="#A86600")

    # Plot representatives directly from verified JSON
    p6_sym = data["part6_structural_extensions_and_counterexamples"]["dim6_symmetric_subspace_2x3"]
    pts = [
        (bench["L1_AME43_3x3"]["smin_U_TS"], bench["L1_AME43_3x3"]["fp_purity_pure_in"], r"$\mathcal{L}_1\ (3,3)$", C_GRAY, "s", (-46, 12)),
        (bench["L2ext_2x2"]["smin_U_TS"], bench["L2ext_2x2"]["fp_purity_pure_in"], r"$\mathcal{L}_2^{\mathrm{ext}}\ (2,2)$", C_GRAY, "P", (-28, -20)),
        (bench["L4_nested_2x4"]["smin_U_TS"], bench["L4_nested_2x4"]["fp_purity_pure_in"], r"$\mathcal{L}_4\ (2,4)$", C_PURPLE, "v", (8, -4)),
        (bench["L5_rect_4x8"]["smin_U_TS"], bench["L5_rect_4x8"]["fp_purity_pure_in"], r"$\mathcal{L}_5\ (4,8)$", C_ORANGE, "s", (8, -8)),
        (bench["L5_sq_6x6"]["smin_U_TS"], bench["L5_sq_6x6"]["fp_purity_pure_in"], r"$\mathcal{L}_5\ (6,6)$", C_ORANGE, "s", (-56, 8)),
        (p6_sym["smin_smax_U_TS"][0], p6_sym["max_fp_purity"], r"$\mathrm{Sym}^2\ (2,3)$", "#882255", "*", (-48, -24)),
        (p1["not_L1_smin_smax_U_TS"][0], p1["not_L4_L5_max_fp_purity"], r"$\mathcal{L}_6^{(2)}\ (2,4),(3,9)$", C_BLUE, "o", (-24, -34)),
        (p3["not_L1_smin_smax_U_TS"][0], p3["not_L4_L5_max_fp_purity"], r"$\mathcal{L}_6^{(3)}\ (2,8)$", C_SKY, "^", (8, -10)),
        (p4["not_L1_smin_smax_U_TS"][0], p4["not_L5_max_fp_purity_vs_L5_ceiling"][0], r"$\mathcal{L}_1\!\otimes\!\mathcal{L}_6^{(2)}\ (4,16)$", C_GREEN, "D", (-38, 13)),
    ]
    for x, y, lbl, col, mk, ofs in pts:
        sz = 115 if mk == "*" else 70
        ax2.scatter([x], [y], marker=mk, s=sz, color=col, edgecolor=C_DARK, lw=0.7, zorder=5)
        ax2.annotate(lbl, (x, y), xytext=ofs, textcoords="offset points", fontsize=7.5, color=C_DARK,
                     fontweight="bold" if ("6" in lbl or "Sym" in lbl) else "normal")

    ax2.annotate(r"$\mathcal{L}_4$: $\sigma_{\min}(U^{T_S})\!=\!0$", (0.0, 0.72), xytext=(0.04, 0.72),
                 fontsize=7.3, color=C_PURPLE, style="italic")
    ax2.annotate(r"$\mathcal{L}_1$: $\sigma_{\min}\!=\!1$", (1.0, 0.72), xytext=(0.80, 0.72),
                 fontsize=7.3, color=C_GRAY, style="italic")

    ax2.set_xlim(-0.08, 1.08)
    ax2.set_ylim(0.05, 1.12)
    ax2.set_xlabel(r"Partial-transpose minimum singular value $\sigma_{\min}(U^{T_S})$")
    ax2.set_ylabel(r"Max fixed-point purity $\max_\rho \mathrm{Tr}[\sigma_A(\rho)^2]$")
    ax2.set_title(r"(b) Representative witnesses in $(\sigma_{\min}(U^{T_S}), \max\mathrm{Tr}(\sigma_A^2))$")
    ax2.grid(True, linestyle=":", alpha=0.35)

    fig.tight_layout(w_pad=2.0)
    fig.savefig(fig_dir / "fig3_spectral_and_tower_structure.pdf", bbox_inches="tight")
    fig.savefig(fig_dir / "fig3_spectral_and_tower_structure.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    configure_style()
    root = Path(__file__).resolve().parent.parent
    data = json.loads((root / "results" / "verification_report.json").read_text(encoding="utf-8"))
    fig_dir = root / "paper" / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    make_fig1(data, fig_dir)
    make_fig2(data, fig_dir)
    make_fig3(data, fig_dir)
    print("FIGURES_GENERATED=3")


if __name__ == "__main__":
    main()
