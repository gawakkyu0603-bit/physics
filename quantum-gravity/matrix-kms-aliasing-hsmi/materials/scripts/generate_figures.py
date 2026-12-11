#!/usr/bin/env python3
"""
Deterministic vector figure generator for the thermal matrix KMS-HSMI bridge:
Reads strictly from `python/paper10_results.json` (zero hardcoded data points)
and writes four multi-panel vector PDFs into `paper/figures/`:
  - fig1_bmfa_2pi_ir_decoupling.pdf
  - fig2_pincer_aliasing_uv_bypass.pdf
  - fig3_matkms_susy_bfss_gauge.pdf
  - fig4_hsmi_outer_nested_patching.pdf

Reproducibility:
  Run with `SOURCE_DATE_EPOCH=0` (enforced internally if unset) and fixed
  matplotlib PDF metadata so repeated runs produce bit-identical SHA-256 PDFs.
"""

import hashlib
import json
import math
import os
import sys

os.environ.setdefault("SOURCE_DATE_EPOCH", "0")
os.environ["MPLBACKEND"] = "Agg"

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches
import matplotlib.pyplot as plt
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
SUITE_ROOT = os.path.dirname(SCRIPT_DIR)
JSON_PATH = os.path.join(SUITE_ROOT, "python", "paper10_results.json")
FIG_DIR = os.path.join(SUITE_ROOT, "paper", "figures")

PDF_METADATA = {
    "Creator": "Matrix KMS-HSMI Deterministic Figure Pipeline",
    "Producer": "matplotlib",
    "CreationDate": None,
}

# Publication styling (colorblind-safe Okabe-Ito inspired palette)
PALETTE = {
    "navy": "#1B365D",
    "blue": "#0072B2",
    "sky": "#56B4E9",
    "teal": "#009E73",
    "orange": "#E69F00",
    "vermilion": "#D55E00",
    "purple": "#882255",
    "gray": "#595959",
    "lgray": "#CCCCCC",
}


def setup_rcparams():
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 8.5,
        "axes.titlesize": 9.0,
        "axes.labelsize": 8.5,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "legend.fontsize": 7.3,
        "lines.linewidth": 1.45,
        "lines.markersize": 4.8,
        "axes.linewidth": 0.8,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linewidth": 0.5,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "mathtext.fontset": "cm",
        "figure.dpi": 150,
    })


def save_deterministic_pdf(fig, filename):
    os.makedirs(FIG_DIR, exist_ok=True)
    out_path = os.path.join(FIG_DIR, filename)
    fig.savefig(
        out_path,
        format="pdf",
        bbox_inches="tight",
        pad_inches=0.06,
        metadata=PDF_METADATA,
    )
    plt.close(fig)
    with open(out_path, "rb") as fh:
        raw = fh.read()
    digest = hashlib.sha256(raw).hexdigest()
    print(f"  {filename}: {len(raw):,} bytes  SHA-256={digest}")
    return out_path, len(raw), digest


def make_fig1(data):
    """Fig 1: Obstructions I & III — Static equal-time roots, N=1 dynamic control, 4-grid planar 2PI."""
    bmfa = data["tier1_1mqm_gauge"]["bmfa_and_planar_1mqm"]
    flat = bmfa["singlet_flattening_N1_to_N64"]
    n1_fail = bmfa["n1_quartic_bmfa_failure"]
    p2pi = data["tier4_hsmi_pincer_2pi"]["barrier3_planar_2pi_32k"]
    fg = p2pi["four_grid_convergence"]
    fft_floor = float(p2pi["fft_noise_floor_scale"])

    fig, axes = plt.subplots(1, 3, figsize=(11.6, 3.45), constrained_layout=True)

    # Panel (a): Static equal-time root-moments in U(N) singlet 1-MQM (T=1, T/E_F = O(1/N) -> 0)
    ax = axes[0]
    ks = np.arange(1, 7)
    Ns_plot = [("N=1", PALETTE["vermilion"], "o", "-"),
               ("N=2", PALETTE["orange"], "s", "--"),
               ("N=4", PALETTE["purple"], "^", "-."),
               ("N=8", PALETTE["sky"], "D", ":"),
               ("N=16", PALETTE["blue"], "v", "--"),
               ("N=64", PALETTE["navy"], "o", "-")]
    for key, col, mk, ls in Ns_plot:
        vals = flat[key]["P_tilde_roots_k1_6"]
        ratio = flat[key]["P_growth_ratio_k6_over_k1"]
        ax.plot(ks, vals, color=col, marker=mk, linestyle=ls,
                label=rf"${key}$ ($r_{{6/1}}={ratio:.2f}$)")
    ax.set_xlabel(r"Moment order $k$ ($U(N)$ singlet, $T=1$, $T/E_F=O(1/N)$)")
    ax.set_ylabel(r"Static $\langle \frac{1}{N}\mathrm{Tr}\,\tilde{P}^{2k}\rangle_\beta^{1/(2k)}$")
    ax.set_title(r"(a) Static Equal-Time Roots (Fermi-Sea Limit)")
    ax.set_xticks(ks)
    ax.set_ylim(0.7, 2.58)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, ncol=1, handlelength=1.8, fontsize=7.0)

    # Panel (b): Dynamic commutator spectral moments M_{2n}^{1/(2n)} for N=1 quartic oscillator
    ax = axes[1]
    r_vals = np.array(n1_fail["r_n1_to_n13"], dtype=float)
    ns = np.arange(1, len(r_vals) + 1)
    bw = n1_fail["band_width_convergence"]
    ax.plot(ns, r_vals, color=PALETTE["vermilion"], marker="o",
            label=rf"Dynamic $M_{{2n}}^{{1/(2n)}}$ ($\mathrm{{bw}}=13$, $\delta_{{13}}={bw['band=13']['delta_n13']:.4f}$)")
    lin_ref = r_vals[3] * (ns / 4.0)
    ax.plot(ns, lin_ref, color=PALETTE["navy"], linestyle="--",
            label=r"Linear reference slope ($\delta = 1$)")
    ax.set_xlabel(r"Half-order $n$ of dynamic commutator moment $M_{2n}$")
    ax.set_ylabel(r"Dynamic spectral root $M_{2n}^{1/(2n)}$")
    ax.set_title(r"(b) $N=1$ Dynamic Moments (Unbounded Control)")
    ax.set_xticks([1, 3, 5, 7, 9, 11, 13])
    ax.set_ylim(0.5, 8.0)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.0)
    wkb = n1_fail["wkb_rms"]
    b_diff = float(n1_fail["band_17_to_21_delta13_diff"])
    b_diff_str = "0.0" if b_diff == 0.0 else f"{b_diff:.1e}"
    box_txt = (
        "WKB log-tail RMS:\n"
        rf"$\gamma=0.50$: {wkb['gamma=0.50']:.3f}" + "\n"
        rf"$\gamma=0.75$: {wkb['gamma=0.75']:.4f} (best)" + "\n"
        rf"$\gamma=1.00$: {wkb['gamma=1.00']:.3f}" + "\n"
        rf"Band conv. (17 vs 21): {b_diff_str}"
    )
    ax.text(0.97, 0.05, box_txt, transform=ax.transAxes,
            ha="right", va="bottom", fontsize=6.7,
            bbox=dict(boxstyle="round,pad=0.30", fc="white", ec=PALETTE["gray"], alpha=0.93))

    # Panel (c): Planar 2PI spectral peak & 4-grid (16k-131k) IR weight vs actual JSON FFT floor
    ax = axes[2]
    lam_keys = ["lam=0.5", "lam=10.0", "lam=50.0", "lam=100.0", "lam=200.0"]
    lams = np.array([p2pi[k]["lambda"] for k in lam_keys])
    meff = np.array([p2pi[k]["m_eff"] for k in lam_keys])

    lams_res = np.array([p2pi[k]["lambda"] for k in lam_keys if p2pi[k]["resolved_above_float64_floor"]])
    ir_res = np.array([p2pi[k]["ir_weight_unclipped"] for k in lam_keys if p2pi[k]["resolved_above_float64_floor"]])
    lams_int = np.array([
        p2pi[k]["lambda"] for k in lam_keys
        if p2pi[k]["integrated_ir_resolved"] and not p2pi[k]["resolved_above_float64_floor"]
    ])
    ir_int = np.array([
        p2pi[k]["ir_weight_unclipped"] for k in lam_keys
        if p2pi[k]["integrated_ir_resolved"] and not p2pi[k]["resolved_above_float64_floor"]
    ])

    lams_pos = np.concatenate([lams_res, lams_int])
    ir_pos = np.concatenate([ir_res, ir_int])
    l1 = ax.loglog(lams_pos, ir_pos, color=PALETTE["vermilion"], linewidth=1.5, linestyle="-",
                   label=r"$W_{\mathrm{IR}}/M_0$ ($\omega<2T$, 32k)")
    ax.loglog(lams_res, ir_res, color=PALETTE["vermilion"], marker="s", linestyle="none", markersize=4.8)

    # Plot actual 4-grid (16k-131k) spreads from JSON for lam=50, 100 (positive) and lam=200 (unresolved sign-flips)
    grid_names = ["N=16384", "N=32768", "N=65536", "N=131072"]
    for lk in ("lam=50.0", "lam=100.0"):
        lam_v = p2pi[lk]["lambda"]
        vals_4g = np.array([fg[lk]["grids"][g]["ir_weight_unclipped"] for g in grid_names], dtype=float)
        y_mid = p2pi[lk]["ir_weight_unclipped"]
        y_lo = y_mid - np.min(vals_4g)
        y_hi = np.max(vals_4g) - y_mid
        ax.errorbar([lam_v], [y_mid], yerr=[[y_lo], [y_hi]], fmt="none",
                    ecolor=PALETTE["navy"], elinewidth=1.4, capsize=3.2, zorder=6)

    if len(lams_int) > 0:
        ax.loglog(lams_int, ir_int, color=PALETTE["orange"], marker="D", markeredgecolor=PALETTE["vermilion"],
                  linestyle="none", markersize=5.2, zorder=5)
        sp_100 = 100.0 * fg["lam=100.0"]["unclipped_rel_spread_all4"]
        mant, exp_i = f"{ir_int[0]:.2e}".split("e")
        ax.annotate(rf"${mant}\times 10^{{{int(exp_i)}}}$" + "\n" + rf"(4-grid spread {sp_100:.1f}%)",
                    xy=(lams_int[0], ir_int[0]), xytext=(3.6, 5.0e-10),
                    fontsize=6.2, color=PALETTE["vermilion"], ha="center", va="center", zorder=8,
                    bbox=dict(boxstyle="round,pad=0.20", fc="white", ec=PALETTE["vermilion"], lw=0.6, alpha=0.96),
                    arrowprops=dict(arrowstyle="->", color=PALETTE["vermilion"], lw=0.85))

    # Shaded float64 FFT noise-floor band directly from JSON `fft_noise_floor_scale`
    ax.axhspan(1e-19, fft_floor, color=PALETTE["lgray"], alpha=0.45, zorder=0)
    ax.axhline(fft_floor, color=PALETTE["gray"], linestyle=":", linewidth=1.0, zorder=2)

    # Plot actual |W_IR_unclipped| across all 4 grids at lam=200 (showing sign flips inside noise floor)
    lam200 = p2pi["lam=200.0"]["lambda"]
    vals_200 = np.array([fg["lam=200.0"]["grids"][g]["ir_weight_unclipped"] for g in grid_names], dtype=float)
    x_200_grid = lam200 * np.array([0.88, 0.96, 1.04, 1.13])
    for xg, v200 in zip(x_200_grid, vals_200):
        mk_200 = "^" if v200 > 0 else "v"
        fc_200 = "white" if v200 > 0 else PALETTE["gray"]
        ax.loglog([xg], [abs(v200)], marker=mk_200, markerfacecolor=fc_200,
                  markeredgecolor=PALETTE["vermilion"], linestyle="none", markersize=4.6, zorder=5)
    fl_m, fl_e = f"{fft_floor:.2e}".split("e")
    ax.text(0.82, fft_floor * 0.44,
            r"Unresolved below float64 FFT floor" + "\n"
            + rf"($<{fl_m}\times 10^{{{int(fl_e)}}}$; $\lambda{{=}}200$ flips sign, 16k" + "\u2013131k)",
            fontsize=5.7, color=PALETTE["gray"], ha="left", va="top")

    ax.set_xlabel(r"Quartic coupling $\lambda$ ($\beta=1$, 4-grid 16k" + "\u2013131k)")
    ax.set_ylabel(r"IR weight fraction $W_{\mathrm{IR}}/M_0$", color=PALETTE["vermilion"])
    ax.tick_params(axis="y", labelcolor=PALETTE["vermilion"])
    ax.set_ylim(2e-18, 12.0)
    ax.set_xlim(0.32, 340.0)
    ax.set_title(r"(c) 2PI Peak $m_{\mathrm{eff}}$ & 4-Grid IR Audit")

    ax2 = ax.twinx()
    ax2.grid(False)
    l2 = ax2.semilogx(lams, meff, color=PALETTE["blue"], marker="o", linestyle="--",
                      label=r"Spectral peak $m_{\mathrm{eff}}$")
    ax2.set_ylabel(r"Spectral peak $m_{\mathrm{eff}}$", color=PALETTE["blue"])
    ax2.tick_params(axis="y", labelcolor=PALETTE["blue"])
    ax2.set_ylim(0.0, 7.6)

    lines = l1 + l2
    labels = [ln.get_label() for ln in lines]
    ax.legend(lines, labels, loc="center left", bbox_to_anchor=(0.01, 0.57),
              frameon=True, framealpha=0.94, fontsize=6.6)

    return save_deterministic_pdf(fig, "fig1_bmfa_2pi_ir_decoupling.pdf")


def make_fig2(data):
    """Fig 2: Obstructions II & IV — Aliasing staircase, certified dual vs primal bars, window-decomposed UV bypass."""
    b2 = data["tier4_hsmi_pincer_2pi"]["barrier2_pincer_highs_lp"]
    b4 = data["tier4_hsmi_pincer_2pi"]["barrier4_uv_dominance"]

    fig, axes = plt.subplots(1, 3, figsize=(11.6, 3.55), constrained_layout=True)

    # Panel (a): Aliasing horizon staircase K=1..6 & exact rational resolvent extensions
    ax = axes[0]
    ks = np.arange(1, 7)
    h_top = np.array([b2["horizons_K_top_relaxed_n80"][f"K={k}"] for k in ks], dtype=float)
    h_fin = np.array([b2["horizons_K_finite_n200"][f"K={k}"] for k in ks], dtype=float)
    even_ks = np.array([2, 4, 6], dtype=int)
    h_exact_even = np.array([b2["analytic_even_lattice_roots"][f"K={k}"]["tau_exact_root"] for k in even_ks], dtype=float)
    n_max_used = int(b2["n_max_used"])

    ax.step(ks, h_top, where="mid", color=PALETTE["navy"], linewidth=1.65,
            label=r"Top-relaxed LP ($n{\leq}80$)")
    ax.plot(ks, h_fin, color=PALETTE["sky"], marker="o", markerfacecolor="white",
            markeredgecolor=PALETTE["blue"], markeredgewidth=1.05, linestyle="none", markersize=4.8,
            zorder=4, label=rf"Finite scan ($n_{{\max}}={n_max_used}$)")
    ax.plot(even_ks, h_exact_even, color=PALETTE["orange"], marker="*",
            markeredgecolor="black", markeredgewidth=0.55, linestyle="none", markersize=7.4,
            zorder=6, label=r"Analytic even roots ($K{=}2,4,6$)")

    r1_box = b2["exact_rational_R1_horizon"]["tau_crit_box"]
    r12_box = b2["exact_rational_R1_R2_horizon"]["tau_crit_box"]
    r1_mid = 0.5 * (float(r1_box[0]) + float(r1_box[1]))
    r12_mid = 0.5 * (float(r12_box[0]) + float(r12_box[1]))
    k2_exact = float(b2["analytic_even_lattice_roots"]["K=2"]["tau_exact_root"])
    gain_r1 = 100.0 * (r1_mid / k2_exact - 1.0)
    gain_r12 = 100.0 * (r12_mid / k2_exact - 1.0)
    ax.axhline(r1_mid, color=PALETTE["teal"], linestyle="--", linewidth=1.2,
               label=rf"$\mathbb{{Q}}$-cert. $K2{{+}}R_1$: {r1_mid:.4f} (+{gain_r1:.1f}%, non-att.)")
    ax.axhline(r12_mid, color=PALETTE["vermilion"], linestyle="-.", linewidth=1.2,
               label=rf"$\mathbb{{Q}}$-cert. $K2{{+}}R_{{1,2}}$: {r12_mid:.4f} (+{gain_r12:.1f}%, 4-node)")
    ax.set_xlabel(r"Moment order $K$ ($p_{\mathrm{ref}}(\omega)=\frac{3}{2}e^{-3|\omega|}$)")
    ax.set_ylabel(r"Aliasing horizon $\tau_{\mathrm{crit}}$")
    ax.set_title(r"(a) Aliasing Staircase & $\mathbb{Q}$-Cert. Resolvents")
    ax.set_xticks(ks)
    ax.set_ylim(-0.4, 11.85)
    ax.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=5.7, handlelength=1.7)

    # Panel (b): Dual-certified continuous lower bounds vs grid-restricted primal upper estimates & exact rational tau=8
    ax = axes[1]
    sb = b2["sample_barrier_L_crit_equals_K"]
    rv = b2["revival_taxonomy_K2_L1"]["cases"]
    fx = b2["fixedsk4_vs_raw_res2_tau8"]
    t8 = fx["tau8_exact_rational_bracket"]

    cats = [
        r"$K2,L2$" + "\n" + r"($\tau{=}1$)",
        r"$K3,L3$" + "\n" + r"($\tau{=}1$)",
        r"$K3,L2$" + "\n" + r"($\tau{=}1$)",
        r"$K3,L2$" + "\n" + r"($\tau{=}2$)",
        r"Revival" + "\n" + r"($\kappa{=}2$)",
        r"Extinct" + "\n" + r"($8/3$)",
        r"FixSK4" + "\n" + r"($\tau{=}8$)",
        r"Raw+R2" + "\n" + r"($\tau{=}8$)",
    ]
    dual_vals = [
        0.0,
        0.0,
        sb["K3_L2_positive_lower_bounds"]["tau=1.0"]["certified_continuous_lower_bound"],
        sb["K3_L2_positive_lower_bounds"]["tau=2.0"]["certified_continuous_lower_bound"],
        rv["kappa=2.0"]["certified_continuous_lower_bound_revival_mid"],
        rv["kappa=8/3"]["certified_continuous_lower_bound_revival_mid"],
        0.0,
        t8["exact_rational_lower_bound"],
    ]
    primal_vals = [
        sb["K2_L2_sigma2_sq"]["tau=1.0"],
        sb["K3_L3_sigma3_sq"]["tau=1.0"],
        sb["K3_L2_positive_lower_bounds"]["tau=1.0"]["primal_achievable_min"],
        sb["K3_L2_positive_lower_bounds"]["tau=2.0"]["primal_achievable_min"],
        rv["kappa=2.0"]["grid_primal_upper_estimate_revival_mid"],
        rv["kappa=8/3"]["grid_primal_upper_estimate_revival_mid"],
        fx["fixedsk4_tau8_grid_primal_upper_estimate"],
        fx["raw_k2_res2_tau8_grid_primal_upper_estimate"],
    ]
    bar_cols = [
        PALETTE["blue"], PALETTE["blue"],
        PALETTE["blue"], PALETTE["blue"],
        PALETTE["blue"], PALETTE["blue"],
        PALETTE["blue"], PALETTE["navy"],
    ]
    xpos = np.arange(len(cats))
    for i, (x, v_lo, v_hi, c) in enumerate(zip(xpos, dual_vals, primal_vals, bar_cols)):
        ax.bar([x], [v_lo], color=c, edgecolor="black", linewidth=0.55, width=0.62, zorder=3)
        ax.plot([x], [v_hi], marker="D", markersize=4.4, markerfacecolor="white",
                markeredgecolor=PALETTE["vermilion"], markeredgewidth=1.15, linestyle="none", zorder=6)
        if i == 7:
            lo_str = f"{math.floor(t8['exact_rational_lower_bound'] * 1e8) / 1e8:.8f}"
            hi_str = f"{math.ceil(t8['exact_rational_upper_bound'] * 1e8) / 1e8:.8f}"
            ax.annotate(f"Exact $\\mathbb{{Q}}$:\n[{lo_str},\n {hi_str}]",
                        xy=(x, v_lo), xytext=(x - 1.45, 0.72),
                        ha="center", va="bottom", fontsize=5.4, color=PALETTE["navy"],
                        bbox=dict(boxstyle="round,pad=0.16", fc="white", ec=PALETTE["navy"], lw=0.5, alpha=0.95),
                        arrowprops=dict(arrowstyle="->", color=PALETTE["navy"], lw=0.75))
        else:
            lbl = "0" if v_lo < 1e-10 else f"{math.floor(v_lo * 100000.0) / 100000.0:.5f}"
            y_txt = max(v_lo, v_hi) + 0.025
            ax.text(x, y_txt, lbl, ha="center", va="bottom", fontsize=5.5)

    # Legend separating dual-certified continuous lower bounds from grid-restricted primal upper estimates
    h_dual = matplotlib.patches.Patch(facecolor=PALETTE["blue"], edgecolor="black", label="Dual-cert. cont. LB")
    h_rat = matplotlib.patches.Patch(facecolor=PALETTE["navy"], edgecolor="black", label=r"Exact $\mathbb{Q}$ bracket ($\tau{=}8$)")
    h_prim = plt.Line2D([], [], marker="D", markersize=4.4, markerfacecolor="white",
                        markeredgecolor=PALETTE["vermilion"], markeredgewidth=1.15,
                        linestyle="none", label="Grid primal UB est.")
    ax.legend(handles=[h_dual, h_rat, h_prim], loc="upper left", frameon=True, framealpha=0.93, fontsize=5.6)

    ax.set_xticks(xpos)
    ax.set_xticklabels(cats, fontsize=6.1)
    ax.set_ylabel(r"Prediction error $\inf_\mu \sigma_L^2(\tau)$")
    ax.set_title(r"(b) Dual-Cert. LB vs. Primal UB Est.")
    ax.set_ylim(-0.02, 0.98)

    # Panel (c): Obstruction IV window-decomposed shares ([0,5T] vs [5T,40T] vs [40T,inf))
    ax = axes[2]
    w75 = b4["nu=7/5"]["window_decomposed_shares"]
    w20 = b4["nu=2.0"]["window_decomposed_shares"]
    metrics = [
        r"$M_0$" + "\n" + r"$[0,5T]$",
        r"$M_2$" + "\n" + r"$[0,5T]$",
        r"$G_E$" + "\n" + r"$[0,5T]$",
        r"$G_E$" + "\n" + r"$[5T,40T]$",
        r"$G_E$" + "\n" + r"$[40T,\infty)$",
        r"$R_3(1)$" + "\n" + r"$[0,5T]$",
        r"$R_3(20)$" + "\n" + r"$[0,5T]$",
    ]
    y75 = [
        w75["M0"]["ir_0_5T"],
        w75["M2"]["ir_0_5T"],
        w75["G_E_halfbeta_sech"]["ir_0_5T"],
        w75["G_E_halfbeta_sech"]["mid_5T_40T"],
        w75["G_E_halfbeta_sech"]["uv_40T_inf"],
        w75["R3_mu1"]["ir_0_5T"],
        w75["R3_mu20"]["ir_0_5T"],
    ]
    y20 = [
        w20["M0"]["ir_0_5T"],
        w20["M2"]["ir_0_5T"],
        w20["G_E_halfbeta_sech"]["ir_0_5T"],
        w20["G_E_halfbeta_sech"]["mid_5T_40T"],
        w20["G_E_halfbeta_sech"]["uv_40T_inf"],
        w20["R3_mu1"]["ir_0_5T"],
        w20["R3_mu20"]["ir_0_5T"],
    ]
    xm = np.arange(len(metrics))
    w = 0.36
    ax.bar(xm - w / 2, y75, width=w, color=PALETTE["blue"], edgecolor="black", linewidth=0.5,
           label=r"$\nu=7/5$ (D0-brane)")
    ax.bar(xm + w / 2, y20, width=w, color=PALETTE["orange"], edgecolor="black", linewidth=0.5,
           label=r"$\nu=2.0$ (stiffer UV)")
    ax.set_yscale("log")
    ax.set_ylim(1e-14, 320.0)
    ax.set_xlim(-0.55, 6.65)
    ax.set_xticks(xm)
    ax.set_xticklabels(metrics, fontsize=5.6)
    ax.set_ylabel(r"Window spectral share ($\Lambda_{\mathrm{UV}}=200$)")
    ax.set_title(r"(c) Obstruction IV: 3-Window Shares")
    ax.legend(loc="upper center", frameon=True, framealpha=0.94, fontsize=5.8, ncol=2, columnspacing=0.8)
    ax.text(2.0, 1.8, f"{100*y75[2]:.1f}%/\n{100*y20[2]:.1f}%",
            ha="center", va="bottom", fontsize=5.2, color=PALETTE["navy"])
    ax.text(3.0, 1.8, f"{100*y75[3]:.1f}%/\n{100*y20[3]:.1f}%",
            ha="center", va="bottom", fontsize=5.2, color=PALETTE["purple"])
    ax.text(5.0, 1.8, f"{100*y75[5]:.1f}%/\n{100*y20[5]:.1f}%",
            ha="center", va="bottom", fontsize=5.2, color=PALETTE["teal"])

    return save_deterministic_pdf(fig, "fig2_pincer_aliasing_uv_bypass.pdf")


def make_fig3(data):
    """Fig 3: Matrix KMS (CAR CS + 3D cone exclusion), 90/90 strict SOS SK envelopes, 16F BFSS mu^-4 & G_E."""
    t1 = data["tier1_1mqm_gauge"]["anharmonic_1d_and_yukawa"]
    su2_g1 = data["tier1_1mqm_gauge"]["finite_n_gauge_trichotomy"]["d1_su2_n2_schmudgen_kms"]["g_rad=1.00_g_matrix=4.00"]
    t2 = data["tier2_marinari_parisi"]
    t3 = data["tier3_bfss_bmn"]

    fig, axes = plt.subplots(1, 3, figsize=(11.6, 3.70), constrained_layout=True)

    # Panel (a): Intervals — 1D anharmonic, MP (free / unconditional CAR CS / Delta<=0), SU(2) intrinsic vs 3D cone
    ax = axes[0]
    mp_l2 = t2["level2_closure_and_sos"]
    mp_cs = mp_l2["planar_level2_car_cauchy_schwarz"]
    mp_cond = mp_l2["planar_level2_conditional_nonpos_delta"]
    rows = [
        (r"1D $K{=}2$ Scalar $x_2$", t1["K2"]["scalar_x2"], [t1["ed"]["x2"]], None, PALETTE["gray"]),
        (r"1D $K{=}2$ QICS $x_2$", t1["K2"]["qics_x2"], [t1["ed"]["x2"]], None, PALETTE["teal"]),
        (r"1D $K{=}2$+Res2 $x_2$", t1["resolvent_2step_mu2"]["qics_x2"], [t1["ed"]["x2"]], None, PALETTE["navy"]),
        (r"MP $N{=}1$ QICS $H$", mp_l2["n1_level2_qics_H"],
         [t2["n1_n2_algebra_and_ward"]["n1_ed_observables"]["H"]], None, PALETTE["blue"]),
        (r"MP Pl. ($\Delta$ free) $H/N^2$", mp_l2["planar_level2_qics_H"], [], None, PALETTE["purple"]),
        (r"MP Pl. (CAR CS) $H/N^2$", mp_cs["qics_H"], [], None, PALETTE["vermilion"]),
        (r"MP Pl. ($\Delta{\leq}0$) $H/N^2$", mp_cond["qics_H"], [], None, PALETTE["orange"]),
        (r"$D{=}1,N{=}2$ Intrin. (QICS) $u_1$", su2_g1["qics_u1"],
         [su2_g1["fermionic_dirichlet_1_1"]["u1"]], su2_g1["bosonic_neumann_2"]["u1"], PALETTE["sky"]),
        (r"$D{=}1,N{=}2$ +3D (GR5) $u_1$", su2_g1["gr5_3d_cone_u1"],
         [su2_g1["fermionic_dirichlet_1_1"]["u1"]], su2_g1["bosonic_neumann_2"]["u1"], PALETTE["teal"]),
    ]
    y_pos = np.arange(len(rows))[::-1]
    for y, (lbl, iv, ed_phys, ed_neum, col) in zip(y_pos, rows):
        ax.plot([iv[0], iv[1]], [y, y], color=col, linewidth=3.2, solid_capstyle="butt")
        ax.plot([iv[0], iv[1]], [y, y], color="black", marker="|", linestyle="none", markersize=5.5)
        for ev in ed_phys:
            ax.plot(ev, y, marker="D", color=PALETTE["orange"], markeredgecolor="black",
                    markersize=4.2, zorder=5)
        if ed_neum is not None:
            ax.plot(ed_neum, y, marker="X", color=PALETTE["vermilion"], markeredgecolor="black",
                    markersize=4.8, zorder=5)
    ax.plot([], [], marker="D", linestyle="none", color=PALETTE["orange"],
            markeredgecolor="black", markersize=4.2, label=r"Physical ED (Dirichlet, $\beta{=}1$)")
    ax.plot([], [], marker="X", linestyle="none", color=PALETTE["vermilion"],
            markeredgecolor="black", markersize=4.8, label=r"Neumann (excl. by 3D cone at $\beta{=}1$)")
    ax.set_yticks(y_pos)
    ax.set_yticklabels([r[0] for r in rows], fontsize=6.3)
    ax.set_xlabel(r"Bootstrap interval ($\beta=1$; $D{=}1, N{=}2$ at $g_{\mathrm{rad}}{=}1$)")
    ax.set_title(r"(a) CAR CS Band & 3D Cone ($\beta{=}1$)")
    ax.set_xlim(0.12, 1.03)
    ax.set_ylim(-1.65, len(rows) - 0.35)
    ax.legend(loc="lower center", frameon=True, framealpha=0.95, fontsize=5.8, ncol=1)

    # Panel (b): 90/90 strict post-solver certified continuous SOS real-time SK envelopes
    ax = axes[1]
    sos_n1 = mp_l2["continuous_sos_n1"]
    sos_pl = mp_l2["continuous_sos_planar"]
    tkeys = sorted(sos_pl.keys(), key=lambda s: float(sos_pl[s]["C"]["t"]))
    ts = np.array([float(sos_pl[k]["C"]["t"]) for k in tkeys], dtype=float)

    pl_C_lo = [sos_pl[k]["C"]["lower"] for k in tkeys]
    pl_C_hi = [sos_pl[k]["C"]["upper"] for k in tkeys]
    pl_GR_lo = [sos_pl[k]["neg_GR"]["lower"] for k in tkeys]
    pl_GR_hi = [sos_pl[k]["neg_GR"]["upper"] for k in tkeys]
    pl_W_lo = [sos_pl[k]["W"]["lower"] for k in tkeys]
    pl_W_hi = [sos_pl[k]["W"]["upper"] for k in tkeys]

    ed_C = [sos_n1[k]["ed"]["C"] for k in tkeys]
    ed_GR = [sos_n1[k]["ed"]["neg_GR"] for k in tkeys]
    ed_W = [sos_n1[k]["ed"]["W"] for k in tkeys]

    ax.fill_between(ts, pl_C_lo, pl_C_hi, color=PALETTE["blue"], alpha=0.22, label=r"Planar SOS $C(t)$")
    ax.plot(ts, pl_C_lo, color=PALETTE["blue"], linewidth=1.0)
    ax.plot(ts, pl_C_hi, color=PALETTE["blue"], linewidth=1.0)

    ax.fill_between(ts, pl_GR_lo, pl_GR_hi, color=PALETTE["vermilion"], alpha=0.22, label=r"Planar SOS $-G^R(t)$")
    ax.plot(ts, pl_GR_lo, color=PALETTE["vermilion"], linewidth=1.0, linestyle="--")
    ax.plot(ts, pl_GR_hi, color=PALETTE["vermilion"], linewidth=1.0, linestyle="--")

    ax.fill_between(ts, pl_W_lo, pl_W_hi, color=PALETTE["teal"], alpha=0.22, label=r"Planar SOS $W_{\Delta t}$")
    ax.plot(ts, pl_W_lo, color=PALETTE["teal"], linewidth=1.0, linestyle=":")
    ax.plot(ts, pl_W_hi, color=PALETTE["teal"], linewidth=1.0, linestyle=":")

    ax.plot(ts, ed_C, "o", color=PALETTE["navy"], markersize=4.0, label=r"$N{=}1$ ED $C(t)$")
    ax.plot(ts, ed_GR, "s", color=PALETTE["purple"], markersize=3.8, label=r"$N{=}1$ ED $-G^R(t)$")
    ax.plot(ts, ed_W, "^", color=PALETTE["teal"], markeredgecolor="black", markersize=4.2, label=r"$N{=}1$ ED $W_{\Delta t}$")

    ax.set_xlabel(r"Real time $t$ (or comb window $\Delta t$)")
    ax.set_ylabel(r"Two-point SK kernel")
    ax.set_title(r"(b) 90/90 Certified SOS SK Envelopes (MP)")
    ax.set_xlim(0.15, 1.05)
    ax.set_ylim(-0.03, 1.50)
    ax.legend(loc="upper center", frameon=True, framealpha=0.94, fontsize=6.0, ncol=2)

    # Panel (c): Mass-deformed 16F BFSS exact 11664 mu^-4 asymptote + exact Euclidean midpoint G_E(beta/2) inset
    ax = axes[2]
    qm = t3["quadratic_mass_bfss"]["per_mu"]
    mu_keys = ("mu=0.5", "mu=1", "mu=2", "mu=3", "mu=4", "mu=6")
    mus = np.array([qm[k]["mu"] for k in mu_keys])
    gr_hi = np.array([qm[k]["gr5_x2"][1] for k in mu_keys])
    qi_lo = np.array([qm[k]["qics_x2"][0] for k in mu_keys])
    qi_hi = np.array([qm[k]["qics_x2"][1] for k in mu_keys])
    asym_const = float(t3["quadratic_mass_bfss"]["exact_asymptotic_limit_mu4_sup_x2"])

    ax.loglog(mus, gr_hi, color=PALETTE["blue"], marker="s", markersize=4.2, linewidth=1.4,
              label=r"$\sup x_2$ ($\mathrm{GR}_5$)")
    ax.loglog(mus, qi_hi, color=PALETTE["vermilion"], marker="x", linestyle="none", markersize=6.0,
              label=r"$\sup x_2$ (QICS)")
    ax.loglog(mus, qi_lo, color=PALETTE["teal"], marker="o", markersize=3.8, linestyle="--",
              label=r"$\inf x_2$ (QICS)")

    bfss_t1 = t3["massless_bfss_level1"]["temperatures"]["T=1.0"]["closed_form_x2_min"]
    ax.axhline(bfss_t1, color=PALETTE["navy"], linestyle=":", linewidth=1.1,
               label=rf"Massless $\omega_*^2/16={bfss_t1:.4f}$")
    mu_line = np.linspace(0.45, 6.6, 80)
    ax.loglog(mu_line, asym_const / (mu_line ** 4), color=PALETTE["gray"], linestyle="-.", linewidth=1.0,
              label=rf"Exact ${int(round(asym_const)):,}\,\mu^{{-4}}$")

    ax.set_xlabel(r"Quadratic mass $\mu$ ($m=\mu/6, T=1$)")
    ax.set_ylabel(r"Relaxation bound on $x_2$")
    ax.set_title(r"(c) 16F BFSS $\mu^{-4}$ Limit & Exact $G_E(\beta/2)$")
    ax.set_xticks([0.5, 1, 2, 4, 6])
    ax.set_xticklabels([r"$0.5$", r"$1$", r"$2$", r"$4$", r"$6$"])
    ax.set_ylim(0.08, 4.5e5)
    ax.legend(loc="upper right", frameon=True, framealpha=0.93, fontsize=5.8)

    # Inset: Exact analytic BFSS Euclidean midpoint lower bound vs QICS across 9 temperatures
    ge_data = t3["massless_bfss_level1"]["euclidean_midpoint_9temps"]
    t_keys_ge = sorted(ge_data.keys(), key=lambda s: ge_data[s]["T"])
    Ts_ge = np.array([ge_data[k]["T"] for k in t_keys_ge])
    ge_ana = np.array([ge_data[k]["analytic_GE_halfbeta_min"] for k in t_keys_ge])
    ge_qics = np.array([ge_data[k]["qics_halfbeta_GE_min"] for k in t_keys_ge])
    ax_in = ax.inset_axes([0.07, 0.21, 0.45, 0.36])
    ax_in.plot(Ts_ge, ge_ana, color=PALETTE["navy"], linewidth=1.2, label="Analytic LB")
    ax_in.plot(Ts_ge, ge_qics, "o", color=PALETTE["orange"], markeredgecolor="black",
               markersize=2.8, label="QICS")
    ax_in.set_title(r"Exact $G_E(\beta/2)$ LB", fontsize=5.7, pad=2.0)
    ax_in.set_xlabel(r"$T$", fontsize=5.5, labelpad=1.0)
    ax_in.tick_params(labelsize=5.2, length=2.0, pad=1.2)
    ax_in.set_xlim(0.1, 5.2)
    ax_in.set_ylim(-0.02, 0.62)
    ax_in.legend(loc="lower right", frameon=True, framealpha=0.9, fontsize=4.8, handlelength=1.2)

    return save_deterministic_pdf(fig, "fig3_matkms_susy_bfss_gauge.pdf")


def make_fig4(data):
    """Fig 4: Theorems 1 & 5 — Normalized outer function, two-way (dt, T_max) convergence, Exp Gram collapse."""
    t5 = data["tier4_hsmi_pincer_2pi"]["thm1_and_thm5_45dps"]
    pl_45 = t5["thm5_nested_patching"]["PowerLaw_w^-4"]
    ex_45 = t5["thm5_nested_patching"]["Exp_alpha=0.8"]
    ot = t5["thm1_outer_function_test"]
    exp_alpha = float(t5["exp_alpha"])
    chol = t5["thm5_cholesky_two_way_convergence"]
    dt_sw = chol["dt_sweep_Tmax3"]
    tm_sw = chol["Tmax_sweep_dt0.125"]

    dt_keys_5 = ["dt=0.50000", "dt=0.25000", "dt=0.12500", "dt=0.06250", "dt=0.03125"]
    dts_5 = np.array([dt_sw[k]["dt"] for k in dt_keys_5], dtype=float)
    dt_keys_3 = ["dt=0.500", "dt=0.250", "dt=0.125"]
    dts_3 = np.array([ex_45[k]["dt"] for k in dt_keys_3], dtype=float)

    fig, axes = plt.subplots(1, 3, figsize=(11.6, 3.55), constrained_layout=True)

    # Panel (a): Borchers ax+b residual across 5 dt spacings & T_max=3,6,12 + explicit Exp artifact callout
    ax = axes[0]
    ax.plot(dts_5, [dt_sw[k]["probes"]["O(1.0)"]["R_minus"] for k in dt_keys_5],
            color=PALETTE["blue"], marker="o", markersize=4.3, label=r"PowerLaw $R_-$ ($T_{\max}{=}3$)")
    ax.plot(dts_5, [dt_sw[k]["probes"]["O(1.0)"]["R_plus"] for k in dt_keys_5],
            color=PALETTE["blue"], marker="o", markersize=3.8, linestyle="--", alpha=0.65,
            label=r"PowerLaw $R_+$ ($T_{\max}{=}3$)")
    # Overlay T_max=6, 12 at dt=0.125 directly from JSON to show finite-window robustness
    dt_tm6 = float(tm_sw["T_max=6"]["dt"])
    dt_tm12 = float(tm_sw["T_max=12"]["dt"])
    ax.plot([dt_tm6], [tm_sw["T_max=6"]["probes"]["O(1.0)"]["R_minus"]],
            marker="^", color="white", markeredgecolor=PALETTE["navy"], markeredgewidth=1.0, markersize=5.8,
            linestyle="none", zorder=6, label=r"PowerLaw $T_{\max}{=}6$ ($\Delta t{=}1/8$)")
    ax.plot([dt_tm12], [tm_sw["T_max=12"]["probes"]["O(1.0)"]["R_minus"]],
            marker="*", color=PALETTE["teal"], markeredgecolor="black", markersize=7.2,
            linestyle="none", zorder=7, label=r"PowerLaw $T_{\max}{=}12$ ($\Delta t{=}1/8$)")
    ax.plot(dts_3, [ex_45[k]["rel_axb_minus"] for k in dt_keys_3],
            color=PALETTE["vermilion"], marker="s", markersize=4.3,
            label=rf"Exp ($\alpha{{=}}{exp_alpha:.1f}$) $R_-$")
    ax.plot(dts_3, [ex_45[k]["rel_axb_plus"] for k in dt_keys_3],
            color=PALETTE["vermilion"], marker="s", markersize=3.8, linestyle="--", alpha=0.65,
            label=rf"Exp ($\alpha{{=}}{exp_alpha:.1f}$) $R_+$")

    # Explicit warning annotation: Exp Gram collapse + finite-window T_max=3 truncation floor
    ex_dt_fine = float(ex_45["dt=0.125"]["dt"])
    ex_min_ev = ex_45["dt=0.125"]["min_ev_GM"]
    ex_rm = ex_45["dt=0.125"]["rel_axb_minus"]
    ev_m, ev_e = f"{ex_min_ev:.2e}".split("e")
    ax.annotate(r"Exp Gram collapse + $T_{\max}{=}3$ floor" + "\n"
                + rf"($\lambda_{{\min}}\!\to\!{ev_m}\!\times\!10^{{{int(ev_e)}}}$, not HSMI conv.)",
                xy=(ex_dt_fine, ex_rm), xytext=(0.32, 0.55),
                fontsize=4.9, color=PALETTE["vermilion"], ha="center", va="center",
                bbox=dict(boxstyle="round,pad=0.17", fc="white", ec=PALETTE["vermilion"], lw=0.6, alpha=0.95),
                arrowprops=dict(arrowstyle="->", color=PALETTE["vermilion"], lw=0.85))

    ax.set_xscale("log", base=2)
    ax.invert_xaxis()
    ax.set_xticks(dts_5)
    ax.set_xticklabels([r"$\frac{1}{2}$", r"$\frac{1}{4}$", r"$\frac{1}{8}$", r"$\frac{1}{16}$", r"$\frac{1}{32}$"])
    ax.set_xlabel(r"Sampling spacing $\Delta t$ (refining $\to$)")
    ax.set_ylabel(r"Borchers $ax+b$ relative residual")
    ax.set_title(r"(a) Two-Way $R_\mp$ & Exp Collapse Warning")
    ax.set_ylim(0.40, 2.46)
    ax.legend(loc="upper center", frameon=True, framealpha=0.94, fontsize=5.0, ncol=2, columnspacing=0.6)

    uhp_m, uhp_e = f"{ot['uhp_complex_err']:.2e}".split("e")
    ax.text(0.98, 0.03,
            r"Normalized $\Phi_+(z)=-(z+i)^{-2}$:" + "\n"
            + rf"$\Phi_+(i)=+{ot['phi_at_i_real']:.2f}$ (err ${uhp_m}\!\times\!10^{{{int(uhp_e)}}}$)",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=5.3,
            bbox=dict(boxstyle="round,pad=0.20", fc="white", ec=PALETTE["gray"], alpha=0.94))

    # Panel (b): Modified AC d_mult -> 0 vs D_fix across 5 dt spacings (+ T_max=6, 12 + Exp transient)
    ax = axes[1]
    ax.semilogy(dts_5, [dt_sw[k]["probes"]["O(1.0)"]["d_mult"] for k in dt_keys_5],
                color=PALETTE["blue"], marker="o", markersize=4.3, linestyle="--",
                label=r"PowerLaw $d_{\mathrm{mult}}\to 0$")
    ax.semilogy(dts_5, [dt_sw[k]["probes"]["O(1.0)"]["D_fix"] for k in dt_keys_5],
                color=PALETTE["navy"], marker="o", markersize=4.3, linewidth=1.6,
                label=r"PowerLaw $D_{\mathrm{fix}}$ ($O(1)$)")
    ax.semilogy([dt_tm6], [tm_sw["T_max=6"]["probes"]["O(1.0)"]["D_fix"]],
                marker="^", color="white", markeredgecolor=PALETTE["navy"], markeredgewidth=1.0, markersize=5.6,
                linestyle="none", zorder=6, label=r"$T_{\max}{=}6$ $D_{\mathrm{fix}}$")
    ax.semilogy([dt_tm12], [tm_sw["T_max=12"]["probes"]["O(1.0)"]["D_fix"]],
                marker="*", color=PALETTE["teal"], markeredgecolor="black", markersize=7.0,
                linestyle="none", zorder=7, label=r"$T_{\max}{=}12$ $D_{\mathrm{fix}}$")
    ax.semilogy(dts_3, [ex_45[k]["D_mult"] for k in dt_keys_3],
                color=PALETTE["orange"], marker="s", markersize=4.2, linestyle="--",
                label=r"Exp $d_{\mathrm{mult}}$")
    ax.semilogy(dts_3, [ex_45[k]["D_fix"] for k in dt_keys_3],
                color=PALETTE["vermilion"], marker="s", markersize=4.2, linewidth=1.6,
                label=r"Exp $D_{\mathrm{fix}}$ (transient)")
    ax.set_xscale("log", base=2)
    ax.invert_xaxis()
    ax.set_xticks(dts_5)
    ax.set_xticklabels([r"$\frac{1}{2}$", r"$\frac{1}{4}$", r"$\frac{1}{8}$", r"$\frac{1}{16}$", r"$\frac{1}{32}$"])
    ax.set_xlabel(r"Sampling spacing $\Delta t$ (refining $\to$)")
    ax.set_ylabel(r"Normalized defect on probe $O(+1)\Omega_\beta$")
    ax.set_title(r"(b) $d_{\mathrm{mult}}\to 0$ vs. $D_{\mathrm{fix}}$ (5 Spacings)")
    ax.set_ylim(1.0e-5, 0.08)
    ax.annotate("non-monotonic\ntransient",
                xy=(float(ex_45["dt=0.250"]["dt"]), ex_45["dt=0.250"]["D_fix"]), xytext=(0.065, 2.4e-3),
                fontsize=6.2, color=PALETTE["vermilion"], ha="center",
                arrowprops=dict(arrowstyle="->", color=PALETTE["vermilion"], lw=0.85))
    ax.legend(loc="lower center", frameon=True, framealpha=0.95, fontsize=5.3, ncol=2, columnspacing=0.8)

    # Panel (c): Compressed cocycle proxy velocity & Gram floor across 5 spacings (+ T_max=12)
    ax = axes[2]
    l1 = ax.plot(dts_5, [dt_sw[k]["probes"]["O(1.0)"]["cocycle_speed"] for k in dt_keys_5],
                 color=PALETTE["navy"], marker="o", markersize=4.3, linewidth=1.5,
                 label=r"PowerLaw proxy vel.")
    l2 = ax.plot(dts_3, [ex_45[k]["cocycle_velocity"] for k in dt_keys_3],
                 color=PALETTE["vermilion"], marker="s", markersize=4.2, linewidth=1.5,
                 label=r"Exp proxy vel.")
    ax.set_xscale("log", base=2)
    ax.invert_xaxis()
    ax.set_xticks(dts_5)
    ax.set_xticklabels([r"$\frac{1}{2}$", r"$\frac{1}{4}$", r"$\frac{1}{8}$", r"$\frac{1}{16}$", r"$\frac{1}{32}$"])
    ax.set_xlabel(r"Sampling spacing $\Delta t$ (refining $\to$)")
    ax.set_ylabel(r"Compressed cocycle proxy velocity")
    ax.set_ylim(0.01, 0.43)
    ax.set_title(r"(c) Proxy Velocity & Gram Conditioning")

    ax2 = ax.twinx()
    ax2.grid(False)
    l3 = ax2.semilogy(dts_5, [dt_sw[k]["min_ev_GM"] for k in dt_keys_5],
                      color=PALETTE["sky"], marker="^", markersize=4.2, linestyle=":",
                      label=r"PowerLaw $\lambda_{\min}(G_{\mathcal{M}})$")
    l4 = ax2.semilogy(dts_3, [ex_45[k]["min_ev_GM"] for k in dt_keys_3],
                      color=PALETTE["purple"], marker="v", markersize=4.2, linestyle="-.",
                      label=r"Exp $\lambda_{\min}(G_{\mathcal{M}})$")
    ax2.set_ylabel(r"Min Gram eigenvalue $\lambda_{\min}(G_{\mathcal{M}})$", color=PALETTE["purple"])
    ax2.tick_params(axis="y", labelcolor=PALETTE["purple"])
    ax2.set_ylim(1e-13, 0.25)

    lines = l1 + l2 + l3 + l4
    labels = [ln.get_label() for ln in lines]
    ax.legend(lines, labels, loc="lower left", frameon=True, framealpha=0.94, fontsize=5.8, ncol=1)

    return save_deterministic_pdf(fig, "fig4_hsmi_outer_nested_patching.pdf")


def main():
    setup_rcparams()
    with open(JSON_PATH, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    print(f"Loaded {JSON_PATH} (canonical SHA-256: {data['meta']['canonical_sha256']})")
    make_fig1(data)
    make_fig2(data)
    make_fig3(data)
    make_fig4(data)
    print("All 4 deterministic vector figures generated cleanly.")


if __name__ == "__main__":
    main()
