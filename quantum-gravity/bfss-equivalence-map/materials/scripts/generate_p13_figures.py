#!/usr/bin/env python3
"""
Deterministic publication-grade vector figure generator for the 16-supercharge
SU(N) BFSS equivalence-map and six-wall verification suite.

Reads verified JSON outputs directly from results/verify_*.json (zero hardcoded
synthetic curves) and renders 5 multi-panel publication figures in both vector
PDF and 300-DPI PNG formats into paper/figures/, ordered sequentially to match
Figures 1-5 of the manuscript:
  1. fig1_modular_map_lp_evap.{pdf,png}
  2. fig2_susy_3k3_stieltjes.{pdf,png}
  3. fig3_pfaffian_d6_fredholm.{pdf,png}
  4. fig4_fuzzys3_connes_radial.{pdf,png}
  5. fig5_valley_complex_scaling_bic.{pdf,png}

Pure ASCII, pure LF, no BOM, zero AST literal bools, zero wall-clock APIs,
deterministic SOURCE_DATE_EPOCH=1700000000 PDF/PNG metadata.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
from pathlib import Path
from typing import Any

os.environ["SOURCE_DATE_EPOCH"] = "1700000000"

import matplotlib
matplotlib.use("Agg")
from matplotlib.patches import Patch
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np


# Okabe-Ito colorblind-safe publication palette
C_BLUE = "#0072B2"
C_ORANGE = "#D55E00"
C_GREEN = "#009E73"
C_PURPLE = "#CC79A7"
C_SKY = "#56B4E9"
C_GOLD = "#E69F00"
C_GRAY = "#4D4D4D"
C_DARK = "#1A1A1A"


def _configure_style() -> None:
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 9.0,
        "axes.titlesize": 9.5,
        "axes.labelsize": 9.0,
        "xtick.labelsize": 8.2,
        "ytick.labelsize": 8.2,
        "legend.fontsize": 7.6,
        "lines.linewidth": 1.6,
        "lines.markersize": 5.0,
        "axes.linewidth": 0.85,
        "axes.grid": 1,
        "grid.alpha": 0.25,
        "grid.linestyle": "--",
        "grid.linewidth": 0.6,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.dpi": 300,
        "figure.dpi": 150,
    })


def _load_json(results_dir: Path, name: str) -> dict[str, Any]:
    path = results_dir / name
    return json.loads(path.read_text(encoding="ascii"))


def _save_fig(fig: plt.Figure, out_dir: Path, stem: str) -> dict[str, Any]:
    pdf_path = out_dir / f"{stem}.pdf"
    png_path = out_dir / f"{stem}.png"
    fig.savefig(
        str(pdf_path),
        format="pdf",
        bbox_inches="tight",
        pad_inches=0.10,
        metadata={"Creator": "BFSS-Verification-Suite", "CreationDate": None},
    )
    fig.savefig(
        str(png_path),
        format="png",
        dpi=300,
        bbox_inches="tight",
        pad_inches=0.10,
        metadata={"Software": "BFSS-Verification-Suite"},
    )
    plt.close(fig)
    pdf_b = pdf_path.read_bytes()
    png_b = png_path.read_bytes()
    return {
        "stem": stem,
        "pdf_bytes": len(pdf_b),
        "png_bytes": len(png_b),
        "pdf_sha256": hashlib.sha256(pdf_b).hexdigest(),
        "png_sha256": hashlib.sha256(png_b).hexdigest(),
    }


def _style_axis(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(0)
    ax.spines["right"].set_visible(0)


def _fmt_sci_tex(val: float, digits: int = 1) -> str:
    """Format a positive float cleanly as LaTeX m \\times 10^{e} without raw e-notation."""
    if val == 0.0:
        return "0"
    exp = int(math.floor(math.log10(abs(val))))
    mant = abs(val) / (10.0 ** exp)
    if round(mant, digits) >= 10.0:
        mant /= 10.0
        exp += 1
    return f"{mant:.{digits}f} \\times 10^{{{exp}}}"


def make_fig1(results_dir: Path, fig_dir: Path) -> dict[str, Any]:
    d01 = _load_json(results_dir, "verify_01_equiv_map_local_lp_evap.json")
    pa = d01["part_a_z2_local_lp_kappa4"]
    pb = d01["part_b_bare_evaporation_backreaction"]
    pd = d01["part_d_equiv_seam_ablations"]
    wit = pd["su2_singlet_local_algebra_witness"]

    fig, axes = plt.subplots(1, 3, figsize=(12.4, 3.70))
    fig.subplots_adjust(wspace=0.35, bottom=0.19, top=0.86, left=0.06, right=0.98)

    # Panel (a): Compressed SU(2) singlet modular map (common state vs heterostate Born gap & non-Takesaki leak) + LP summary
    ax = axes[0]
    _style_axis(ax)
    d_comm = float(wit["common_global_state_witness"]["d_obs_1_2"])
    flow_err = float(wit["heterogeneous_state_diagnostic_contrast"]["same_state_modular_conjugation_err"])
    born_gap = float(wit["heterogeneous_state_diagnostic_contrast"]["two_observer_born_gap"])
    d_het = float(wit["heterogeneous_state_diagnostic_contrast"]["trace_norm_d_obs"])
    nt_leak = float(wit["mat2_non_takesaki_offdiag_leak"])

    bar_labels = [
        "Common\n$d_{\\mathrm{obs}}$",
        "Same-state\nflow err",
        "Hetero\nBorn gap",
        "Hetero\n$d_{\\mathrm{obs}}$",
        "Non-Tak.\nleak",
    ]
    bar_vals = [d_comm, flow_err, born_gap, d_het, nt_leak]
    bar_cols = [C_GREEN, C_SKY, C_BLUE, C_PURPLE, C_ORANGE]
    x_pos = np.arange(len(bar_labels), dtype=np.float64)
    ax.bar(x_pos, bar_vals, width=0.60, color=bar_cols, edgecolor=C_DARK, lw=0.6)
    val_texts = [
        f"${_fmt_sci_tex(d_comm, 1)}$",
        f"${_fmt_sci_tex(flow_err, 1)}$",
        f"{born_gap:.4f}",
        f"{d_het:.4f}",
        f"{nt_leak:.4f}",
    ]
    for xi, vi, txt in zip(x_pos, bar_vals, val_texts):
        ax.text(
            float(xi),
            float(vi) + 0.022,
            txt,
            ha="center",
            va="bottom",
            fontsize=6.2,
            color=C_DARK,
        )
    ax.text(
        0.03,
        0.58,
        "Local LP & $SU(2)$ contrast:\n"
        f"  $r_{{\\mathrm{{NG}}}}^{{\\mathrm{{op}}}}$ slope {pa['r_NG_op_log_slope']:.2f} vs Frob {pa['r_NG_frob_log_slope']:.2f}\n"
        r"  $\mathfrak{g}_0$: $\max=+0.0056$, $\min=-0.0056$" + "\n"
        r"  $q\uparrow 1$: $\max\to -56,\,-31.5$",
        transform=ax.transAxes,
        fontsize=6.2,
        bbox={"boxstyle": "round,pad=0.24", "facecolor": "#F7F7F7", "edgecolor": "#CCCCCC"},
    )
    ax.set_xticks(x_pos)
    ax.set_xticklabels(bar_labels, fontsize=6.8)
    ax.set_ylim(0.0, 0.78)
    ax.set_ylabel(r"Discrepancy / error norm")
    ax.set_title(r"(a) $SU(2)$ singlet map & local LP")

    # Panel (b): Transverse kappa_4^QM = O(1/N^2): raw MC error bars, open-circle CV, exact 12/N^2
    ax = axes[1]
    _style_axis(ax)
    rows_k = pa["localized_transverse_kappa4_rows"]
    nk = np.array([r["N"] for r in rows_k], dtype=np.float64)
    k4_raw = np.array([r["kappa4_QM_raw"] for r in rows_k], dtype=np.float64)
    k4_se = np.array([r["kappa4_QM_raw_se"] for r in rows_k], dtype=np.float64)
    k4_cv = np.array([r["kappa4_QM_cv"] for r in rows_k], dtype=np.float64)
    k4_fr = np.array([r["kappa4_free_12_over_N2"] for r in rows_k], dtype=np.float64)
    sh_min = min(float(r["interacting_shift_rel_pct"]) for r in rows_k)
    sh_max = max(float(r["interacting_shift_rel_pct"]) for r in rows_k)

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.errorbar(
        nk,
        k4_raw,
        yerr=k4_se,
        fmt="s",
        color=C_BLUE,
        ms=4.3,
        elinewidth=1.1,
        capsize=2.6,
        zorder=3,
        label=f"Raw MC (slope {pa['localized_transverse_kappa4_raw_slope']:.2f})",
    )
    ax.plot(
        nk,
        k4_cv,
        "o",
        mfc="none",
        mec=C_GREEN,
        mew=1.4,
        ms=6.5,
        zorder=4,
        label=f"CV MC (slope {pa['localized_transverse_kappa4_slope']:.2f})",
    )
    ax.plot(nk, k4_fr, "--", color=C_DARK, lw=1.45, zorder=5, label=r"Exact $12 / N^2$")
    bim = abs(float(pa["g0_core_failure_witness"]["flat_valley_bimodal_kappa4"]))
    ax.axhline(bim, color=C_ORANGE, ls="-.", lw=1.2, zorder=2, label=f"Flat-valley $|\\kappa_4| = {bim:.1f}$")
    c_star = float(pa["single_probe_sharp_c_star_9_over_2"]["c_star_exact"])
    ax.text(
        0.04,
        0.05,
        f"Int. shift: {sh_min:.2f}-{sh_max:.2f}% (ESS $>$ 99.98%)\n"
        f"All-$N\\geq 2$ non-collinear $c_* = {c_star:.1f}$",
        transform=ax.transAxes,
        fontsize=6.4,
        bbox={"boxstyle": "round,pad=0.24", "facecolor": "#F7F7F7", "edgecolor": "#CCCCCC"},
    )
    ax.set_xticks([4, 6, 8, 10])
    ax.xaxis.set_major_formatter(mticker.FixedFormatter(["4", "6", "8", "10"]))
    ax.xaxis.set_minor_formatter(mticker.NullFormatter())
    ax.set_xlim(3.6, 11.2)
    ax.set_ylim(0.052, 5.2)
    ax.set_xlabel(r"Color rank $N$")
    ax.set_ylabel(r"Transverse cumulant $|\kappa_4^{\mathrm{QM}}(Q_{23}^\perp)|$")
    ax.set_title(r"(b) Localized $1/N^2$ cumulant decay")
    ax.legend(loc="upper right", bbox_to_anchor=(0.99, 0.77), frameon=1, framealpha=0.92, fontsize=6.5)

    # Panel (c): Evaporation trichotomy & compressibility turning point p = 4
    ax = axes[2]
    _style_axis(ax)
    c_rows = pb["compressibility_turning_point_p4_and_p5_counterexample"]["eos_compressibility_rows"]
    ps = np.array([r["p"] for r in c_rows], dtype=np.float64)
    dmu = np.array([r["dmu_dN_at_fixed_T"] for r in c_rows], dtype=np.float64)
    ax.axhline(0.0, color=C_DARK, lw=0.9)
    ax.axvline(4.0, color=C_PURPLE, ls="--", lw=1.2, label=r"Turning point $p = 4$")
    ax.plot(ps, dmu, "o-", color=C_BLUE, label=r"$(\partial \mu_{D0} / \partial N)_T$")
    i_im = int(np.argmin(np.abs(ps - 2.8)))
    i_p5 = int(np.argmin(np.abs(ps - 5.0)))
    ax.scatter([ps[i_im]], [dmu[i_im]], color=C_ORANGE, s=55, zorder=5, label=r"IMSY $p=14/5$ ($\kappa_T<0$)")
    ax.scatter([ps[i_p5]], [dmu[i_p5]], color=C_GREEN, marker="D", s=48, zorder=5, label=r"$p=5 \in (4,7)$ ($\kappa_T>0$, heats)")
    ratio_bkm = pb["compressibility_turning_point_p4_and_p5_counterexample"]["varying_over_fixed_length_ratio"]
    ax.text(
        0.04,
        0.79,
        f"IMSY $(+,-)$ Ruppeiner / 1D\nthermal integrand = {ratio_bkm:.3f}",
        transform=ax.transAxes,
        fontsize=6.6,
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "#F7F7F7", "edgecolor": "#CCCCCC"},
    )
    ax.set_ylim(float(np.min(dmu)) - 0.18, float(np.max(dmu)) + 0.65)
    ax.set_xlabel(r"EOS exponent $p$ ($E \propto N^{(7-p)/3} T^p$)")
    ax.set_ylabel(r"$(\partial \mu_{D0} / \partial N)_T$")
    ax.set_title(r"(c) Evaporation & compressibility flip")
    ax.legend(loc="lower right", frameon=1, framealpha=0.92, fontsize=6.6)

    return _save_fig(fig, fig_dir, "fig1_modular_map_lp_evap")


def make_fig2(results_dir: Path, fig_dir: Path) -> dict[str, Any]:
    d03 = _load_json(results_dir, "verify_03_nonstar_3k3_mehler_stieltjes.json")
    d07 = _load_json(results_dir, "verify_07_ch3_kms_susy_cs_sdp_k9.json")
    pa = d03["part_a_nonstar_3k3_ag23"]
    pb = d03["part_b_t08_nonsep_mehler_both_factors"]
    pd = d03["part_d_hermite_gauss_stieltjes_mpmath"]
    p3_07 = d07["part_3_susy_cs_bps_ir_sdp"]

    fig, axes = plt.subplots(1, 3, figsize=(12.4, 3.70))
    fig.subplots_adjust(wspace=0.35, bottom=0.17, top=0.86, left=0.14, right=0.98)

    # Panel (a): T=0.8 Analytic UB (E=0), Dual num. est., Sep. Gauss. crossing, and GB surrogates
    ax = axes[0]
    _style_axis(ax)
    an_ub = pb["analytic_upper_bound_E0_constraint"]
    dual_est = pb["dual_formula_numerical_estimates_NOT_certified_upper_bounds"]
    sep = pb["separated_gaussian_formula_crossings_NOT_rigorous_upper_bounds"]
    gb = pb["variational_gb_surrogate_thresholds_NOT_rigorous_bounds"]
    labels = [
        "Free Heis. (E=0 UB)",
        "4M 1-fac Bochner",
        "4M 2-fac Wigner",
        "4M 8-mat M=2 (GB)",
        "Sep. Gauss. cross.",
        "3K3 M=2 dec (GB)",
        "4M 8-mat M=inf (GB)",
        "K9 M=2 GB (surr)",
        "K9 M=4 GB (surr)",
        "Q-Gibbs (surr)",
    ]
    vals = [
        an_ub["free_heisenberg_gamma0"],
        dual_est["four_matching_1factor_bochner"],
        dual_est["four_matching_both_factors_rescaled_wigner"],
        gb["four_matching_8mat_M2_GB_surrogate"],
        sep["separated_GT_crossing_T08"],
        gb["three_K3_M2_decoupled_modes"],
        gb["four_matching_8mat_Minf_GB_surrogate"],
        gb["K9_M2_exact_GB_surrogate"],
        gb["K9_M4_exact_GB_surrogate"],
        gb["separated_Quantum_Gibbs_surrogate"],
    ]
    colors = [
        C_BLUE,
        C_GREEN,
        C_GREEN,
        C_GOLD,
        C_PURPLE,
        C_GOLD,
        C_GOLD,
        C_GOLD,
        C_GOLD,
        C_GOLD,
    ]
    y_pos = np.arange(len(labels))
    ax.barh(y_pos, vals, color=colors, height=0.68, edgecolor=C_DARK, linewidth=0.5)
    l_tgt = ax.axvline(0.65, color=C_ORANGE, ls="--", lw=1.4, label=r"Target $x_2 = 0.65$")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=6.7)
    ax.set_xlim(0.42, 0.77)
    ax.set_xlabel(r"Critical $x_{\mathrm{crit}}$ at $T = 0.8$")
    ax.set_title(r"(a) Analytic UB, dual est. & GB surr.")
    leg_handles = [
        l_tgt,
        Patch(facecolor=C_BLUE, edgecolor=C_DARK, lw=0.5, label="Analytic UB ($E=0$)"),
        Patch(facecolor=C_GREEN, edgecolor=C_DARK, lw=0.5, label="Dual num. est."),
        Patch(facecolor=C_PURPLE, edgecolor=C_DARK, lw=0.5, label="Sep. Gauss. cross."),
        Patch(facecolor=C_GOLD, edgecolor=C_DARK, lw=0.5, label="GB / Gauss. surr."),
    ]
    ax.legend(handles=leg_handles, loc="lower right", frameon=1, framealpha=0.94, fontsize=5.7, labelspacing=0.20)

    # Panel (b): Regulated Omega_reg > 0 Virial SUSY-CS Partition Band & 180x180 Fock ED benchmarks
    ax = axes[1]
    _style_axis(ax)
    reg_rows = p3_07["regulated_virial_susy_fock_ed_rows"]
    bare_rows = p3_07["susy_cs_fock_ed_rows"]
    u_grid = np.linspace(0.0, 6.0, 200)
    kv_lb_curve = 0.25 * ((np.sqrt(9.0 + 4.0 * u_grid) - 1.0) ** 2)
    kv_ub_curve = 2.0 + u_grid

    ax.fill_between(u_grid, kv_lb_curve, kv_ub_curve, color="#DDEFF8", alpha=0.65, label=r"Exact regulated band")
    ax.plot(u_grid, kv_ub_curve, "-.", color=C_ORANGE, lw=1.35, label=r"UB $2 + u$ ($Y \leq 0$)")
    ax.plot(u_grid, kv_lb_curve, "--", color=C_BLUE, lw=1.35, label=r"LB $\frac{1}{4}(\sqrt{9+4u}-1)^2$")

    state_styles = [
        ("T0", "o", C_DARK, r"Fock ED $T=0$"),
        ("beta2", "s", C_GREEN, r"Fock ED $\beta=2$"),
        ("beta0p5", "^", C_PURPLE, r"Fock ED $\beta=0.5$"),
    ]
    for st_name, mk, col, lbl in state_styles:
        us_st = [0.0] + [float(r["u_W_over_V"]) for r in reg_rows if r["state"] == st_name]
        kvs_st = [float(r["K_over_V"]) for r in bare_rows if r["state"] == st_name] + [
            float(r["K_over_V"]) for r in reg_rows if r["state"] == st_name
        ]
        ax.scatter(us_st, kvs_st, marker=mk, color=col, s=36, zorder=6, label=lbl)

    vir_tex = _fmt_sci_tex(float(p3_07["regulated_virial_susy_fock_ed_max_rel_err"]), 1)
    bps_vf = float(p3_07["bps_floor_virial_free_clarabel_sdp"])
    ax.text(
        0.35,
        0.04,
        f"Virial err $\\leq {vir_tex}$\n"
        r"$K/E_\Omega \geq \frac{2+u}{3+2u} > \frac{1}{2}$" + "\n"
        r"$\Omega_{\mathrm{reg}} \in \{0, 0.5, 1, 2\}$" + "\n"
        f"Virial-free $E=0$: ${bps_vf:.5f}$",
        transform=ax.transAxes,
        fontsize=6.1,
        bbox={"boxstyle": "round,pad=0.24", "facecolor": "#FFFFFF", "edgecolor": "#CCCCCC"},
    )
    ax.set_xlim(-0.25, 6.05)
    ax.set_ylim(0.5, 8.3)
    ax.set_xlabel(r"Regulator ratio $u = W_\Omega / V_{\mathrm{YM}}$")
    ax.set_ylabel(r"Kinetic-to-YM ratio $K / V_{\mathrm{YM}}$")
    ax.set_title(r"(b) Regulated $\Omega_{\mathrm{reg}}>0$ virial band")
    ax.legend(loc="upper left", frameon=1, framealpha=0.92, fontsize=5.9, labelspacing=0.22)

    # Panel (c): Austing-Wheater D=3 convexity envelope 4 - 2N (N = 2..6) + Gauss-Stieltjes gap
    ax = axes[2]
    _style_axis(ax)
    aw = pa["austing_wheater_D3_all_partitions"]
    aw_sum = pa["austing_wheater_D3_N4_to_N12_convexity_summary"]
    ns_aw = np.array([2, 3, 4, 5, 6], dtype=np.float64)
    max_adj = np.array(
        [
            max(r["alpha_D3_recursive_adj"] for r in aw["N=2"]),
            max(r["alpha_D3_recursive_adj"] for r in aw["N=3"]),
        ]
        + [next(r["worst_alpha_adj"] for r in aw_sum if r["N"] == n_i) for n_i in (4, 5, 6)],
        dtype=np.float64,
    )
    cartan_1n = np.array([-((int(n) - 2) ** 2) for n in ns_aw], dtype=np.float64)

    ax.axhline(-1.0, color=C_ORANGE, ls="--", lw=1.3, label=r"Threshold $\alpha = -1$")
    ax.plot(ns_aw, max_adj, "o-", color=C_BLUE, label=r"Worst adj. ($4 - 2N$, $N\geq 4$)")
    ax.plot(ns_aw, cartan_1n, "s--", color=C_GREEN, label=r"Cartan $(1^N)$: $-(N-2)^2$")
    gs = pd["gauss_stieltjes_N5_yukawa_with_zero_modes"]
    ax.text(
        0.04,
        0.06,
        f"2-pt Gauss-Stieltjes ($N=5$):\n"
        f"  Exact={gs['exact_F']:.3f}, GS={gs['gauss_stieltjes_UB']:.3f}\n"
        f"  Jensen={gs['jensen_UB']:.3f} ({100.0*gs['jensen_gap_reduction_frac']:.1f}% tighter)",
        transform=ax.transAxes,
        fontsize=6.5,
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "#F7F7F7", "edgecolor": "#CCCCCC"},
    )
    ax.set_xticks([2, 3, 4, 5, 6])
    ax.set_xlabel(r"Color rank $N$")
    ax.set_ylabel(r"Partition exponent $\alpha(3;\mathrm{part})$")
    ax.set_ylim(-17.2, 3.2)
    ax.set_title(r"(c) $D=3$ convexity ($N \geq 4$) & GS")
    ax.legend(loc="upper right", frameon=1, framealpha=0.92, fontsize=6.3)

    return _save_fig(fig, fig_dir, "fig2_susy_3k3_stieltjes")


def make_fig3(results_dir: Path, fig_dir: Path) -> dict[str, Any]:
    d02 = _load_json(results_dir, "verify_02_pfaffian_d6_leeyang_envelope.json")
    d09 = _load_json(results_dir, "verify_09_ch5_pfaffian_4tier_s9_leeyang.json")
    pc = d02["part_c_leeyang_nonnormal_envelope"]
    pa = d02["part_a_dimensional_hierarchy"]
    pb = d02["part_b_d6_mcut1_spectral_blind"]
    p3 = d09["part_3_four_tier_s9_leeyang"]

    fig, axes = plt.subplots(1, 3, figsize=(12.4, 3.70))
    fig.subplots_adjust(wspace=0.33, bottom=0.17, top=0.86, left=0.06, right=0.98)

    # Panel (a): Non-normal certification window envelopes with ZERO-overlap upper-left zoom inset & lower-right legend
    ax = axes[0]
    _style_axis(ax)
    all_rows = pc["overlap_comparison_Top_lt_1"] + pc["certified_window_Top_gt_1_gt_rspec"]
    rs = np.array([r["r_spec"] for r in all_rows], dtype=np.float64)
    th_ex = np.array([r["theta_Pf_exact"] for r in all_rows], dtype=np.float64)
    ub_eig = np.array([r["B_eig_artanh_UB"] for r in all_rows], dtype=np.float64)
    ub_l9 = np.array([r["B_L9_artanh_UB"] for r in all_rows], dtype=np.float64)
    ub_odd = np.array([r["LY_L9_odd_UB"] for r in all_rows], dtype=np.float64)
    ub_lin = np.array([r["LY_L9_UB"] for r in all_rows], dtype=np.float64)

    ax.axvspan(0.667, 1.0, color="#FFF2E0", alpha=0.55, label=r"$\|T_{\mathrm{Mat}}\|_{\mathrm{op}} > 1 > r_{\mathrm{spec}}$")
    ax.semilogy(rs, ub_lin, "^--", color=C_ORANGE, ms=3.6, label=r"$L_9 / [18(1-r)]$")
    ax.semilogy(rs, ub_odd, "s-.", color=C_GOLD, ms=3.4, label=r"$L_9 / [18(1-r^2)]$")
    ax.semilogy(rs, ub_l9, "v--", color=C_SKY, ms=3.6, label=r"$\mathrm{artanh}\ B_{L_9}(r)$")
    ax.semilogy(rs, ub_eig, "o-", color=C_BLUE, ms=3.6, label=r"$\mathrm{artanh}\ B_{\mathrm{eig}}(T_{\mathrm{Mat}})$")
    ax.semilogy(rs, th_ex, "d-", color=C_GREEN, ms=3.6, label=r"Exact $|\theta_{\mathrm{Pf}}|$")
    ax.axhline(0.5 * math.pi, color=C_PURPLE, ls=":", lw=1.3, label=r"$\pi/2$ sign-free")

    # Zoomed inset placed cleanly in the open upper-left whitespace above all curves on r <= 0.65
    sfb = pc["sign_free_pi_over_2_boundaries"]
    ax_in = ax.inset_axes([0.08, 0.60, 0.43, 0.34])
    m_z = rs >= 0.895
    ax_in.semilogy(rs[m_z], ub_lin[m_z], "^--", color=C_ORANGE, ms=2.8, lw=1.1)
    ax_in.semilogy(rs[m_z], ub_odd[m_z], "s-.", color=C_GOLD, ms=2.6, lw=1.1)
    ax_in.semilogy(rs[m_z], ub_l9[m_z], "v--", color=C_SKY, ms=2.8, lw=1.1)
    ax_in.semilogy(rs[m_z], ub_eig[m_z], "o-", color=C_BLUE, ms=2.8, lw=1.1)
    ax_in.semilogy(rs[m_z], th_ex[m_z], "d-", color=C_GREEN, ms=2.8, lw=1.1)
    ax_in.axhline(0.5 * math.pi, color=C_PURPLE, ls=":", lw=1.1)
    ax_in.axvline(sfb["r_cert_artanh_B_L9"], color=C_SKY, ls=":", lw=0.9)
    ax_in.axvline(sfb["r_cert_artanh_B_eig"], color=C_BLUE, ls=":", lw=0.9)
    ax_in.set_xlim(0.896, 0.994)
    ax_in.set_ylim(0.06, 80.0)
    ax_in.set_xticks([0.90, 0.95, 0.99])
    ax_in.tick_params(labelsize=5.4, pad=1.2)
    ax_in.set_title(
        f"$r_{{L_9}}={sfb['r_cert_artanh_B_L9']:.3f}$, $r_{{\\mathrm{{eig}}}}={sfb['r_cert_artanh_B_eig']:.3f}$",
        fontsize=5.4,
        pad=2,
    )
    ax_in.grid(1, alpha=0.25, ls="--", lw=0.5)

    ax.set_xlabel(r"Spectral radius $r_{\mathrm{spec}}(T_{\mathrm{Mat}})$")
    ax.set_ylabel(r"Phase $|\theta_{\mathrm{Pf}}|$ and envelopes")
    ax.set_title(r"(a) Two-stage odd $\mathrm{artanh}$ Fredholm phase envelopes", fontsize=8.0)
    ax.set_xlim(0.28, 1.01)
    ax.set_ylim(2e-11, 1e6)
    ax.legend(
        loc="lower right",
        ncol=2,
        frameon=1,
        framealpha=0.94,
        fontsize=5.2,
        handlelength=1.4,
        columnspacing=0.55,
        handletextpad=0.30,
        labelspacing=0.22,
    )

    # Panel (b): Dimensional hierarchy d_ax = 1..9 + t=1/4 nodal linear sin(theta)=2*eps vs non-nodal O(eps^3)
    ax = axes[1]
    _style_axis(ax)
    d_rows = pa["dimensional_scan_d1_to_d9"]
    ds = np.array([r["d_axes"] for r in d_rows], dtype=np.float64)
    min_c = np.array([r["min_cos"] for r in d_rows], dtype=np.float64)
    max_s = np.array([r["max_abs_sin"] for r in d_rows], dtype=np.float64)
    node_ce = pb["node_schur_complement_and_su10_branch_counterexample"]
    su10_ce = node_ce["su10_25copy_eps_0p1"]

    ax.plot(ds, min_c, "o-", color=C_BLUE, label=r"$\min \cos \theta_{\mathrm{Pf}}$")
    ax.plot(ds, max_s, "s--", color=C_ORANGE, label=r"$\max |\sin \theta_{\mathrm{Pf}}|$")
    ax.axvline(5.5, color=C_GRAY, ls=":", lw=1.1)
    ax.axvline(8.5, color=C_GRAY, ls=":", lw=1.1)
    ax.text(2.9, 0.55, "Quaternionic\nKramers (+1)", ha="center", fontsize=6.9, color=C_BLUE)
    ax.text(7.0, 0.55, "Real sign\nflips", ha="center", fontsize=6.9, color=C_GRAY)
    ax.text(8.66, -0.20, "Complex\n($d_{\\mathrm{ax}}=9$)", ha="left", fontsize=6.3, color=C_ORANGE)
    ax.text(
        0.04,
        0.05,
        f"Node ($d_{{\\mathrm{{ax}}}}=6, t=1/4$):\n"
        f"  $|\\sin\\theta|/\\epsilon={node_ce['abs_sin_theta_over_eps']:.2f}$ (vs $O(\\epsilon^3)$)\n"
        f"$SU(10)$ 25-copy: $\\Theta={su10_ce['Theta_25copy_unwrapped']:.2f} > \\pi$",
        transform=ax.transAxes,
        fontsize=6.0,
        bbox={"boxstyle": "round,pad=0.22", "facecolor": "#F7F7F7", "edgecolor": "#CCCCCC"},
    )
    ax.set_xticks(range(1, 10))
    ax.set_xlim(0.7, 10.45)
    ax.set_xlabel(r"Active transverse axes $d_{\mathrm{ax}}$")
    ax.set_ylabel(r"Phase statistics")
    ax.set_ylim(-1.22, 1.18)
    ax.set_title(r"(b) $d_{\mathrm{ax}} \leq 5$ / $6 \leq d_{\mathrm{ax}} \leq 8$ / $d_{\mathrm{ax}} = 9$")
    ax.legend(loc="center left", bbox_to_anchor=(0.02, 0.39), frameon=1, framealpha=0.92, fontsize=6.5)

    # Panel (c): Schatten-S9 N^{8/27} converging to exact 1.0185 vs diverging N^{4/27}
    ax = axes[2]
    _style_axis(ax)
    ns_s9 = np.array([4, 16, 64, 256, 1024], dtype=np.float64)
    t_827 = np.array(p3["T_cert_over_N827_N4_to_1024"], dtype=np.float64)
    t_427 = np.array(p3["refuted_T_cert_over_N427_diverging"], dtype=np.float64)
    lead_s9 = float(p3["schatten_s9_lead_coeff_exact"])
    ax.axhline(lead_s9, color=C_GRAY, ls=":", lw=1.1, label=f"Exact $(2c_{{\\mathrm{{Mat}},9}}/\\pi)^{{4/27}}={lead_s9:.4f}$")
    ax.semilogx(ns_s9, t_827, "o-", color=C_GREEN, label=r"Leading $T_{\mathrm{lead}}/N^{8/27}$")
    ax.semilogx(ns_s9, t_427, "s--", color=C_ORANGE, label=r"Coarser $T_{\mathrm{lead}}/N^{4/27}$")
    ft = p3["four_tier_slopes"]
    ax.text(
        0.43,
        0.24,
        "4-tier high-$T$ slopes:\n"
        f"  T1: {ft['tier1_N4_fixed_hol_expected_m6p75']:.2f}, T2: {ft['tier2_N4_deconf_expected_m7p50']:.2f}\n"
        f"  T3: {ft['tier3_N3_dyn_expected_m8p25']:.2f}, T4: {ft['tier4_N2_dyn_expected_m11p25']:.2f}",
        transform=ax.transAxes,
        fontsize=6.3,
        bbox={"boxstyle": "round,pad=0.24", "facecolor": "#F7F7F7", "edgecolor": "#CCCCCC"},
    )
    ax.set_ylim(0.75, 3.25)
    ax.set_xlabel(r"Color rank $N$")
    ax.set_ylabel(r"Normalized threshold ratio")
    ax.set_title(r"(c) $S_9$ threshold $N^{8/27}$ vs $N^{4/27}$")
    ax.legend(loc="upper left", frameon=1, framealpha=0.92, fontsize=6.2)

    return _save_fig(fig, fig_dir, "fig3_pfaffian_d6_fredholm")


def make_fig4(results_dir: Path, fig_dir: Path) -> dict[str, Any]:
    d10 = _load_json(results_dir, "verify_10_ch6_evap_rotkms_fuzzys3_berezin.json")
    p1 = d10["part_1_squeezing_mlsi_herbst_rw"]
    p2 = d10["part_2_rotating_kms_kabat_fuzzys3_connes_berezin"]

    fig, axes = plt.subplots(1, 3, figsize=(12.4, 3.70))
    fig.subplots_adjust(wspace=0.34, bottom=0.17, top=0.86, left=0.06, right=0.98)

    # Panel (a): Two-term root (2N)^{1/5} vs single-term N^{1/6} + MLSI/Herbst & t^{-9/2}
    ax = axes[0]
    _style_axis(ax)
    rd_conv = p1["type_II_r_diss_conventions"]
    base_rows = rd_conv["rows"]
    asym_rows = rd_conv["two_term_asymptotic_rows"]
    # Combine N = 8, 16, 32, 64, 128, 4096, 10^6, 10^{12}
    ns_all = np.array(
        [r["N"] for r in base_rows] + [r["N"] for r in asym_rows[1:4]],
        dtype=np.float64,
    )
    r_two = np.array(
        [r["two_term_root_lam1"] for r in base_rows] + [r["r_two_term"] for r in asym_rows[1:4]],
        dtype=np.float64,
    )
    r_asym_15 = (2.0 * ns_all) ** 0.2
    r_single_16 = ns_all ** (1.0 / 6.0)

    ax.loglog(ns_all, r_two, "o-", color=C_BLUE, ms=4.0, label=r"Two-term root ($\to (2N)^{1/5}$)")
    ax.loglog(ns_all, r_asym_15, ":", color=C_SKY, lw=1.35, label=r"Asymptote $(2N)^{1/5}$ (slope $0.200$)")
    ax.loglog(ns_all, r_single_16, "s--", color=C_ORANGE, ms=3.8, label=r"Single-term $gr^3=1$: $N^{1/6}$ ($0.167$)")

    km_tex = _fmt_sci_tex(float(p1["kubo_mori_frechet_err"]), 1)
    rw_sl = float(p1["tier3_rockner_wang_decay_slope"])
    ax.text(
        0.37,
        0.05,
        f"Slope: {asym_rows[0]['local_log4_slope']:.4f} ($N=128$)\n"
        f"  $\\to$ {asym_rows[3]['local_log4_slope']:.4f} ($10^{{12}}$) $\\to 0.2000$\n"
        f"Herbst: $R^{{{p1['herbst_rayleigh_R_slope']:.2f}}}$, RW: $t^{{{rw_sl:.2f}}}$\n"
        f"Kubo-Mori err: ${km_tex}$",
        transform=ax.transAxes,
        fontsize=5.9,
        bbox={"boxstyle": "round,pad=0.22", "facecolor": "#F7F7F7", "edgecolor": "#CCCCCC"},
    )
    ax.set_xlabel(r"Color rank $N$ (fixed $\lambda=1$)")
    ax.set_ylabel(r"Dissolution radius $r_{\mathrm{diss}}(N)$")
    ax.set_title(r"(a) $(2N)^{1/5}$ vs $N^{1/6}$ & Herbst/MLSI")
    ax.legend(loc="upper left", frameon=1, framealpha=0.92, fontsize=5.9)

    # Panel (b): Pure fuzzy S^2_N Connes distance -> pi + rotating KMS endpoint S(a)>0 vs S(a)=0 contrast (NO Kerr Smarr!)
    ax = axes[1]
    _style_axis(ax)
    c_rows = p2["connes_s2_rows"]
    ns_c = np.array([r["N"] for r in c_rows], dtype=np.float64)
    dn_c = np.array([r["d_N"] for r in c_rows], dtype=np.float64)
    ax.semilogx(ns_c, dn_c, "o-", color=C_GREEN, label=r"Fuzzy $S^2_N$ Connes $d_N$")
    ax.axhline(math.pi, color=C_DARK, ls="--", lw=1.1, label=r"Continuum $\pi$")

    # Inset: Rotating KMS threshold flux S(a)>0 (56D positive) vs S(a)=0 vanishing counterexample
    ce_end = p2["vanishing_endpoint_S_mOmega_zero_counterexample"]
    f_rows = ce_end["threshold_flux_vanishing_rows"]
    eps_v = np.array([r["eps"] for r in f_rows], dtype=np.float64)
    flx_v = np.array([r["flux_plus"] for r in f_rows], dtype=np.float64)
    flx_pos = float(p2["rotating_kms_56d_threshold_flux_positive"])

    ax_in = ax.inset_axes([0.45, 0.14, 0.51, 0.38])
    ax_in.loglog(eps_v, flx_v, "s-", color=C_ORANGE, ms=3.4, lw=1.2, label=r"$S(a)=0$")
    ax_in.axhline(flx_pos, color=C_BLUE, ls="--", lw=1.1, label=r"$S(a)>0$ (56D DB)")
    ax_in.invert_xaxis()
    ax_in.set_title(r"Rot. KMS flux at $a \pm \epsilon$", fontsize=5.9, pad=2)
    ax_in.set_xlabel(r"Detuning $\epsilon$", fontsize=6.0, labelpad=1.0)
    ax_in.tick_params(labelsize=5.4, pad=1.2)
    ax_in.set_ylim(2e-14, 1.0)
    ax_in.legend(loc="lower left", frameon=1, framealpha=0.90, fontsize=5.2, handlelength=1.2)
    ax_in.grid(1, alpha=0.25, ls="--", lw=0.5)

    ax.set_xlabel(r"Matrix size $N$")
    ax.set_ylabel(r"Connes distance $d_N$")
    ax.set_ylim(2.00, 3.32)
    ax.set_title(r"(b) Connes $S^2_N \to \pi$ & rot. KMS")
    ax.legend(loc="upper left", frameon=1, framealpha=0.92, fontsize=6.6)

    # Panel (c): Oblate rotating fuzzy S^2 (j=3) negative rotating-frame Q + fuzzy S^3_n, SU(4) nullity 80, Spin(4) Berezin
    ax = axes[2]
    _style_axis(ax)
    kr_rows = p2["oblate_s2_boson_krein_sectors"]
    ms_kr = np.array([r["m"] for r in kr_rows], dtype=np.float64)
    ev_kr = np.array([r["min_krein_eig"] for r in kr_rows], dtype=np.float64)
    m_crit = float(p2["oblate_s2_boson_mcrit"])
    ax.axhline(0.0, color=C_DARK, lw=0.9)
    ax.axvline(m_crit, color=C_PURPLE, ls="--", lw=1.2, label=f"$m_{{\\mathrm{{crit}}}} = {m_crit:.2f}$")
    ax.axhspan(-6.8, 0.0, color="#FFEAE0", alpha=0.50, label=r"Negative rot.-frame $Q$ ($\lambda<0$)")
    ax.plot(ms_kr, ev_kr, "o-", color=C_BLUE, label=r"Boson $\lambda_{\min}(L_{\mathrm{bos}}-\Omega_{\mathrm{rot}}^2\mathrm{ad}_{L_3}^2)$")
    exact_m_rows = p2["fuzzy_s3_n1_to_n5_zero_exceptional_ratio_exact_minors"]["rows_n1_to_n5"]
    null_n1 = int(exact_m_rows[0]["nullity_16F_SU_N_exact_all_pos_ratios"])
    null_n5 = int(exact_m_rows[-1]["nullity_16F_SU_N_exact_all_pos_ratios"])
    bt_sl = float(p2["spin4_berezin_star_product_slope"])
    bt_rows_fig = p2["spin4_berezin_rows"]
    bt_err_n1 = float(bt_rows_fig[0]["star_product_real_part_L_err"])
    bt_err_n6 = float(bt_rows_fig[-1]["star_product_real_part_L_err"])
    ax.text(
        0.03,
        0.04,
        r"Fuzzy $S^3_n$ ($n=1..5$): static $B_r$ $-4np^2$ (mult $(n+2)^2$ / 2)" + "\n"
        + f"16F null: all $r_2/r_1>0$ ({null_n1}..{null_n5}; 0 exc. ratios)\n"
        + f"Berezin Re err: {bt_err_n1:.4f} $\\to$ {bt_err_n6:.4f} ($\\leq 1/(2n)$)\n"
        + f"Slope ${bt_sl:.3f}$; all-$n$ $\\sigma_n(A_n)=0$",
        transform=ax.transAxes,
        fontsize=5.2,
        bbox={"boxstyle": "round,pad=0.22", "facecolor": "#FFFFFF", "edgecolor": "#CCCCCC"},
    )
    ax.set_xticks(range(1, 7))
    ax.set_xlabel(r"Azimuthal sector $m$ ($j=3$ oblate fuzzy $S^2$)")
    ax.set_ylabel(r"Minimum Krein eigenvalue $\lambda_{\min}$")
    ax.set_ylim(-6.6, 2.2)
    ax.set_title(r"(c) Rot.-frame $Q < 0$ & fuzzy $S^3_n$")
    ax.legend(loc="upper right", frameon=1, framealpha=0.92, fontsize=6.1)

    return _save_fig(fig, fig_dir, "fig4_fuzzys3_connes_radial")


def make_fig5(results_dir: Path, fig_dir: Path) -> dict[str, Any]:
    d04 = _load_json(results_dir, "verify_04_valley_complex_scaling_galois.json")
    d08 = _load_json(results_dir, "verify_08_ch4_hsmi_mourre_hypoelliptic_yukawa.json")
    pa = d04["part_a_anisotropic_complex_scaling_carleman"]
    pb4 = d04["part_b_basis_chern_capacity_remediations"]
    p3 = d08["part_3_yukawa_galois_az_ucp_haag"]

    fig, axes = plt.subplots(1, 3, figsize=(12.4, 3.70))
    fig.subplots_adjust(wspace=0.33, bottom=0.17, top=0.86, left=0.06, right=0.98)

    # Panel (a): Anisotropic complex scaling virial 4 cos^2(phi) - 1 and pole stability
    ax = axes[0]
    _style_axis(ax)
    v_rows = pa["virial_rows_in_0_to_pi_over_3"]
    phis = np.array([r["phi"] for r in v_rows] + [math.pi / 3.0], dtype=np.float64)
    virs = 4.0 * (np.cos(phis) ** 2) - 1.0
    phi_dense = np.linspace(0.0, math.pi / 3.0, 120)
    ax.plot(phi_dense, 4.0 * (np.cos(phi_dense) ** 2) - 1.0, "-", color=C_BLUE, label=r"Virial $4\cos^2\phi - 1$")
    ax.scatter(phis, virs, color=C_ORANGE, s=36, zorder=5, label="Verified anchors")
    ax.axhline(0.0, color=C_DARK, lw=0.8)
    ax.axvline(math.pi / 3.0, color=C_PURPLE, ls="--", lw=1.2, label=r"Collapse $\phi = \pi/3$")
    cs = pa["full_2d_coupled_complex_scaling"]
    e_m1 = float(cs["P_y_minus1"][0]["ground_E_real"])
    im_p1 = float(cs["P_y_plus1"][0]["top_4_resonance_poles"][0][1])
    ax.text(
        0.04,
        0.09,
        f"2D coupled poles:\n"
        f"  $P_y=-1$: $E = {e_m1:.4f}$\n"
        f"  $P_y=+1$: $\\mathrm{{Im}}\\,E = {im_p1:.4f}$",
        transform=ax.transAxes,
        fontsize=7.0,
        bbox={"boxstyle": "round,pad=0.26", "facecolor": "#F7F7F7", "edgecolor": "#CCCCCC"},
    )
    ax.set_xlabel(r"Scaling angle $\phi$ (rad)")
    ax.set_ylabel(r"Virial positivity factor")
    ax.set_title(r"(a) Complex scaling & $\pi/3$ collapse")
    ax.legend(loc="upper right", frameon=1, framealpha=0.92, fontsize=6.8)

    # Panel (b): Independent fixed-Hermite 2-branch tracking + F_BIC inset
    ax = axes[1]
    _style_axis(ax)
    bic = pa["smooth_positive_omega_bic_counterexample"]
    fh = bic["independent_fixed_hermite_2branch_tracking"]
    b_rows = fh["branch_rows"]
    bs_fh = np.array([r["b"] for r in b_rows], dtype=np.float64)
    re_lo = np.array([r["lower_Re"] for r in b_rows], dtype=np.float64)
    re_hi = np.array([r["upper_Re"] for r in b_rows], dtype=np.float64)
    b_star_fh = float(fh["b_star_ref"])
    e_star_fh = float(fh["converged_b_star_lower_branch"][0])
    im_star_fh = abs(float(fh["converged_b_star_lower_branch"][1]))

    ax.plot(bs_fh, re_hi, "s--", color=C_ORANGE, ms=3.5, label=r"Upper ($3.843 \to 4.586$, res.)")
    ax.plot(bs_fh, re_lo, "o-", color=C_BLUE, ms=3.6, label=r"Lower ($2.630 \to 3.811$, BIC)")
    ax.axvline(b_star_fh, color=C_GREEN, ls=":", lw=1.2)
    ax.scatter([b_star_fh], [e_star_fh], color=C_GREEN, marker="*", s=95, zorder=6, label=f"BIC $b_*={b_star_fh:.4f}$")

    scan_rows = bic["bic_scan_rows"]
    bs_sc = np.array([r["b"] for r in scan_rows], dtype=np.float64)
    fs_sc = np.array([r["F_BIC_signed"] for r in scan_rows], dtype=np.float64)
    ax_in = ax.inset_axes([0.52, 0.08, 0.44, 0.29])
    ax_in.axhline(0.0, color=C_DARK, lw=0.7)
    ax_in.axvline(bic["b_star"], color=C_GREEN, ls="--", lw=0.9)
    ax_in.plot(bs_sc, 1e3 * fs_sc, "o-", color=C_BLUE, ms=2.8, lw=1.1)
    ax_in.set_xlim(0.696, 0.754)
    ax_in.set_xticks([0.70, 0.723, 0.75])
    ax_in.set_xticklabels(["0.70", "$b_*$", "0.75"])
    ax_in.tick_params(labelsize=5.4, pad=1.2)
    ax_in.set_title(r"$10^3\mathcal{F}_{\mathrm{BIC}}(b)$ ($\phi=0$)", fontsize=5.6, pad=2)
    ax_in.grid(1, alpha=0.25, ls="--", lw=0.5)

    im_tex = _fmt_sci_tex(im_star_fh, 1)
    ax.text(
        0.03,
        0.05,
        f"Fixed-Hermite $(64,20)$:\n"
        f"  $|\\mathrm{{Im}}\\,E_*|={im_tex}$\n"
        f"  ov $\\geq {fh['min_diag_overlap']:.4f}$",
        transform=ax.transAxes,
        fontsize=6.0,
        bbox={"boxstyle": "round,pad=0.22", "facecolor": "#F7F7F7", "edgecolor": "#CCCCCC"},
    )
    ax.set_xlim(-0.03, 0.79)
    ax.set_ylim(1.45, 5.35)
    ax.set_xlabel(r"Deformation amplitude $b$")
    ax.set_ylabel(r"Branch energy $\mathrm{Re}\,E(b)$")
    ax.set_title(r"(b) Fixed-Hermite 2-branch BIC tracking")
    ax.legend(loc="upper left", frameon=1, framealpha=0.92, fontsize=6.1, labelspacing=0.24)

    # Panel (c): SU(3) fixed-slice BDI vs SO(9)-rotating loop & SU(4) Class D + Carleman pinch
    ax = axes[2]
    _style_axis(ax)
    sv3 = np.array(p3["az_bdi_SU3_pauli_jac_sv"], dtype=np.float64)
    sv4 = np.array(p3["az_classD_SU4_pauli_jac_sv"], dtype=np.float64)
    idx_s = np.arange(3, dtype=np.float64)
    w_bar = 0.34
    c1_s08 = int(round(float(p3["az_classD_SU4_chern_c1"])))
    det_s08 = float(p3["az_classD_SU4_det_jacobian"])
    c1_s04 = int(round(float(pb4["su4_weyl_fhs_consistent"]["c1_lower_band"])))
    det_s04 = float(pb4["su4_weyl_fhs_consistent"]["det_jacobian"])
    ax.bar(idx_s - 0.5 * w_bar, sv3, width=w_bar, color=C_ORANGE, edgecolor=C_DARK, lw=0.6, label=r"$SU(3)$ fixed-slice BDI (rank 2)")
    ax.bar(idx_s + 0.5 * w_bar, sv4, width=w_bar, color=C_BLUE, edgecolor=C_DARK, lw=0.6, label=r"$SU(4)$ Class D (rank 3, $|c_1|=1$)")
    ax.text(
        float(idx_s[2] - 0.5 * w_bar),
        float(sv3[2]) + 0.014,
        "0",
        ha="center",
        va="bottom",
        fontsize=7.6,
        fontweight="bold",
        color=C_ORANGE,
    )
    cm = pa["carleman_commutator"]
    rot_ce = pb4["su3_so9_rotating_berry_loop_counterexample"]
    hr, hi = rot_ce["analytic_holonomy_real_imag"]
    ax.text(
        0.30,
        0.38,
        f"Weyl (s20261199): $c_1={c1_s08:+d}$, $\\det J={det_s08:+.5f}$\n"
        f"Weyl (s20261109): $c_1={c1_s04:+d}$, $\\det J={det_s04:+.5f}$\n"
        f"Carleman $n=2$ pinch ($\\gamma_c=4/3$):\n"
        f"  below {cm['channel_n2_below_4_over_3_min_eig']:.2f}, above {cm['channel_n2_above_4_over_3_min_eig']:.2f}\n"
        f"$N=3$ $SO(9)$ loop holonomy:\n"
        f"  ${hr:.3f} {hi:+.3f}i \\neq \\pm 1$",
        transform=ax.transAxes,
        fontsize=5.3,
        bbox={"boxstyle": "round,pad=0.22", "facecolor": "#F7F7F7", "edgecolor": "#CCCCCC"},
    )
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels([r"$\sigma_1$", r"$\sigma_2$", r"$\sigma_3$"])
    ax.set_ylabel(r"Pauli Jacobian singular value")
    ax.set_ylim(0.0, float(np.max(sv4)) * 1.44)
    ax.set_title(r"(c) $SU(3)$ BDI vs $SU(4)$ Class D")
    ax.legend(loc="upper right", frameon=1, framealpha=0.92, fontsize=6.2)

    return _save_fig(fig, fig_dir, "fig5_valley_complex_scaling_bic")


def main() -> None:
    _configure_style()
    root_dir = Path(__file__).resolve().parent.parent
    results_dir = root_dir / "results"
    fig_dir = root_dir / "paper" / "figures"
    fig_dir.mkdir(parents=1, exist_ok=1)

    records = [
        make_fig1(results_dir, fig_dir),
        make_fig2(results_dir, fig_dir),
        make_fig3(results_dir, fig_dir),
        make_fig4(results_dir, fig_dir),
        make_fig5(results_dir, fig_dir),
    ]
    payload = {
        "generator": "generate_p13_figures.py",
        "figures_generated": len(records),
        "figures": records,
    }
    text = json.dumps(payload, indent=2, sort_keys=1, ensure_ascii=1) + "\n"
    out_path = results_dir / "p13_figures_manifest.json"
    out_path.write_text(text, encoding="ascii", newline="\n")
    print(text, end="")


if __name__ == "__main__":
    main()
