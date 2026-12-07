#!/usr/bin/env python3
"""
Paper 8 Vector Figure Generator (`scripts/generate_figures.py`):
Reads strictly from `python/paper8_results.json` (zero hardcoded data points)
and generates four deterministic, publication-grade vector PDF figures in
`paper/figures/`:
  1. fig1_multiprobe_infall_merger.pdf
  2. fig2_holonomy_evaporation_d9bs.pdf
  3. fig3_valley_bmn_spinodal.pdf
  4. fig4_ikkt_bochner_nogo.pdf
"""

import json
import math
import os
from pathlib import Path

os.environ.setdefault("SOURCE_DATE_EPOCH", "0")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def configure_style():
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 9.2,
        "axes.labelsize": 9.6,
        "axes.titlesize": 10.0,
        "legend.fontsize": 7.8,
        "xtick.labelsize": 8.4,
        "ytick.labelsize": 8.4,
        "lines.linewidth": 1.75,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "savefig.bbox": "tight",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


PDF_META = {
    "Creator": "Paper 8 generate_figures.py",
    "CreationDate": None,
}


def make_fig1(data, fig_dir):
    m1 = data["mod1_multiprobe_qrf_clock"]
    k23 = m1["k2_vs_k3_and_so3_relational"]["bell_k2_vs_ghz_k3_degenerate_kraus"]
    so3 = m1["k2_vs_k3_and_so3_relational"]["so3_k3_relational_vs_external_breaking"]
    su4 = m1["eff_su2_adjoint_messenger"]
    su5 = m1["eff_su3_adjoint_messenger"]
    sw4 = m1["infaller_A_vs_exterior_B2_sweep"]["eff_su2_adjoint_messenger"]
    sw5 = m1["infaller_A_vs_exterior_B2_sweep"]["eff_su3_adjoint_messenger"]
    b1 = m1["category_B1_merger_mass_loss_reobservation"]

    fig, axes = plt.subplots(1, 3, figsize=(13.4, 3.9))

    # (a) K=2 Bell vs K=3 GHZ curvature & eff. SU(2)/SU(3) neutral-adjoint singlet rigid minima
    ax = axes[0]
    labels = [
        r"$K{=}2$" + "\n" + r"Bell $S_2$",
        r"$K{=}2$" + "\n" + r"Bell Full",
        r"$K{=}3$" + "\n" + r"GHZ $S_3$",
        r"$K{=}3$" + "\n" + r"GHZ Full",
        r"eff. $SU(2)$" + "\n" + r"dir. Full",
        r"eff. $SU(3)$" + "\n" + r"dir. Full",
        r"$SO(3)$" + "\n" + r"rel. 6D",
    ]
    vals = [
        max(0.0, k23["k2_bell_hessian_s2_sym"]["min_hessian_eig"]),
        max(0.0, k23["k2_bell_hessian_full_4d"]["min_hessian_eig"]),
        k23["k3_ghz_hessian_s3_sym"]["min_hessian_eig"],
        k23["k3_ghz_hessian_full_6d"]["min_hessian_eig"],
        su4["exterior_directional"]["hessian_full_u2x2"]["min_hessian_eig"],
        su5["exterior_directional"]["hessian_full_u2x2"]["min_hessian_eig"],
        so3["relational_6d_orientations_hessian"]["min_hessian_eig"],
    ]
    nulls = [
        k23["k2_bell_hessian_s2_sym"]["nullspace_dim_moduli"],
        k23["k2_bell_hessian_full_4d"]["nullspace_dim_moduli"],
        k23["k3_ghz_hessian_s3_sym"]["nullspace_dim_moduli"],
        k23["k3_ghz_hessian_full_6d"]["nullspace_dim_moduli"],
        su4["exterior_directional"]["hessian_full_u2x2"]["nullspace_dim_moduli"],
        su5["exterior_directional"]["hessian_full_u2x2"]["nullspace_dim_moduli"],
        so3["relational_6d_orientations_hessian"]["nullspace_dim_moduli"],
    ]
    colors = ["#b03a2e" if n > 0 else "#1b4f72" for n in nulls]
    colors[2] = "#117a65"
    colors[3] = "#117a65"
    colors[6] = "#7d3c98"
    x = np.arange(len(labels))
    bars = ax.bar(x, vals, width=0.62, color=colors, edgecolor="#222222", linewidth=0.7)
    for xi, vi, ni in zip(x, vals, nulls):
        txt = "0 (flat)" if ni > 0 else f"{vi:.2f}" if vi >= 1.0 else f"{vi:.3f}"
        ax.text(xi, vi + 0.08, txt, ha="center", va="bottom", fontsize=7.2, fontweight="bold" if ni == 0 else "normal")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.0)
    ax.set_ylabel(r"Min. Hessian eigenvalue $\lambda_{\min}(H)$")
    ax.set_ylim(0.0, 3.60)
    ax.set_title(r"(a) $K{=}2$ Flat Moduli vs. $K{\geq}3$ Curvature")
    ax.text(
        0.97, 0.94,
        rf"$O(2)$ peak $\Delta_{{\mathrm{{dis}}}}$:" + "\n"
        + rf"$K{{=}}2$: {k23['k2_bell_o2_max_Ldis_op_norm']:.1e} (null$={nulls[0]},{nulls[1]}$)" + "\n"
        + rf"$K{{=}}3$: {k23['k3_ghz_o2_max_Ldis_op_norm']:.2f} (null$={nulls[2]}$)",
        transform=ax.transAxes, ha="right", va="top", fontsize=7.1,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#f8f9f9", edgecolor="#aeb6bf", alpha=0.95),
    )

    # (b) Effective SU(2)/SU(3) neutral-adjoint-messenger infaller-A coupling-to-gap sweep
    ax = axes[1]
    eta4 = [r["eta_A"] for r in sw4]
    eta5 = [r["eta_A"] for r in sw5]
    ax.semilogx(eta4, [r["delta_fixed_exterior_basis_avg"] for r in sw4], "o-", color="#b03a2e", markersize=5.2, label=r"eff. $SU(2)$ fixed ext. $\delta_{AB}$")
    ax.semilogx(eta5, [r["delta_fixed_exterior_basis_avg"] for r in sw5], "s--", color="#d35400", markersize=4.5, fillstyle="none", label=r"eff. $SU(3)$ fixed ext. $\delta_{AB}$")
    ax.semilogx(eta4, [r["delta_probe1_reopt_vs_fixed_B2"] for r in sw4], "^-", color="#1b4f72", markersize=4.8, label=r"eff. $SU(2)$ $A$-reopt vs. $B_2$")
    ax.semilogx(eta4, [r["delta_joint_opt_avg"] for r in sw4], "d-", color="#117a65", markersize=4.8, label=r"eff. $SU(2)$ joint opt. $\delta_{AB}^{\mathrm{opt}}$")
    ax.semilogx(eta4, [r["occ_open_string_w1"] for r in sw4], "x:", color="#7d3c98", markersize=5.0, label=r"Open-string $\langle n_{W_1}\rangle$")
    ax.set_xlabel(r"Infaller coupling-to-gap ratio $\eta_A = g_A / \omega_A$")
    ax.set_ylabel(r"Defect $\delta_{AB}$ / open-string occ.")
    ax.set_ylim(-0.02, 0.58)
    ax.set_title(r"(b) Eff. $SU(2)/SU(3)$ Infaller-$A$ Coupling-to-Gap Sweep")
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    # (c) 56-dim eff. SU(2) singlet phenomenological partial-SWAP merger mass-loss sweep
    ax = axes[2]
    su4_m = b1["eff_su2_gauss_singlet_merger_sweep"]
    toy_m = b1["f_rad_sweep"]
    fr_su4 = [r["f_rad_deltaM_over_M"] for r in su4_m]
    p_su4 = [r["eff_su2_exterior_B_optimal_P_agree"] for r in su4_m]
    disc_B = [r["eff_su2_exterior_B_state_disc_norm"] for r in su4_m]
    disc_R = [r["eff_su2_radiated_GW_state_disc_norm"] for r in su4_m]
    fr_toy = [r["f_rad_deltaM_over_M"] for r in toy_m]
    p_toy_opt = [r["exterior_B_optimal_P_agree"] for r in toy_m]
    p_toy_fix = [r["exterior_B_fixed_sy_P_agree"] for r in toy_m]
    ax.plot(fr_su4, p_su4, "o-", color="#1b4f72", markersize=5.5, label=r"$56$-dim eff. $SU(2)$ $P_{\mathrm{agree}}^{\mathrm{opt}}$")
    ax.plot(fr_toy, p_toy_opt, "s--", color="#117a65", markersize=4.6, fillstyle="none", label=r"$4$-qubit QND $P_{\mathrm{agree}}^{\mathrm{opt}}$")
    ax.plot(fr_toy, p_toy_fix, "^:", color="#b03a2e", markersize=4.6, label=r"$4$-qubit fixed $\sigma_y$ readout")
    ax.set_xlabel(r"Partial-SWAP radiation fraction $f_{\mathrm{rad}} = \sin^2\theta$")
    ax.set_ylabel(r"Re-observation agreement $P_{\mathrm{agree}}$")
    ax.set_ylim(0.70, 1.11)
    ax.set_xlim(-0.02, 0.52)
    ax.set_title(r"(c) Partial-SWAP Radiation-Leakage Channel")
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.1)

    # Physical inset: exterior B vs radiated R state-discrimination transfer (analytic Delta rho_A == 0)
    ax_in = ax.inset_axes([0.52, 0.62, 0.45, 0.32])
    ax_in.plot(fr_su4, disc_B, "o-", color="#1b4f72", markersize=3.2, linewidth=1.25, label=r"Ext. $B$")
    ax_in.plot(fr_su4, disc_R, "s--", color="#b03a2e", markersize=3.2, linewidth=1.25, label=r"Rad. $R$")
    ax_in.set_ylim(-0.05, 1.12)
    ax_in.set_xlim(-0.03, 0.53)
    ax_in.set_xlabel(r"$f_{\mathrm{rad}}$", fontsize=6.1, labelpad=1)
    ax_in.set_title(r"$[U_{BR},O_A]{=}0$ by constr. ($\Delta\rho_A{\equiv}0$)", fontsize=5.8, pad=2)
    ax_in.tick_params(labelsize=6.0)
    ax_in.legend(loc="center left", fontsize=5.8, frameon=True, framealpha=0.92, handlelength=1.4, borderpad=0.25)
    ax_in.grid(True, alpha=0.25)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig1_multiprobe_infall_merger.pdf", metadata=PDF_META)
    plt.close(fig)


def make_fig2(data, fig_dir):
    m2 = data["mod2_holonomy_d9_bs_2pi"]
    p_sw = m2["paper7_anchor_and_deconfinement_sweep"]["partial_deconfinement_sweep"]
    d9 = m2["d9_spin9_and_real_freq_keldysh_bs"]
    ex = m2["t0_interband_exciton_d8_vs_d9"]

    fig, axes = plt.subplots(1, 3, figsize=(13.4, 3.9))

    # (a) Unified full-band U_floor(T, P1)/U_BH across ALL P1 in [0, 1] + unified low-freq W_low(P1) inset
    ax = axes[0]
    ep0 = m2["paper7_anchor_and_deconfinement_sweep"]["confined_P1_0_endpoint"]
    d8_conf = m2["confined_and_typeI_to_typeIII1"]["actual_D8_twoband_confined_sharp_2pi"]
    fb_end = m2["confined_and_typeI_to_typeIII1"]["confined_P1_0_fullband_continuum_vs_sharp_audit"]["fixed_gammaB0p15_wmax40_grid_refinement"][-1]
    p1_sw = [r["P1"] for r in p_sw]
    uf2_sw = [r["U_floor_over_UBH_h1e2"] for r in p_sw]
    uf3_sw = [r["U_floor_over_UBH_h1e3"] for r in p_sw]
    wlow_sw = [r["at_U_2UBH_W_low_fixed"] for r in p_sw]
    ax.plot(p1_sw, uf3_sw, "s-", color="#1b4f72", markersize=5.0, label=r"Full-band $U_{\mathrm{floor}}/U_{\mathrm{BH}}$ ($h{=}10^{-3}$)")
    ax.plot(p1_sw, uf2_sw, "o-", color="#117a65", markersize=5.0, label=r"Full-band $U_{\mathrm{floor}}/U_{\mathrm{BH}}$ ($h{=}10^{-2}$)")
    ax.axvline(0.5, color="#7d3c98", linestyle="--", linewidth=1.2, label=r"GWW edge $P_1{=}0.5$ ($M_{\mathrm{dec}}/N{=}1$)")
    ax.axvspan(0.0, 0.5, color="#d4efdf", alpha=0.22)
    ax.annotate(
        rf"$P_1{{=}}0$ full-band: ${ep0['U_floor_over_UBH_h1e2']:.3f} / {ep0['U_floor_over_UBH_h1e3']:.3f}$" + "\n"
        + rf"At $U{{=}}2U_{{\mathrm{{BH}}}}$: $W_{{\mathrm{{low}}}}(0){{=}}0$, $b[S]{{=}}{fb_end['b_S_fullband_unwindowed']:.2f}$" + "\n"
        + rf"($\gamma_B{{=}}0$ control rev ${d8_conf['singlet_B_correlator_revival_t80_150']:.5f}$)",
        xy=(0.0, ep0["U_floor_over_UBH_h1e2"]), xytext=(0.02, 4.62),
        arrowprops=dict(arrowstyle="->", color="#b03a2e", lw=1.05, connectionstyle="arc3,rad=0.14"),
        fontsize=5.4, color="#922b21",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#fdedec", edgecolor="#e6b0aa", alpha=0.95),
    )
    ax.set_xlabel(r"Polyakov loop $P_1$ (ungapped $M_{\mathrm{dec}}/N = 2 P_1$ for $P_1 \leq 0.5$)")
    ax.set_ylabel(r"Unified full-band $U_{\mathrm{floor}} / U_{\mathrm{BH}}$")
    ax.set_xlim(-0.04, 1.05)
    ax.set_ylim(0.0, 7.6)
    ax.set_title(r"(a) $U_{\mathrm{floor}}$ & $W_{\mathrm{low}}$ (fixed $\gamma_B/m_{\mathrm{BH}}{=}0.15$)")
    ax.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=6.4)

    # Clean inset showing unified low-frequency intraband weight W_low(P1) vanishing identically at P1=0
    ax_in = ax.inset_axes([0.56, 0.09, 0.35, 0.25])
    ax_in.plot(p1_sw, [w * 1e2 for w in wlow_sw], "d-", color="#b03a2e", markersize=3.0, linewidth=1.2)
    ax_in.axvline(0.5, color="#7d3c98", linestyle=":", linewidth=0.9)
    ax_in.yaxis.tick_right()
    ax_in.yaxis.set_label_position("right")
    ax_in.set_xlabel(r"$P_1$ ($U{=}2U_{\mathrm{BH}}$)", fontsize=5.9, labelpad=1)
    ax_in.set_ylabel(r"$10^2 W_{\mathrm{low}}$", fontsize=5.9, labelpad=2)
    ax_in.text(0.04, 0.93, r"$|\omega|{<}0.5 U_{\mathrm{BH}}$", transform=ax_in.transAxes, ha="left", va="top", fontsize=5.5)
    ax_in.set_xlim(-0.04, 1.05)
    ax_in.set_ylim(-0.3, 7.6)
    ax_in.tick_params(labelsize=5.7)
    ax_in.grid(True, alpha=0.25)

    # (b) Full D=9 real-frequency R-A Keldysh BS vs bare bubble (BOTH peak-height AND direct HWHM narrowing!)
    ax = axes[1]
    pts = [d9["at_U_2UBH_exact_BS"], d9["at_U_3UBH_exact_BS"], d9["at_U_5UBH_exact_BS"]]
    us = [p["U_over_UBH"] for p in pts]
    s0_rat = [p["peak_height_narrowing_ratio"] for p in pts]
    hw_rat = [p["hwhm_narrowing_ratio"] for p in pts]
    r_rat = [p["R_unres_BS_over_bub"] for p in pts]
    g0_rat = [p["g0_BS_over_bub"] for p in pts]
    p1_rat = [p["p1_low_freq_BS_over_bub"] for p in pts]
    ax.semilogy(us, s0_rat, "s-", color="#1b4f72", markersize=5.6, label=r"Peak $S_{\mathrm{BS}}(0)/S_{\mathrm{bub}}(0)$")
    ax.semilogy(us, hw_rat, "v--", color="#7d3c98", markersize=5.2, label=r"HWHM $\Gamma_{\mathrm{bub}}/\Gamma_{\mathrm{BS}}$")
    ax.semilogy(us, r_rat, "o-", color="#117a65", markersize=5.2, label=r"$R_{\mathrm{unres}}^{\mathrm{BS}} / R_{\mathrm{unres}}^{\mathrm{bub}}$")
    ax.semilogy(us, g0_rat, "^-", color="#d35400", markersize=5.0, label=r"$g_0^{\mathrm{BS}} / g_0^{\mathrm{bub}}$")
    ax.semilogy(us, p1_rat, "d-", color="#b03a2e", markersize=5.2, label=r"$p_{1,\mathrm{low}}^{\mathrm{BS}} / p_{1,\mathrm{low}}^{\mathrm{bub}}$")
    ax.axhline(1.0, color="#444444", linestyle=":", linewidth=1.2)
    for u_i, s_i, h_i, p_i in zip(us, s0_rat, hw_rat, p1_rat):
        ax.text(u_i, s_i * 1.18, f"{s_i:.2f}x", ha="center", va="bottom", fontsize=7.0, color="#1b4f72", fontweight="bold")
        ax.text(u_i + 0.12, h_i * 0.86, f"{h_i:.2f}x", ha="left", va="center", fontsize=6.7, color="#7d3c98")
        ax.text(u_i, p_i * 0.78, f"{p_i:.3f}", ha="center", va="top", fontsize=7.0, color="#b03a2e")
    ax.text(
        0.03, 0.04,
        rf"$R_{{\mathrm{{unres}}}}$: $+{(min(r_rat)-1)*100:.1f}\%$ to $+{(max(r_rat)-1)*100:.1f}\%$" + "\n"
        + rf"$g_0$: $+{(min(g0_rat)-1)*100:.2f}\%$ to $+{(max(g0_rat)-1)*100:.2f}\%$",
        transform=ax.transAxes, ha="left", va="bottom", fontsize=6.7,
        bbox=dict(boxstyle="round,pad=0.24", facecolor="#f8f9f9", edgecolor="#aeb6bf", alpha=0.94),
    )
    ax.set_xlabel(r"Normalized separation $U / U_{\mathrm{BH}}$ ($D=9, T=1.5$)")
    ax.set_ylabel(r"Real-frequency Keldysh BS / bubble ratio")
    ax.set_xticks(us)
    ax.set_xlim(1.6, 5.65)
    ax.set_ylim(0.02, 58.0)
    ax.set_title(r"(b) $D{=}9$ Keldysh BS Peak & HWHM Narrowing")
    ax.legend(loc="upper left", ncol=2, frameon=True, framealpha=0.94, fontsize=6.4, columnspacing=0.8, handlelength=1.7)

    # (c) T=0 inter-band exciton binding deepening (D=9 vs D=8, incl. fixed-(U, m_B) controls)
    ax = axes[2]
    t0 = ex["T0_self_consistent_gap"]
    fp1 = ex["fixed_param_controls"]["at_D8_T0_gap_U2p8921_mB1p9129"]
    fp2 = ex["fixed_param_controls"]["at_canonical_U3p0_mB2p0"]
    t15 = ex["T1p5_thermal_gap_zeroT_exciton"]
    cats = [
        "Self-cons.\n" + r"$T{=}0$",
        "Fixed\n(2.89,1.91)",
        "Fixed\n(3.0,2.0)",
        r"$T{=}1.5$" + "\nref. gap",
    ]
    e8 = [t0["D8"]["E_bind"], fp1["D8"]["E_bind"], fp2["D8"]["E_bind"], t15["D8"]["E_bind"]]
    e9 = [t0["D9"]["E_bind"], fp1["D9"]["E_bind"], fp2["D9"]["E_bind"], t15["D9"]["E_bind"]]
    rats = [
        t0["E_bind_ratio_D9_over_D8"],
        fp1["E_bind_ratio_D9_over_D8"],
        fp2["E_bind_ratio_D9_over_D8"],
        t15["E_bind_ratio_D9_over_D8"],
    ]
    x = np.arange(len(cats))
    w = 0.35
    ax.bar(x - w / 2, e8, width=w, color="#5dade2", edgecolor="#1b4f72", linewidth=0.9, label=r"$D=8$ ($c_{\mathrm{inter}} = -2$)")
    ax.bar(x + w / 2, e9, width=w, color="#b03a2e", edgecolor="#641e16", linewidth=0.9, label=r"$D=9$ ($c_{\mathrm{inter}} = -3$)")
    ax.set_yscale("log")
    for xi, v8, v9, rt in zip(x, e8, e9, rats):
        ax.text(xi - w / 2, v8 * 1.24, f"{v8:.4f}", ha="center", va="bottom", fontsize=6.4, color="#1b4f72")
        ax.text(xi + w / 2, v9 * 1.20, f"{v9:.3f}\n({rt:.1f}x)", ha="center", va="bottom", fontsize=6.6, fontweight="bold", color="#922b21")
    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=7.6)
    ax.set_ylabel(r"Inter-band exciton binding $E_{\mathrm{bind}}$")
    ax.set_ylim(5e-4, 4.5)
    ax.set_title(r"(c) $T{=}0$ Exciton Deepening (Fixed & Self-Cons.)")
    ax.legend(loc="upper center", ncol=2, frameon=True, framealpha=0.94, fontsize=7.0)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig2_holonomy_evaporation_d9bs.pdf", metadata=PDF_META)
    plt.close(fig)


def make_fig3(data, fig_dir):
    m3 = data["mod3_valley_susy_bmn_evap"]
    b2a = m3["B2a_valley_stability"]
    b3_ed = m3["Category_B3_noncommuting_operator_valley_ED"]["SU3_exact_Cliff3_2trans_1longCartan_ED"]
    b4 = m3["Category_B4_bmn_fuzzy_sphere_vs_symmetric"]
    tun = m3["B4_partial_deconfinement_fc_suppression_evap"]["microscopic_rank_tunneling"]

    fig, axes = plt.subplots(1, 3, figsize=(13.4, 3.9))

    # (a) Valley lower-bound dichotomy (D=8 vs D=9) + Cliff_3 SU(3) ED
    ax = axes[0]
    for key, n_val, col, mk in [
        ("N_BH_2", 2, "#b03a2e", "o"),
        ("N_BH_3", 3, "#1b4f72", "s"),
        ("N_BH_4", 4, "#117a65", "^"),
    ]:
        rows = b2a[key]["single_brane_1_plus_Nm1_escape_valley"]
        rs = [r["R_half_sum"] for r in rows]
        es8 = [r["E_dirac_over_sum_r"] for r in rows]
        es9 = [r["E_dirac_D9_over_sum_r"] for r in rows]
        b8 = b2a[key]["analytic_triangle_BO_lower_bound_D8"]
        b9 = b2a[key]["analytic_triangle_BO_lower_bound_D9"]
        ax.semilogx(rs, es8, marker=mk, linestyle="-", color=col, markersize=4.6, label=rf"$N{{=}}{n_val}$ $D{{=}}8$ (${b8:+.1f}$)")
        ax.semilogx(rs, es9, marker=mk, linestyle=":", color=col, markersize=4.2, fillstyle="none", label=rf"$N{{=}}{n_val}$ $D{{=}}9$ (${b9:+.1f}$)")

    ed_deg = b3_ed["escape_1_plus_2_degenerate"]
    rs_ed = [r["R"] for r in ed_deg]
    es_ed8 = [r["cutoffs"]["ncut_8"]["full_bfss_BO_plus_operator_shift_over_sum_r"] for r in ed_deg]
    ax.semilogx(rs_ed, es_ed8, "D--", color="#7d3c98", markersize=4.8, label=r"$\mathrm{BO}(D{=}8)+\Delta E_{\mathrm{ED}}(\mathrm{Cliff}_3)/\sum\|r_a\|$")
    ax.axhspan(-2.0, 0.0, color="#fadbd8", alpha=0.28)
    ax.axhline(0.0, color="#333333", linewidth=0.9)
    ax.set_xlabel(r"Valley separation scale $R$")
    ax.set_ylabel(r"Normalized ground energy $E / \sum_a \|r_a\|$")
    ax.set_ylim(-1.8, 13.0)
    ax.set_xlim(1.5, 1300.0)
    ax.set_title(r"(a) $D{=}8$ vs. $D{=}9$ Valleys & $\mathrm{Cliff}_3$ ED")
    ax.legend(loc="upper center", ncol=2, frameon=True, framealpha=0.94, fontsize=5.7, columnspacing=0.6, handlelength=1.5)

    # (b) Converged BMN Myers spinodal windows (two-sided fold bracket) & Hagedorn proxies vs exact 2-loop
    ax = axes[1]
    win04 = b4["myers_tachyonic_spinodal_windows"]["T_0p4_mu_window"]
    win15 = b4["myers_tachyonic_spinodal_windows"]["T_1p5_mu_window"]
    ax.barh([0.4, 1.5], [win04[1] - win04[0], win15[1] - win15[0]], left=[win04[0], win15[0]],
            height=0.14, color="#e74c3c", alpha=0.35, edgecolor="#922b21", linewidth=1.2,
            label=r"Symmetric 2PI branch fold")
    for t_key in ["T_0p4", "T_1p5"]:
        rows = b4["phase_diagram_comparison"][t_key]
        mu_st = [r["mu"] for r in rows if not r["X0_tachyonic_spinodal"]]
        t_st = [r["T"] for r in rows if not r["X0_tachyonic_spinodal"]]
        mu_un = [r["mu"] for r in rows if r["X0_tachyonic_spinodal"]]
        t_un = [r["T"] for r in rows if r["X0_tachyonic_spinodal"]]
        ax.scatter(mu_st, t_st, color="#117a65", s=24, zorder=4, label=r"$X{=}0$ locally stable" if t_key == "T_0p4" else None)
        ax.scatter(mu_un, t_un, color="#b03a2e", marker="x", s=32, linewidths=1.5, zorder=5, label=r"$X{=}0$ beyond branch fold" if t_key == "T_0p4" else None)

    hag = b4["gauged_SUN_BMN_hagedorn_deconfinement"]
    mu_hf = [r["mu"] for r in hag["exact_free_T_H_equals_mu_over_12ln3"]]
    th_hf = [r["T_H_free_exact"] for r in hag["exact_free_T_H_equals_mu_over_12ln3"]]
    hp = hag["2pi_proxy_and_1loop_sensitivity"]
    mu_h2 = [r["mu"] for r in hp]
    th_stat0 = [r["T_H_2pi_stat_P1_0"] for r in hp]
    th_zf0 = [r["T_H_2pi_stat_ZF_P1_0"] for r in hp]
    th_1l = [r["T_H_1loop_onshell_analytic"] for r in hp]
    th_2l = [r["T_H_2loop_exact_SVR_HRSY_320_over_3"] for r in hp]
    ax.plot(mu_hf, th_hf, "s--", color="#1b4f72", markersize=4.4, label=r"Free $T_H^{\mathrm{free}} = \mu/(12\ln 3)$")
    ax.plot(mu_h2, th_stat0, "D-", color="#d35400", markersize=5.0, label=r"$P_1{=}0$ 2PI stat. proxy")
    ax.plot(mu_h2, th_zf0, "^-", color="#7d3c98", markersize=5.0, label=r"$P_1{=}0$ 2PI stat.$+Z_F$")
    ax.plot(mu_h2, th_2l, "P-", color="#2e86c1", markersize=5.2, label=r"Exact 2-loop ($320/3$)")
    ax.plot(mu_h2, th_1l, "o:", color="#117a65", markersize=4.6, fillstyle="none", label=r"1-loop proxy ($621/8$)")
    ax.text(0.5 * (win04[0] + win04[1]), 0.52, f"[{win04[0]:.2f}, {win04[1]:.2f}]", ha="center", va="bottom", fontsize=6.8, color="#922b21")
    ax.text(0.5 * (win15[0] + win15[1]), 1.61, f"[{win15[0]:.2f}, {win15[1]:.2f}]", ha="center", va="bottom", fontsize=6.8, color="#922b21")
    ax.set_xlabel(r"BMN mass deformation $\mu$ ($\lambda = 1$)")
    ax.set_ylabel(r"Temperature $T$")
    ax.set_xlim(0.0, 12.8)
    ax.set_ylim(0.0, 1.92)
    ax.set_title(r"(b) BMN 2PI Branch Fold & Hagedorn")
    ax.legend(loc="center left", bbox_to_anchor=(0.01, 0.56), frameon=True, framealpha=0.94, fontsize=5.5, labelspacing=0.35)

    # (c) 2M-oscillator Franck-Condon exact S_1^{2M} vs 2-level-projected (S_{1,proj})^{2M}
    ax = axes[2]
    tr4 = tun["SU4"]["transitions"]
    tr3 = tun["SU3"]["transitions"]
    ex72 = tun["exact_72level_2M_oscillator_overlap"]
    pr2 = tun["two_level_truncated_renormalized_tensor_multiplicativity_check"]["rows"]
    modes4 = [r["open_string_real_modes_2M"] for r in tr4]
    amp4 = [r["max_inter_rank_coherence_amp"] for r in tr4]
    mic4 = [r["max_intra_rank_micro_coherence_amp"] for r in tr4]
    modes3 = [r["open_string_real_modes_2M"] for r in tr3]
    amp3 = [r["max_inter_rank_coherence_amp"] for r in tr3]
    s1_2m = [r["exact_overlap_S1_pow_2M"] for r in ex72]
    s1p_2m = [r["two_level_projected_overlap_S1proj_pow_2M"] for r in pr2]
    c0 = tun["exact_exponent_c0_per_real_mode"]
    c_fit = tun["SU4_fitted_exponential_rate_c_per_real_mode"]

    ax.semilogy(modes4, mic4, "^--", color="#117a65", markersize=5.2, label=r"Intra-rank micro-coh. ($\approx 1$)")
    ax.semilogy(modes4, s1p_2m, "v-.", color="#7d3c98", markersize=5.0, fillstyle="none", label=r"2-level proj. $(S_{1,\mathrm{proj}})^{2M_{\mathrm{dec}}}$")
    ax.semilogy(modes4, s1_2m, "d:", color="#1b4f72", markersize=5.2, label=rf"Converged 72-lvl $S_1^{{2M_{{\mathrm{{dec}}}}}}$ ($S_1{{=}}{tun['single_mode_fock_overlap_S1']:.3f}$)")
    ax.semilogy(modes4, amp4, "o-", color="#b03a2e", markersize=5.6, label=r"$SU(4)$ toy inter-rank amp.")
    ax.semilogy(modes3, amp3, "s", color="#d35400", markersize=7.2, fillstyle="none", markeredgewidth=1.4, label=r"$SU(3)$ toy inter-rank amp.")
    ax.text(
        0.04, 0.06,
        rf"Toy fit: $c_{{\mathrm{{fit}}}} = {c_fit:.3f}$ ($c_0={c0:.3f}$)" + "\n"
        + rf"$S_1={tun['single_mode_fock_overlap_S1']:.4f}$, $S_{{1,\mathrm{{proj}}}}={tun['two_level_truncated_renormalized_tensor_multiplicativity_check']['S1_two_level_projected']:.4f}$",
        transform=ax.transAxes, ha="left", va="bottom", fontsize=6.6,
        bbox=dict(boxstyle="round,pad=0.24", facecolor="#f8f9f9", edgecolor="#aeb6bf", alpha=0.94),
    )
    ax.set_xlabel(r"Open-string real oscillators $2M_{\mathrm{dec}}$ ($M_{\mathrm{dec}} \to M_{\mathrm{dec}}{+}1$)")
    ax.set_ylabel(r"Overlap / toy coherence amplitude")
    ax.set_xticks(modes4)
    ax.set_ylim(4e-4, 9.5)
    ax.set_title(r"(c) $2M_{\mathrm{dec}}$-Oscillator Franck–Condon Suppression")
    ax.legend(loc="upper center", ncol=2, frameon=True, framealpha=0.94, fontsize=5.8, columnspacing=0.7, handlelength=1.6)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig3_valley_bmn_spinodal.pdf", metadata=PDF_META)
    plt.close(fig)


def make_fig4(data, fig_dir):
    m4 = data["mod4_ikkt_os_and_sk_nogo"]
    hl = m4["euclidean_polar_ikkt_os"]["hartnoll_liu_N2_exact_3d_bochner"]
    det_blk = m4["determinantal_halfline_os_obstruction"]
    det = det_blk["determinantal_GUE_N_sweep"]
    n1_ctrl = det_blk["N1_single_gaussian_control"]
    n3_0 = m4["euclidean_polar_ikkt_os"]["N3_kappa_0p0_control_hmc"]
    n3_2 = m4["euclidean_polar_ikkt_os"]["N3_kappaM_2p0_high_stat_hmc"]

    fig, axes = plt.subplots(1, 3, figsize=(13.4, 3.9))

    # (a) Exact N=2 Hartnoll-Liu polarized IKKT Bochner minimum vs Omega (bosonic 3D SO(3) truncation)
    ax = axes[0]
    scan = hl["Omega_scan"]
    oms = [r["Omega"] for r in scan]
    kmin = [r["min_K_hat"] for r in scan]
    g4min = [r["G4_theta_plus_min_eig"] for r in scan]
    om_c = hl["Omega_c_bochner_exact_zero"]
    om_c_mid = hl["bochner_multigrid_quadrature_sensitivity"]["grids"][1]["Omega_c_continuous_p"]
    om_c_err = math.ceil(hl["bochner_multigrid_quadrature_sensitivity"]["Omega_c_quadrature_spread"] * 1000.0) / 1000.0
    om_g4 = hl["Omega_c_G4_polynomial_threshold"]

    ax.axhspan(-0.15, 0.0, color="#fadbd8", alpha=0.35)
    ax.axhline(0.0, color="#333333", linewidth=1.0)
    ax.plot(oms, kmin, "o-", color="#b03a2e", markersize=5.2, label=r"Bochner $\min_{\vec p}\widehat{K}(\vec p)$")
    ax.plot(oms, g4min, "s--", color="#1b4f72", markersize=4.8, fillstyle="none", label=r"4D poly. $\lambda_{\min}(G_4^{\Theta_+})$")
    ax.axvline(om_c, color="#b03a2e", linestyle=":", linewidth=1.3)
    ax.axvline(om_g4, color="#1b4f72", linestyle=":", linewidth=1.2)
    ax.text(om_c + 0.08, 0.145, rf"$\Omega_{{\mathrm{{HL}},c}} = {om_c_mid:.3f} \pm {om_c_err:.3f}$", rotation=90, ha="left", va="bottom", fontsize=6.6, color="#922b21", fontweight="bold")
    ax.text(om_g4 + 0.08, 0.12, rf"$\Omega_{{\mathrm{{HL}},c}}^{{G_4}} = {om_g4:.3f}$", rotation=90, ha="left", va="bottom", fontsize=7.0, color="#1b4f72")
    ax.text(
        0.50, 0.96,
        "Bosonic 3D SO(3) truncation (16 fermions & SO(7) omitted)",
        transform=ax.transAxes, ha="center", va="top", fontsize=6.0,
        bbox=dict(boxstyle="round,pad=0.20", facecolor="#fef9e7", edgecolor="#d4ac0d", alpha=0.95),
    )
    ax.set_xlabel("Hartnoll\u2013Liu polarization " + r"$\Omega_{\mathrm{HL}}$ ($N=2$ bosonic $SO(3)$)")
    ax.set_ylabel(r"OS positivity diagnostic")
    ax.set_xlim(0.3, 5.2)
    ax.set_ylim(-0.14, 0.39)
    ax.set_title(r"(a) $N{=}2$ Polarized IKKT Bochner Failure")
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=6.9)

    # (b) Universal determinantal positive-half-line OS covariance across GUE N (incl. N=1 Gaussian ctrl)
    ax = axes[1]
    ns = [r["N"] for r in det]
    cov_relu = [-r["cov_relu_halfline"] for r in det]
    cov_cinf = [-r["cov_smooth_Cinf_halfline"] for r in det]
    eig_relu = [-r["min_eig_2x2_relu"] for r in det]
    eig_cinf = [-r["min_eig_2x2_smooth_Cinf"] for r in det]
    ax.loglog([1], [-n1_ctrl["cov_relu_quadrature"]], "*", color="#922b21", markersize=8.5, label=r"$N{=}1$ Gaussian ctrl ($1/2\pi$, no rep.)")
    ax.loglog(ns, cov_relu, "o-", color="#b03a2e", markersize=5.2, label=r"$-\mathrm{Cov}(F_{\mathrm{ReLU}}, \Theta_0 F_{\mathrm{ReLU}}) > 0$")
    ax.loglog(ns, cov_cinf, "s-", color="#1b4f72", markersize=5.0, label=r"$-\mathrm{Cov}(F_{C^\infty}, \Theta_0 F_{C^\infty}) > 0$")
    ax.loglog(ns, eig_relu, "^--", color="#d35400", markersize=4.5, fillstyle="none", label=r"$-\lambda_{\min}(G_{2\times 2}^{\mathrm{ReLU}}) > 0$")
    ax.loglog(ns, eig_cinf, "d:", color="#7d3c98", markersize=4.5, fillstyle="none", label=r"$-\lambda_{\min}(G_{2\times 2}^{C^\infty}) > 0$")
    ax.set_xticks([1] + ns)
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.get_xaxis().set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel(r"GUE matrix rank $N$ (target-space $\lambda \mapsto -\lambda$)")
    ax.set_ylabel(r"Reflection negativity ($-\mathrm{Cov},\,-\lambda_{\min}$)")
    ax.set_ylim(1.2e-3, 6.5)
    ax.set_title(r"(b) Target-Space Half-Line Reflection (GUE)")
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=6.2)

    # (c) N=3 51,200-meas HMC (bosonic 3+1D truncation): cross-validated Rayleigh quotient kappa_M=0 vs kappa_M=2.0 (+6.1% vs HL)
    ax = axes[2]
    cv_k0 = n3_0["cross_validated_rayleigh_quotient"]
    cv_blk = n3_2["cross_validated_rayleigh_quotient"]
    sh_blk = n3_2["myers_shift_kappa2_minus_kappa0"]
    cats = [r"Block $\Theta_+$", r"Block $\Theta_-$", r"Eigcut $X_3{>}0$"]
    y_k0 = [cv_k0["theta_plus"]["cv_rayleigh_mean"], cv_k0["theta_minus"]["cv_rayleigh_mean"], cv_k0["eigcut"]["cv_rayleigh_mean"]]
    e_k0 = [cv_k0["theta_plus"]["cv_rayleigh_se"], cv_k0["theta_minus"]["cv_rayleigh_se"], cv_k0["eigcut"]["cv_rayleigh_se"]]
    y_k2 = [cv_blk["theta_plus"]["cv_rayleigh_mean"], cv_blk["theta_minus"]["cv_rayleigh_mean"], cv_blk["eigcut"]["cv_rayleigh_mean"]]
    e_k2 = [cv_blk["theta_plus"]["cv_rayleigh_se"], cv_blk["theta_minus"]["cv_rayleigh_se"], cv_blk["eigcut"]["cv_rayleigh_se"]]
    x = np.arange(len(cats))
    w = 0.34
    ax.axhspan(-0.85, 0.0, color="#fadbd8", alpha=0.35)
    ax.axhline(0.0, color="#333333", linewidth=1.0)
    k0_k = n3_0["n_meas_total"] / 1000.0
    k2_k = n3_2["n_meas_total"] / 1000.0
    kM_val = n3_2["action_params"]["kappa_M"]
    kM_off_pct = n3_2["action_params"]["kappa_M_rel_offset_vs_HL_pct"]
    ax.bar(x - w / 2, y_k0, yerr=e_k0, width=w, capsize=3.2, color="#5dade2", edgecolor="#1b4f72", linewidth=0.9, label=rf"$\kappa_M{{=}}0$ CV baseline ({k0_k:.1f}k meas.)")
    ax.bar(x + w / 2, y_k2, yerr=e_k2, width=w, capsize=3.2, color="#b03a2e", edgecolor="#641e16", linewidth=0.9, label=rf"$\kappa_M{{=}}{kM_val:.1f}$ CV ($+{kM_off_pct:.1f}\%$ vs. HL; {k2_k:.1f}k)")
    ax.text(
        x[0] + w / 2, y_k2[0] - 0.03,
        rf"$\Delta = {sh_blk['theta_plus']['delta_lambda_cv_rayleigh']:+.2f}$" + "\n"
        + rf"${sh_blk['theta_plus']['shift_z_score_cv_rayleigh']:.1f}\sigma$ shift",
        ha="center", va="top", fontsize=6.1, fontweight="bold", color="#922b21",
    )
    ax.text(x[1] - w / 2 - 0.03, y_k0[1] - 0.025, n3_0["theta_minus_min_eig_parity"], ha="center", va="top", fontsize=6.2, color="#1b4f72", fontweight="bold")
    ax.text(
        x[1] + w / 2 + 0.06, y_k2[1] - 0.025,
        rf"$\Delta = {sh_blk['theta_minus']['delta_lambda_cv_rayleigh']:+.3f}$" + "\n"
        + rf"${sh_blk['theta_minus']['shift_z_score_cv_rayleigh']:.2f}\sigma$ shift" + "\n"
        + "(" + n3_2["seed_A"]["theta_minus_min_eig_parity"] + ")",
        ha="center", va="top", fontsize=5.8, fontweight="bold", color="#922b21",
    )
    ax.text(
        x[2] + w / 2, y_k2[2] - 0.025,
        rf"$\Delta = {sh_blk['eigcut']['delta_lambda_cv_rayleigh']:+.2f}$" + "\n"
        + rf"${sh_blk['eigcut']['shift_z_score_cv_rayleigh']:.2f}\sigma$ shift" + "\n"
        + rf"(${cv_blk['eigcut']['cv_rayleigh_z_score']:.0f}\sigma$ vs 0)",
        ha="center", va="top", fontsize=5.8, fontweight="bold", color="#922b21",
    )
    ax.text(
        0.50, 0.96,
        "Bosonic 3+1D truncation (16 fermions & 6 of 7 SO(7) omitted)\n"
        + rf"$\Theta_-$ switch: odd$\to$even ($G^{{(+)}}_{{11}}$: ${n3_2['block_G11_kappa0']:+.3f}\to{n3_2['block_G11_kappa2_pooled']:+.3f}$)",
        transform=ax.transAxes, ha="center", va="top", fontsize=5.8,
        bbox=dict(boxstyle="round,pad=0.20", facecolor="#fef9e7", edgecolor="#d4ac0d", alpha=0.95),
    )
    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=8.1)
    ax.set_ylabel(r"Cross-validated Rayleigh quotient")
    ax.set_ylim(-0.85, 0.28)
    ax.set_title(r"(c) $N{=}3$ Polar IKKT HMC ($\kappa_M{=}0$ vs. $2.0$)")
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=6.0)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig4_ikkt_bochner_nogo.pdf", metadata=PDF_META)
    plt.close(fig)


def main():
    configure_style()
    root = Path(__file__).resolve().parent.parent
    json_path = root / "python" / "paper8_results.json"
    fig_dir = root / "paper" / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    with open(json_path, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    make_fig1(data, fig_dir)
    make_fig2(data, fig_dir)
    make_fig3(data, fig_dir)
    make_fig4(data, fig_dir)
    for name in [
        "fig1_multiprobe_infall_merger.pdf",
        "fig2_holonomy_evaporation_d9bs.pdf",
        "fig3_valley_bmn_spinodal.pdf",
        "fig4_ikkt_bochner_nogo.pdf",
    ]:
        p = fig_dir / name
        print(f"Generated {name}: {p.stat().st_size} bytes")


if __name__ == "__main__":
    main()
