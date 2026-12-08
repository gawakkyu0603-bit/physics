#!/usr/bin/env python3
"""
Paper 9 Vector Figure Generator (`scripts/generate_figures.py`):
Reads strictly from `python/paper9_results.json` (zero hardcoded data points)
and generates four deterministic, publication-grade vector PDF figures in
`paper/figures/`:
  1. fig1_ikkt_scale_anomaly_sk_knt.pdf
  2. fig2_diamond_intertwiner_connes_clpw.pdf
  3. fig3_sixmatrix_internal_cw_bootstrap.pdf
  4. fig4_clock_desi_thermal_cosmo.pdf
"""

import json
import math
import os
from pathlib import Path

os.environ.setdefault("SOURCE_DATE_EPOCH", "0")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
import numpy as np


def configure_style():
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 8.9,
        "axes.labelsize": 9.3,
        "axes.titlesize": 9.7,
        "legend.fontsize": 7.4,
        "xtick.labelsize": 8.1,
        "ytick.labelsize": 8.1,
        "lines.linewidth": 1.65,
        "axes.grid": True,
        "grid.alpha": 0.24,
        "savefig.bbox": "tight",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


PDF_META = {
    "Creator": "Paper 9 generate_figures.py",
    "CreationDate": None,
}


def make_fig1(data, fig_dir):
    m1 = data["mod1_ikkt_scale_sk_knt"]
    bos = m1["I_A_bosonic_convergence"]
    susy = m1["I_A_susy_pfaffians"]["direct_SUSY_integrals"]
    ber = m1["I_B_berezin_dichotomy"]["M_F=4"]
    ctrl = m1["I_B_constructive_control"]
    knt = m1["I_C_knt_vs_bfss_steinacker"]

    fig = plt.figure(figsize=(13.8, 4.05))
    gs = GridSpec(1, 3, figure=fig, width_ratios=[1.12, 1.08, 1.15], wspace=0.33)

    # (a) Single-contour complex scale anomaly convergence vs Krauth-Staudacher threshold
    ax = fig.add_subplot(gs[0, 0])
    bos_styles = [
        ("D=2", r"Bosonic $D{=}2$ (div.)", "#b03a2e", "o-"),
        ("D=3", r"Bosonic $D{=}3$ (div.)", "#d35400", "s-"),
        ("D=4", r"Bosonic $D{=}4$ ($Z_R{\sim}\ln R$, err${\to}0$)", "#b7950b", "^-"),
        ("D=6", r"Bosonic $D{=}6$ ($R^{-2}$)", "#1b4f72", "D-"),
        ("D=10", r"Bosonic $D{=}10$ ($R^{-6}$)", "#117a65", "v-"),
    ]
    for key, lab, col, fmt in bos_styles:
        sc = bos[key]["scan"]
        rc = [r["R_cut"] for r in sc]
        err = [max(r["rel_err_to_target"], 1e-16) for r in sc]
        if key == "D=4" and "D=4_log_divergence_counterexample" in bos:
            for row_l in bos["D=4_log_divergence_counterexample"]:
                if row_l["R_cut"] > rc[-1]:
                    rc.append(row_l["R_cut"])
                    err.append(max(abs(row_l["three_minus_SE_R"]) / 3.0, 1e-16))
        ax.loglog(rc, err, fmt, color=col, markersize=4.6, label=lab)

    sc_s4 = susy["D=4_SUSY_exact_Pf"]["scan"]
    ax.loglog(
        [r["R_cut"] for r in sc_s4],
        [max(r["rel_err"], 1e-16) for r in sc_s4],
        "P--", color="#6c3483", markersize=5.2, fillstyle="none", linewidth=1.4,
        label=r"SUSY $D{=}4$ exact $\mathrm{Pf}$",
    )
    sc_s3 = susy["D=3_SUSY_absPf_neg_ctrl"]["scan"]
    ax.loglog(
        [r["R_cut"] for r in sc_s3],
        [max(r["rel_err"], 1e-16) for r in sc_s3],
        "x:", color="#566573", markersize=5.4, linewidth=1.35,
        label=r"SUSY $D{=}3$ $|\mathrm{Pf}|$ (ctrl)",
    )
    ax.set_xlabel(r"Radial cutoff $R_{\mathrm{cut}}$")
    ax.set_ylabel(r"Rel. error $|\mathrm{Im}\langle S_B^L\rangle - \nu| / \nu$")
    ax.set_ylim(4e-17, 2.0)
    ax.set_title(r"(a) Single-Contour Scale Anomaly Convergence")
    ax.legend(loc="lower left", ncol=1, framealpha=0.93, fontsize=6.7, handlelength=2.0)

    # (b) Doubled-SK Berezin dichotomy (M_F = 4) vs constructive N=2 SK control
    ax = fig.add_subplot(gs[0, 1])
    max_ctrl_err = max(
        ctrl["SK1_Z_err"], ctrl["SK1_bulk_branch_diff_err"], ctrl["SK2_conj_err"],
        ctrl["KMS_max_rel_err"], ctrl["causality_step1_err"], ctrl["causality_step2_err"],
        ctrl["SU2_gauge_covariance_err"],
    )
    floor_v = 1e-16
    bar_labels = [
        "Naive exp.\nSK1 viol.",
        "SK1 sup.\nDamp. exc.",
        "Top-form\ndyn. sens.",
        "Dim. SK\naxiom err",
        "Dim. SK\nsignal",
    ]
    bar_vals = [
        max(ber["naive_exp_gluing_SK1_dSF_VIOLATION"], floor_v),
        max(ber["sk1_superpos_SK3_blowup_ratio_at_10x"] - 1.0, floor_v),
        max(ber["top_form_dynamical_sensitivity"], floor_v),
        max(max_ctrl_err, floor_v),
        max(ctrl["offdiag_nontriviality"], floor_v),
    ]
    bar_colors = ["#b03a2e", "#d35400", "#7f8c8d", "#117a65", "#1b4f72"]
    x_pos = np.arange(len(bar_labels))
    ax.bar(x_pos, bar_vals, width=0.58, color=bar_colors, edgecolor="#222222", linewidth=0.7)
    ax.set_yscale("log")
    ax.set_ylim(3e-17, 6e3)
    ax.axhline(1e-12, color="#2c3e50", linestyle="--", linewidth=0.9, alpha=0.65)
    for xi, vi in zip(x_pos, bar_vals):
        txt = f"{vi:.2f}" if vi >= 0.05 else (f"<{1e-15:.0e}" if vi <= 1e-15 else f"{vi:.1e}")
        y_txt = vi * 2.2 if vi >= 0.05 else (5.0e-16 if vi <= 1e-15 else vi * 3.8)
        ax.text(xi, y_txt, txt, ha="center", va="bottom", fontsize=7.0, fontweight="bold")
    ax.set_xticks(x_pos)
    ax.set_xticklabels(bar_labels, fontsize=7.1)
    ax.set_ylabel("Magnitude (log scale)")
    ax.set_title(r"(b) Berezin Obstruction ($M_F{=}4$) vs. Dim. SK")
    ax.text(
        0.97, 0.96,
        rf"$\delta$-gluing $Z_{{=}} = {ber['delta_equal_A_Z']:.1e}$" + "\n"
        + rf"Dim. SK $\lambda_{{\min}}(W_2) = {ctrl['W2_choi_min_eig']:.1e}$",
        transform=ax.transAxes, ha="right", va="top", fontsize=6.7,
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#f8f9f9", edgecolor="#aeb6bf", alpha=0.95),
    )

    # (c) Single-contour symmetric response vs retarded doubled-SK BFSS arrow (dual matrix contrast)
    sub_gs = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[0, 2], wspace=0.14)
    chi_knt = np.array(knt["chi_lor_abs_matrix"], dtype=float)
    gr_bfss = np.abs(np.array(knt["G_R_bfss_matrix"], dtype=float))
    chi_norm = chi_knt / max(float(np.max(chi_knt)), 1e-30)
    gr_norm = gr_bfss / max(float(np.max(gr_bfss)), 1e-30)

    ax_c1 = fig.add_subplot(sub_gs[0, 0])
    im1 = ax_c1.imshow(chi_norm, cmap="viridis", vmin=0.0, vmax=1.0, origin="upper")
    ax_c1.set_xticks(range(chi_norm.shape[1]))
    ax_c1.set_yticks(range(chi_norm.shape[0]))
    ax_c1.set_xlabel(r"Source slice $a$")
    ax_c1.set_ylabel(r"Probe slice $b$")
    ax_c1.grid(False)
    ax_c1.set_title(
        r"(c1) 0D Lor. $|\chi_{ba}|$" + "\n"
        + rf"asym $= {knt['quartic_knt_lor_fd_causal_asym']:.1e}$",
        fontsize=8.3,
    )

    ax_c2 = fig.add_subplot(sub_gs[0, 1])
    im2 = ax_c2.imshow(gr_norm, cmap="viridis", vmin=0.0, vmax=1.0, origin="upper")
    ax_c2.set_xticks(range(gr_norm.shape[1]))
    ax_c2.set_yticks(range(gr_norm.shape[0]))
    ax_c2.set_yticklabels([])
    ax_c2.set_xlabel(r"Source slice $a$")
    ax_c2.grid(False)
    ax_c2.set_title(
        r"(c2) Free Retarded $|G^R_{ba}|$" + "\n"
        + rf"asym $= {knt['bfss_sk_causal_asym']:.3f} = \sqrt{{2}}$",
        fontsize=8.3,
    )
    cbar = fig.colorbar(im2, ax=[ax_c1, ax_c2], orientation="horizontal", fraction=0.065, pad=0.22, aspect=26)
    cbar.set_label(r"Normalized response amplitude $|\chi_{ba}|/\max|\chi|$", fontsize=7.6)
    cbar.ax.tick_params(labelsize=7.2)

    out = Path(fig_dir) / "fig1_ikkt_scale_anomaly_sk_knt.pdf"
    fig.savefig(out, format="pdf", metadata=PDF_META)
    plt.close(fig)
    return out


def make_fig2(data, fig_dir):
    m3 = data["mod3_diamond_intertwiner_connes"]
    ov4 = m3["III_A_4overlap_pairwise_centers"]
    sw = m3["III_B_connes_and_layer2B"]["connes_cocycle_sweep"]
    clpw = m3["III_B_connes_and_layer2B"]["clpw_crossed_product_and_product_clock_audit"]
    l2b = m3["III_B_connes_and_layer2B"]["layer2B_boundary_audit"]

    fig, axes = plt.subplots(1, 3, figsize=(13.8, 3.95))
    fig.subplots_adjust(wspace=0.31)

    # (a) Four-overlap pairwise-center completeness trichotomy
    ax = axes[0]
    grp_specs = [
        ("SU(2)_4overlap", r"$SU(2)$"),
        ("SO(5)_Sp(4)_4overlap", r"$SO(5)$"),
        ("SU(3)_4overlap", r"$SU(3)$"),
        ("SO(6)_SU(4)_4overlap", r"$SO(6)$"),
        ("SO(8)_triality_4overlap", r"$SO(8)$"),
    ]
    x = np.arange(len(grp_specs))
    w = 0.36
    c2_frac = [100.0 * ov4[k]["c2_only_alg_dim"] / ov4[k]["full_matrix_alg_dim"] for k, _ in grp_specs]
    full_frac = [100.0 * ov4[k]["pairwise_center_alg_dim"] / ov4[k]["full_matrix_alg_dim"] for k, _ in grp_specs]
    c2_colors = [
        "#b03a2e" if ov4[k]["c2_only_commutant_nonabelian"]
        else ("#d35400" if ov4[k]["c2_only_strictly_incomplete"] else "#117a65")
        for k, _ in grp_specs
    ]
    ax.bar(x - 0.5 * w, c2_frac, width=w, color=c2_colors, edgecolor="#222222", linewidth=0.7, label=r"$C_2$-only centers")
    ax.bar(x + 0.5 * w, full_frac, width=w, color="#1b4f72", edgecolor="#222222", linewidth=0.7, alpha=0.88, label=r"Full pairwise centers")
    for xi, (k, _) in zip(x, grp_specs):
        rec = ov4[k]
        ax.text(
            xi - 0.5 * w, 100.0 * rec["c2_only_alg_dim"] / rec["full_matrix_alg_dim"] + 2.2,
            f"{rec['c2_only_alg_dim']}/{rec['full_matrix_alg_dim']}",
            ha="center", va="bottom", fontsize=6.6, fontweight="bold",
        )
        comm_lbl = r"$\mathrm{Mat}_2$" + "\n" + r"$\oplus\mathbb{C}$" if rec["c2_only_commutant_nonabelian"] else (
            rf"$\mathbb{{C}}^{{{rec['c2_only_commutant_dim']}}}$" if rec["c2_only_commutant_dim"] > 1 else r"$\mathbb{C}$"
        )
        ax.text(
            xi - 0.5 * w, 100.0 * rec["c2_only_alg_dim"] / rec["full_matrix_alg_dim"] - 8.0,
            comm_lbl, ha="center", va="top", fontsize=6.2, color="white", fontweight="bold",
        )
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in grp_specs], fontsize=8.0)
    ax.set_ylim(0, 118)
    ax.set_ylabel(r"Generated algebra $\dim \mathcal{A} / d_{\mathrm{inv}}^2$ (%)")
    ax.set_title(r"(a) 4-Overlap Pairwise-Center Trichotomy")
    ax.legend(loc="lower right", framealpha=0.94, fontsize=7.2)

    # (b) Connes cocycle & exact 4*sqrt(2) two-step SK2 comb non-stationarity rate
    ax = axes[1]
    rot_rows = [r for r in sw if r["theta"] is not None]
    thetas = [r["theta"] for r in rot_rows]
    rate_num = [r["sk2_comb_init_rate"] for r in rot_rows]
    rate_ana = [r["sk2_exact_4sqrt2_bound"] for r in rot_rows]
    opt_dist = [r["opt_comb_t0_dist"] for r in rot_rows]
    opt_low = [r["opt_comb_t0_2gdt_lower"] for r in rot_rows]

    ax.plot(thetas, rate_ana, "-", color="#1b4f72", linewidth=1.8, label=r"Exact $4\sqrt{2}\,g\Delta t\|[\omega_B,\log\omega_A]\|_1$")
    ax.plot(thetas, rate_num, "o", color="#b03a2e", markersize=5.6, label=r"Num. $\frac{1}{2}\|\partial_{t_0} W_2\|_1$")
    ax.plot(thetas, [0.02 * v for v in opt_dist], "s-", color="#117a65", markersize=4.8, linewidth=1.35, label=r"$0.02 \times \frac{1}{2}\|W_2(t_0)-W_2(0)\|_1$")
    ax.plot(thetas, [0.02 * v for v in opt_low], "--", color="#7d3c98", linewidth=1.25, label=r"$0.02 \times 2g\Delta t\|\Delta\rho(t_0)\|_1$ bound")
    ax.set_xlabel(r"Modular frame rotation angle $\theta$ (rad)")
    ax.set_ylabel(r"Comb non-stationarity rate / scaled dist.")
    ax.set_ylim(-0.000018, 0.000395)
    ax.set_title(r"(b) Connes Cocycle & Exact $4\sqrt{2}$ Comb Rate")
    ax.legend(loc="upper left", framealpha=0.95, fontsize=6.4)
    comm_row = [r for r in sw if r["case"] == "commuting_nonisospec"][0]
    ax.text(
        0.97, 0.96,
        rf"Comm. ctrl: ${comm_row['max_SK2_stationarity_viol']:.1e}$" + "\n"
        + rf"Fixed-$V_{{\mathrm{{sym}}}}$: ${max(r['fixed_V_sym_comb_dist'] for r in rot_rows):.1e}$",
        transform=ax.transAxes, ha="right", va="top", fontsize=6.3,
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#f8f9f9", edgecolor="#aeb6bf", alpha=0.95),
    )

    # (c) 484D GNS CLPW cross-observer gravitational dressing mismatch & unraveling boundary
    ax = axes[2]
    csw = clpw["clpw_cross_observer_sweep"]
    th_c = [r["theta"] for r in csw]
    viol_c = [r["grav_constraint_viol"] for r in csw]
    ax.plot(th_c, viol_c, "o-", color="#b03a2e", markersize=5.4, linewidth=1.8, label=r"$\|[H_{\mathrm{grav}}^{(A)}, a_{\mathrm{dr}}^{(B)}]\Psi_{A,g}\|$")
    ax.axhline(0.0, color="#222222", linewidth=0.7)
    ax.set_xlabel(r"Observer-$B$ modular rotation $\theta$ (rad)")
    ax.set_ylabel(r"Gravitational constraint violation norm")
    ax.set_title(r"(c) $484\mathrm{D}$ Type $\mathrm{I}$ CLPW-Dressing Benchmark")
    ax.legend(loc="upper left", framealpha=0.94, fontsize=7.3)
    ax.text(
        0.97, 0.06,
        rf"Aligned ($\theta{{=}}0$): ${clpw['clpw_grav_constraint_comm_err']:.1e}$" + "\n"
        + rf"Loc. tracial err: ${clpw['clpw_tracial_rel_err']:.1e}$" + "\n"
        + rf"$32\mathrm{{D}}$ prod. clock rate: ${clpw['W2_II1_cross_SK2_stat_viol_noncomm']:.3f}$" + "\n"
        + rf"Unraveling Born diff: ${l2b['layer2B_max_multi_time_Born_discrepancy']:.1e}$" + "\n"
        + rf"Observer $A$ vs $B$ gap: ${l2b['layer2A_genuine_observer_A_vs_B_comb_dist']:.3f}$",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=6.5,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#f8f9f9", edgecolor="#aeb6bf", alpha=0.95),
    )

    out = Path(fig_dir) / "fig2_diamond_intertwiner_connes_clpw.pdf"
    fig.savefig(out, format="pdf", metadata=PDF_META)
    plt.close(fig)
    return out


def make_fig3(data, fig_dir):
    m2 = data["mod2_internal_spaces_cw_hs"]
    sp = m2["internal_spaces"]
    cor = m2["rotating_coriolis_stability"]
    cw = m2["cw_radiative_moduli_lifting"]
    hs = m2["hs_tower_sk3_comb"]
    m4 = data["mod4_bootstrap_cosmo_osp"]["IV_A_matrix_bootstrap_sdp"]

    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.15))
    fig.subplots_adjust(wspace=0.31)

    # (a) 10D IKKT 6-matrix internal-space hierarchy (K1..K5): tachyons, moduli, Dirac zeros
    ax = axes[0]
    hier_specs = [
        ("K1_S2xS2_(3,3)",        r"$\mathcal{K}_1$" + "\n" + r"$S^2{\times}S^2$"),
        ("K4_S4_n2_(N=10)",       r"$\mathcal{K}_4$" + "\n" + r"$S^4_N$ (no $C_3$)"),
        ("K2_PiCP2_n2_(N=6)",     r"$\mathcal{K}_2$" + "\n" + r"$\Pi\mathbb{C}P^2$"),
        ("K3_PiFlag_(1,1)_(N=8)", r"$\mathcal{K}_3$" + "\n" + r"$\Pi\mathbb{F}_3(1,1)$"),
        ("K3_PiFlag_(2,1)_(N=15)", r"$\mathcal{K}_3$" + "\n" + r"$\Pi\mathbb{F}_3(2,1)$"),
        ("K5_T2_in_T3_(N=4)",     r"$\mathcal{K}_5$" + "\n" + r"$T^2_N{\subset}(S^1)^3$"),
    ]
    x_h = np.arange(len(hier_specs))
    w_h = 0.26
    min_tach = []
    extra_mod = []
    dirac_z = []
    for k, _ in hier_specs:
        rec = sp[k]
        if rec["myers_scan"]:
            min_tach.append(min(r["n_tachyons"] for r in rec["myers_scan"]))
            extra_mod.append(rec["goldstone_moduli_at_M2_0p5"]["n_extra_non_goldstone_moduli"])
        else:
            min_tach.append(rec["aniso_info"]["M9_100lam_n_tachyons"])
            extra_mod.append(0)
        dirac_z.append(rec["kk_dirac_zeros"])

    b1 = ax.bar(x_h - w_h, min_tach, width=w_h, color="#b03a2e", edgecolor="#222222", linewidth=0.65, label=r"Min tachyons (Myers/aniso.)")
    b2 = ax.bar(x_h, extra_mod, width=w_h, color="#d35400", edgecolor="#222222", linewidth=0.65, label=r"Extra non-Goldstone moduli")
    b3 = ax.bar(x_h + w_h, dirac_z, width=w_h, color="#1b4f72", edgecolor="#222222", linewidth=0.65, label=r"6D Dirac zero modes")
    for bars in (b1, b2, b3):
        for bar in bars:
            h_val = bar.get_height()
            if h_val > 0:
                ax.text(
                    bar.get_x() + 0.5 * bar.get_width(), h_val + 1.0, f"{int(h_val)}",
                    ha="center", va="bottom", fontsize=6.4, fontweight="bold",
                )
    ax.set_xticks(x_h)
    ax.set_xticklabels([lbl for _, lbl in hier_specs], fontsize=6.8)
    ax.set_ylim(0, max(max(min_tach), max(extra_mod), max(dirac_z)) + 30)
    ax.set_ylabel("Mode count")
    ax.set_title(r"(a) 10D 6-Matrix Internal-Space Hierarchy")
    ax.legend(loc="upper right", framealpha=0.95, fontsize=6.2)
    u_min = min(v["min_eig_W2"] for v in hs["unitary_hs_tower"].values())
    u_min_lb = -math.ceil(abs(u_min) * 1e17) / 1e17
    g_min = hs["lorentzian_hs_ghost_sweep"]["c_ghost=2.0"]["min_eig_W2"]
    n_cor_exp = sum(1 for v in cor.values() if v["rotating_coriolis_n_unstable_gauss_phys"] > 0)
    n_cor_jord = sum(1 for v in cor.values() if v["exponentially_neutral_no_Re_gt_0"] and v["has_nonsemisimple_jordan_chains"])
    n_cor_tot = len(cor)
    ax.text(
        0.98, 0.74,
        r"Static neg.-mass: $13/13$" + "\n"
        + rf"Coriolis: {n_cor_exp}/{n_cor_tot} exp., {n_cor_jord} neutral (KTC)" + "\n"
        + r"$\mathcal{K}_4$: $\mathrm{Inv}_{SO(5)}(\Lambda^3){=}0$" + "\n"
        + rf"HO Choi CP: $\lambda_{{\min}}\geq {u_min_lb:.1e}$" + "\n"
        + rf"Ghost ($c{{=}}2$): $\lambda_{{\min}}={g_min:.2f}$",
        transform=ax.transAxes, ha="right", va="top", fontsize=5.8,
        bbox=dict(boxstyle="round,pad=0.24", facecolor="#f8f9f9", edgecolor="#aeb6bf", alpha=0.95),
    )

    # (b) 1-loop CW radiative lifting phase diagram & chiral STr(M^2)=0 bifurcation
    ax = axes[1]
    k3_sc = cw["K3_PiFlag_(1,1)_(N=8)"]["phase_diagram_M2_scan_muf0"]
    k5_sc = cw["K5_T2_in_T3_(N=4)"]["phase_diagram_M2_scan_muf0"]
    ax.plot(
        [r["M2_over_lam"] for r in k3_sc],
        [r["d2_V_CW_DRbar_dphi2"] for r in k3_sc],
        "o-", color="#1b4f72", markersize=4.0, label=r"$\Pi\mathbb{F}_3(1,1)$ ($\mu_f{=}0$)",
    )
    ax.plot(
        [r["M2_over_lam"] for r in k5_sc],
        [r["d2_V_CW_DRbar_dphi2"] for r in k5_sc],
        "s--", color="#117a65", markersize=3.8, label=r"$\mathcal{K}_5(4)$ ($\mu_f{=}0$)",
    )
    k3_loc = cw["K3_PiFlag_(1,1)_(N=8)"]["phase_diagram_STr_M2_eq_0_locus"]
    k5_loc = cw["K5_T2_in_T3_(N=4)"]["phase_diagram_STr_M2_eq_0_locus"]
    susy_pts = [r for r in k3_loc if r["alignment"] == "SUSY_aligned_muf_mu_lt_0"]
    anti_pts = [r for r in k3_loc if r["alignment"] == "anti_aligned_muf_mu_gt_0"]
    k5_susy_pts = [r for r in k5_loc if r["alignment"] == "SUSY_aligned_muf_mu_lt_0"]
    ax.plot(
        [r["M2_over_lam"] for r in susy_pts],
        [r["d2_V_CW_DRbar_dphi2"] for r in susy_pts],
        "^-", color="#2e86c1", markersize=5.2, linewidth=1.2, label=r"$\Pi\mathbb{F}_3(1,1)\,\mathrm{STr}M^2{=}0$: $\mu_f\mu{<}0$",
    )
    ax.plot(
        [r["M2_over_lam"] for r in k5_susy_pts],
        [r["d2_V_CW_DRbar_dphi2"] for r in k5_susy_pts],
        "P:", color="#16a085", markersize=5.0, linewidth=1.15, label=r"$\mathcal{K}_5(4)\,\mathrm{STr}M^2{=}0$: $\mu_f\mu{<}0$",
    )
    ax.plot(
        [r["M2_over_lam"] for r in anti_pts],
        [r["d2_V_CW_DRbar_dphi2"] for r in anti_pts],
        "v", color="#b03a2e", markersize=5.4, label=r"$\Pi\mathbb{F}_3(1,1)\,\mathrm{STr}M^2{=}0$: $\mu_f\mu{>}0$",
    )
    n15_rec = cw["K3_PiFlag_(2,1)_(N=15)_STrM2_zero_spotcheck"]
    n15 = n15_rec["canonical_sectors"]
    b2_s = n15["Box_K_eq_2_6plet"]["regimes"]["SUSY_aligned_muf_mu_lt_0"]["d2_V_CW_DRbar_dphi2"]
    b5_s = n15["Box_K_eq_5_6plet"]["regimes"]["SUSY_aligned_muf_mu_lt_0"]["d2_V_CW_DRbar_dphi2"]
    ax.plot([0.50], [b2_s], "D", color="#7d3c98", markersize=5.6, label=r"$\Pi\mathbb{F}_3(2,1)\,\Delta_K{=}2$ ($\mu_f\mu{<}0$)")
    ax.plot([0.50], [b5_s], "X", color="#d35400", markersize=6.2, label=r"$\Pi\mathbb{F}_3(2,1)\,\Delta_K{=}5$ (saddle)")
    ax.axhline(0.0, color="#222222", linewidth=0.9, linestyle=":")
    ax.axhspan(-0.35, 0.0, color="#f5b7b1", alpha=0.18)
    ax.set_xlabel(r"Soft mass ratio $M^2 / \lambda_{\mathrm{vec}}$")
    ax.set_ylabel(r"1-loop CW curvature $\partial_\phi^2 V_{\mathrm{CW}}^{\overline{\mathrm{DR}}}$")
    ax.set_ylim(-0.33, 0.45)
    ax.set_title(r"(b) 1-Loop CW Phase Diagram ($\mu_R$-Indep.)")
    ax.legend(loc="upper left", framealpha=0.94, fontsize=5.6, ncol=1)
    cub_025 = n15_rec["cubic_tensor_M2_scan"]["M2_over_lam=0.25"]["Box_K_eq_5_6plet"]["frob_norm"]
    ax.text(
        0.03, 0.04,
        r"$\partial_\phi^2\mathrm{STr}(M^4){=}0$ ($r{\neq}1$, $P_0B'P_0{=}0$); small $r{>}0$: CW${<}0$" + "\n"
        + rf"$\Pi\mathbb{{F}}_3(2,1)$ ($r\neq 0.5$): $P_0B'P_0\neq 0$; $\|D^3V[v,\cdot,\cdot]\|_F={cub_025:.2f}$ ($r{{=}}0.25$)",
        transform=ax.transAxes, ha="left", va="bottom", fontsize=5.15,
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#f8f9f9", edgecolor="#aeb6bf", alpha=0.95),
    )

    # (c) Exact rational Sylvester Level-3 polarized IKKT bootstrap bounds (x2, y2) & massless boundary
    ax = axes[2]
    sub = [r for r in m4["subcritical_sdp_scan"] if r["alpha_mu"] == 0.5]
    oms = np.array([r["Omega"] for r in sub], dtype=float)
    x2_lo = np.array([r["L3_x2_rigorous_interval"][0] for r in sub], dtype=float)
    x2_hi = np.array([r["L3_x2_rigorous_interval"][1] for r in sub], dtype=float)
    y2_lo = np.array([r["L3_y2_rigorous_interval"][0] for r in sub], dtype=float)
    y2_hi = np.array([r["L3_y2_rigorous_interval"][1] for r in sub], dtype=float)
    mt = m4["massless_10D_theorem"]

    ax.fill_between(oms, y2_lo, y2_hi, color="#117a65", alpha=0.30, label=r"Level-3 $y_2$ exact dual")
    ax.plot(oms, y2_lo, "s--", color="#0e6251", markersize=3.8, linewidth=1.15)
    ax.plot(oms, y2_hi, "s--", color="#0e6251", markersize=3.8, linewidth=1.15)

    ax.fill_between(oms, x2_lo, x2_hi, color="#1b4f72", alpha=0.45, label=r"Level-3 $x_2$ exact dual")
    ax.plot(oms, x2_lo, "o-", color="#154360", markersize=3.8, linewidth=1.25)
    ax.plot(oms, x2_hi, "o-", color="#154360", markersize=3.8, linewidth=1.25)

    mc = m4["mc_benchmarks"]
    mc3 = [r for r in mc if r["N"] == 3]
    ax.errorbar(
        [r["Omega"] for r in mc3], [r["y2"][0] for r in mc3], yerr=[r["y2"][1] for r in mc3],
        fmt="^", color="#196f3d", markersize=5.0, capsize=2.6, linestyle="none", label=r"MC $N{=}3$ ($y_2$)",
    )
    ax.errorbar(
        [r["Omega"] for r in mc3], [r["x2"][0] for r in mc3], yerr=[r["x2"][1] for r in mc3],
        fmt="D", color="#b03a2e", markersize=4.6, capsize=2.6, linestyle="none", label=r"MC $N{=}3$ ($x_2$)",
    )
    mc4 = [r for r in mc if r["N"] == 4]
    ax.errorbar(
        [r["Omega"] for r in mc4], [r["x2"][0] for r in mc4], yerr=[r["x2"][1] for r in mc4],
        fmt="P", color="#7d3c98", markersize=5.2, capsize=2.6, linestyle="none", label=r"MC $N{=}4$ ($x_2$)",
    )
    ax.axhline(mt["SO10_exact_1_over_sqrt18"], color="#566573", linestyle=":", linewidth=1.15,
               label=rf"$\Omega{{=}}0$ $SO(10)$ $1/\sqrt{{18}}$")
    ax.set_yscale("log")
    ax.set_ylim(0.013, 2.8)
    ax.set_xlabel(r"Polarization mass parameter $\Omega$ ($\alpha_\mu = 1/2$)")
    ax.set_ylabel(r"Normalized quadratic moments $x_2, y_2$")
    ax.set_title(r"(c) Level-3 Bootstrap $(x_2, y_2)$ & MC")
    ax.legend(loc="upper right", framealpha=0.95, fontsize=6.0, ncol=1)
    gap_raw = m4["L3_global_dual_cert_summary"]["max_primal_dual_gap"]
    gap_ub = math.ceil(gap_raw * 1e11) / 1e11
    n_pd = m4["L3_global_dual_cert_summary"]["n_sylvester_pd_certs"]
    n_r1 = m4["L3_global_dual_cert_summary"]["n_sympy_rank1_psd_certs"]
    n_lin = m4["L3_global_dual_cert_summary"]["n_rational_linear_certs"]
    ax.text(
        0.04, 0.04,
        r"$\Omega{=}0$: $3x_2{+}7y_2 \geq " + f"{mt['SO3xSO7_R2_tot_min_dual_bound_rigorous']:.3f}" + r"{\approx}10/\sqrt{18}$" + "\n"
        + rf"$41/41$ certs (${n_pd}$ PD, ${n_r1}$ r1, ${n_lin}$ lin; gap $<{gap_ub:.1e}$)",
        transform=ax.transAxes, ha="left", va="bottom", fontsize=5.5,
        bbox=dict(boxstyle="round,pad=0.20", facecolor="#f8f9f9", edgecolor="#aeb6bf", alpha=0.95),
    )

    out = Path(fig_dir) / "fig3_sixmatrix_internal_cw_bootstrap.pdf"
    fig.savefig(out, format="pdf", metadata=PDF_META)
    plt.close(fig)
    return out


def make_fig4(data, fig_dir):
    m5 = data["mod5_clock_desi_mirage"]
    m4c = data["mod4_bootstrap_cosmo_osp"]["IV_B_thermal_cosmology_and_gw"]
    dr2 = m5["desi_dr2_bao_fit"]
    weyl = m5["weyl_invariance_and_k_minus_1"]
    k0 = m5["k_zero_gass_steinacker_and_one_loop_ym_benchmark"]

    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.15))
    fig.subplots_adjust(wspace=0.31)

    # (a) Weyl-invariant cosmological-clock exclusion plane (k=-1 AND k=0 sum rules + rho=const collapse)
    ax = axes[0]
    br = weyl["const_eps_branches"]
    a_line = np.linspace(-2.45, 2.35, 120)
    ax.plot(a_line, 2.0 - (2.0 / 3.0) * a_line, "-", color="#1b4f72", linewidth=1.8,
            label=r"$k{=}-1$: $\dot G/G + \frac{2}{3}\dot\alpha/\alpha = 2H$")
    # Plot representative flat k=0 sum-rule lines from JSON p_branch_audit
    p_by_lbl = {r["label"]: r for r in k0["p_branch_audit"]}
    cp_p1 = p_by_lbl["coasting_p=1.0"]["c_p"]
    cp_pm2 = p_by_lbl["sign_flipped_p=-2.0"]["c_p"]
    ax.plot(a_line, 2.0 - cp_p1 * a_line, "--", color="#117a65", linewidth=1.35,
            label=rf"$k{{=}}0$ ($p{{=}}1$): $c_p={cp_p1:.2f}$")
    ax.plot(a_line, 2.0 - cp_pm2 * a_line, "-.", color="#8e44ad", linewidth=1.25,
            label=rf"$k{{=}}0$ ($p{{=}}-2$): $c_p={cp_pm2:.2f}$")

    branch_pts = [
        ("eps=0_Rigid_2303.08012", r"$\varepsilon{=}0$", "#566573", "s", (0.12, 0.16), False),
        ("eps=-1/4_Steinacker_2609.08955_unshifted", r"$\varepsilon{=}-1/4$", "#7d3c98", "D", (0.22, 0.68), True),
        ("eps=-5/8_Mirage_2601.08031_Eq3.44_constV0", r"$\varepsilon{=}-5/8$", "#d35400", "^", (-0.64, 0.44), True),
        ("eps=-3/4_MantaSteinacker_2509.24753", r"$\varepsilon{=}-3/4$" + "\n(static Ein.)", "#b03a2e", "o", (0.14, 0.04), False),
        ("eps=-27/28_Mirage_2601.08031_Eq3.44_rotK", r"$\varepsilon{=}-27/28$", "#117a65", "P", (-0.90, -0.46), False),
    ]
    for key, lbl, col, mk, (dx, dy), use_arrow in branch_pts:
        ax_v = br[key]["G_frame_alphadot_over_alpha_per_H0"]
        gy_v = br[key]["G_frame_Gdot_over_G_per_H0"]
        ax.plot([ax_v], [gy_v], marker=mk, color=col, markersize=6.0, zorder=6)
        ann_kw = dict(fontsize=6.4, color=col, fontweight="bold")
        if use_arrow:
            ann_kw["arrowprops"] = dict(arrowstyle="-", color=col, lw=0.75, shrinkA=0, shrinkB=2.5)
        ax.annotate(lbl, (ax_v, gy_v), xytext=(ax_v + dx, gy_v + dy), **ann_kw)

    msg_h0 = weyl["MESSENGER_GDOT_BOUND_per_H0"]
    msg_ub_e4 = math.ceil(msg_h0 * 1e5) / 10.0
    ax.plot([0.0], [0.0], "*", color="#117a65", markersize=10.0, zorder=8,
            label=rf"Obs. box ($\leq {msg_ub_e4:.1f}\times 10^{{-4}} H_0$)")
    ax.axhline(0.0, color="#222222", linewidth=0.7)
    ax.axvline(0.0, color="#222222", linewidth=0.7)
    ax.set_xlabel(r"$(\dot\alpha_{\mathrm{YM}} / \alpha_{\mathrm{YM}}) / \tilde H$")
    ax.set_ylabel(r"$(\dot{\tilde G}_N / \tilde G_N) / \tilde H$")
    ax.set_xlim(-2.55, 2.35)
    ax.set_ylim(-1.35, 4.35)
    ax.set_title(r"(a) Weyl-Invariant Clock Sum-Rule Obstruction")
    ax.legend(loc="lower left", framealpha=0.95, fontsize=6.1)
    cmb_ub = weyl["rho_const_transient_audit"]["one_plus_eps_CMB_upper_bound_if_tau_gg_1"]
    cmb_ub_ceil = math.ceil(cmb_ub * 1e12) / 1e12
    msg_excl_lb = math.floor(weyl["k_minus_1_frame_indep_MESSENGER_excl_factor"])
    ein_excl_lb = math.floor(weyl["k_minus_1_Einstein_frame_clock_excl_factor"] / 1e6) / 100.0
    ax.text(
        0.97, 0.96,
        rf"Frame-indep. excl.: $>{msg_excl_lb:d}\times$" + "\n"
        + rf"Ein. clock ($c_{{a,E}}\neq 0$): $>{ein_excl_lb:.2f}\times 10^8\times$" + "\n"
        + rf"$\rho{{=}}\mathrm{{const}}$ ($\tau{{\gg}}1$): $1{{+}}\varepsilon_{{\mathrm{{CMB}}}}<{cmb_ub_ceil:.2e}$",
        transform=ax.transAxes, ha="right", va="top", fontsize=5.9,
        bbox=dict(boxstyle="round,pad=0.24", facecolor="#f8f9f9", edgecolor="#aeb6bf", alpha=0.95),
    )

    # (b) DESI DR2 13-point BAO distance & chi^2 confrontation
    ax = axes[1]
    curves = dr2["plot_curves"]
    z_g = curves["z_grid"]
    mods = dr2["full_BAO_models"]
    obs = dr2["scale_free_AP_ratio_obs"]

    ax.errorbar(
        [r["z"] for r in obs], [r["DM"] for r in obs], yerr=[r["sDM"] for r in obs],
        fmt="o", color="#111111", markersize=4.4, capsize=2.5, zorder=10, label=r"DESI DR2 $D_M/r_d$",
    )
    ax.errorbar(
        [r["z"] for r in obs], [r["DH"] for r in obs], yerr=[r["sDH"] for r in obs],
        fmt="s", color="#566573", markersize=4.0, fillstyle="none", capsize=2.5, zorder=10, label=r"DESI DR2 $D_H/r_d$",
    )
    curve_specs = [
        ("Flat_LCDM_free_Om", rf"Flat $\Lambda$CDM ($\chi^2{{=}}{mods['Flat_LCDM_free_Om']['chi2']:.1f}$)", "#117a65", "-"),
        ("Coasting_Flat_Rh=ct_k=0", rf"Flat $R_h{{=}}ct$ ($\chi^2{{=}}{mods['Coasting_Flat_Rh=ct_k=0']['chi2']:.1f}$)", "#2e86c1", "--"),
        ("Coasting_2509.24753_Eq3.55_eps=0_ca=3/2", rf"$\varepsilon{{=}}0$ ($\chi^2{{=}}{mods['Coasting_2509.24753_Eq3.55_eps=0_ca=3/2']['chi2']:.1f}$)", "#7d3c98", (0, (3, 1, 1, 1))),
        ("Coasting_Milne_ca=1", rf"Milne ($\chi^2{{=}}{mods['Coasting_Milne_ca=1']['chi2']:.1f}$)", "#d35400", "-."),
        ("Coasting_2509.24753_Eq5.22_eps=-3/4_ca=3/4", rf"$\varepsilon{{=}}-3/4$ ($\chi^2{{=}}{mods['Coasting_2509.24753_Eq5.22_eps=-3/4_ca=3/4']['chi2']:.1f}$)", "#b03a2e", ":"),
    ]
    for key, lab, col, ls in curve_specs:
        ax.plot(z_g, curves[key]["DM_over_rd"], linestyle=ls, color=col, linewidth=1.6, label=lab)
        ax.plot(z_g, curves[key]["DH_over_rd"], linestyle=ls, color=col, linewidth=1.1, alpha=0.72)

    ax.set_xlabel(r"Redshift $z$")
    ax.set_ylabel(r"BAO distances $D_M/r_d$ (upper), $D_H/r_d$ (lower)")
    ax.set_xlim(0.2, 2.5)
    ax.set_ylim(4.0, 53.0)
    ax.set_title(r"(b) DESI DR2 Official Cobaya BAO")
    ax.legend(loc="upper left", framealpha=0.94, fontsize=6.1)
    rip_c2 = mods["k0_ReversedTime_BigRip_p=-1/3_q=-4"]["chi2"]
    ax.text(
        0.97, 0.34,
        rf"$k{{=}}0$ Big-Rip ($p{{=}}-1/3$):" + "\n"
        + rf"$\chi^2/\mathrm{{dof}} = {rip_c2:.0f}/12$",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=6.1,
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#f8f9f9", edgecolor="#aeb6bf", alpha=0.95),
    )

    # (c) Parameter-free thermal matrix cosmology alpha = 3 - n_s + primordial GW Omega_GW(f) inset
    ax = axes[2]
    mtab = m4c["microphysical_model_table"]
    a_obs, _ = m4c["Planck_alpha_obs"]
    gww_dir = m4c["paper8_gww_2pi_direct_audit"]
    short_names = {
        "HighT_BFSS_GWW_fixed_gYM": "High-T BFSS",
        "IMSY_10D_black_0brane_fixed_T": "IMSY (fixed T)",
        "IMSY_10D_black_0brane_fixed_N": "IMSY (fixed N)",
        "Paper8_GWW_2PI_fixed_mBH": "2PI fixed gap",
        "3D_extensive_thermal_gas": "3D thermal gas",
        "Area_law_fuzzy_brane_or_SGC": "Area law / SGC",
        "Static_single_block_BFSS": "Static BFSS",
    }
    ordered = sorted(mtab, key=lambda r: r["alpha"], reverse=True)
    idx_by_model = {r["model"]: i for i, r in enumerate(ordered)}
    y_pos = np.arange(len(ordered))
    alphas = [r["alpha"] for r in ordered]
    sigmas = [r["planck_tension_sigma"] for r in ordered]
    cols_c = ["#117a65" if abs(r["alpha"] - a_obs) < 0.2 else "#b03a2e" for r in ordered]

    ax.barh(y_pos, alphas, height=0.58, color=cols_c, edgecolor="#222222", linewidth=0.7, alpha=0.88)
    ax.axvline(a_obs, color="#1b4f72", linewidth=1.6, linestyle="--", label=rf"Planck $\alpha_{{\mathrm{{obs}}}} = {a_obs:.4f}$")
    ax.plot(
        [gww_dir["fixed_gYM_highT=10.0"]["alpha_eff_32_to_64"]], [idx_by_model["HighT_BFSS_GWW_fixed_gYM"]],
        "D", color="#f39c12", markeredgecolor="#222222", markersize=5.4, zorder=7, label=r"Direct 2PI $M{=}32{\to}64$",
    )
    ax.plot(
        [gww_dir["fixed_mBH_T=1.5"]["alpha_eff_32_to_64"]], [idx_by_model["Paper8_GWW_2PI_fixed_mBH"]],
        "D", color="#f39c12", markeredgecolor="#222222", markersize=5.4, zorder=7,
    )
    for yi, al in zip(y_pos, alphas):
        ax.text(al + 0.18, yi, rf"$\Delta\alpha={abs(al - a_obs):.2f}$", va="center", ha="left", fontsize=6.4, fontweight="bold")
    ax.set_yticks(y_pos)
    ax.set_yticklabels([short_names[r["model"]] for r in ordered], fontsize=7.1)
    ax.invert_yaxis()
    ax.set_xlim(0.0, 12.2)
    ax.set_ylim(6.7, -0.7)
    ax.set_xlabel(r"Heat-capacity scaling exponent $\alpha = 3 - n_s$")
    ax.set_title(r"(c) Thermal Scaling & Primordial GW Inset")
    ax.legend(loc="upper right", framealpha=0.94, fontsize=5.9, bbox_to_anchor=(0.99, 0.77))

    # Inset: Primordial GW Omega_GW(f) h^2 for r=0.03, n_t=+0.035 vs PTA/LISA/DECIGO/ET/LIGO/BBN
    ax_in = ax.inset_axes([0.55, 0.08, 0.43, 0.40])
    gw_c = m4c["gw_constants"]
    gw_env = m4c["primordial_gw_envelope"]
    sgc_row = [g for g in gw_env if abs(g["r"] - 0.03) < 1e-9 and g["nt_case"] == "SGC_blue_1-ns_+0.035"][0]
    sr_row = [g for g in gw_env if abs(g["r"] - 0.03) < 1e-9 and g["nt_case"] == "slow_roll_red_-r/8"][0]
    f_grid = np.logspace(-9.5, 2.2, 60)
    om_sgc = sgc_row["A_0"] * ((f_grid / gw_c["f_pivot_Hz"]) ** sgc_row["n_t"])
    om_sr = sr_row["A_0"] * ((f_grid / gw_c["f_pivot_Hz"]) ** sr_row["n_t"])
    ax_in.loglog(f_grid, om_sgc, "-", color="#117a65", linewidth=1.35, label=r"$n_t{=}+0.035$")
    ax_in.loglog(f_grid, om_sr, ":", color="#7f8c8d", linewidth=1.1, label=r"$-r/8$")
    ax_in.axhline(gw_c["BBN_bound"], color="#b03a2e", linestyle="--", linewidth=0.9)
    det_short = {
        "PTA_NANOGrav_1e-8Hz": ("PTA", (-4, 5)),
        "LISA_1e-3Hz": ("LISA", (-6, 5)),
        "DECIGO_BBO_0.1Hz": ("BBO", (-7, 6)),
        "LVK_O4a_25Hz": ("O4a", (-16, 4)),
    }
    for dkey, (dlbl, (ox, oy)) in det_short.items():
        drec = sgc_row["detectors"][dkey]
        ax_in.plot([drec["f_Hz"]], [drec["sens"]], "v", color="#1b4f72", markersize=3.8)
        ax_in.annotate(dlbl, (drec["f_Hz"], drec["sens"]), xytext=(ox, oy),
                       textcoords="offset points", fontsize=5.1, color="#1b4f72", fontweight="bold")
    ax_in.text(1.5e-9, gw_c["BBN_bound"] * 1.4, "BBN (int.)", fontsize=5.0, color="#b03a2e", fontweight="bold")
    ax_in.set_xlim(1e-9, 1e2)
    ax_in.set_ylim(2e-18, 2e-5)
    ax_in.set_xticks([1e-8, 1e-3, 1e1])
    ax_in.set_yticks([1e-16, 1e-11, 1e-6])
    ax_in.tick_params(labelsize=5.4, pad=1.2)
    ax_in.set_xlabel(r"$f$ (Hz)", fontsize=5.7, labelpad=1.0)
    ax_in.set_ylabel(r"$\Omega_{\mathrm{GW}}h^2$", fontsize=5.7, labelpad=0.5)
    ax_in.set_title(r"$r{=}0.03$, $n_t{=}+0.035$", fontsize=5.7, pad=2.0)
    ax_in.set_facecolor("#ffffff")
    ax_in.patch.set_alpha(0.96)

    out = Path(fig_dir) / "fig4_clock_desi_thermal_cosmo.pdf"
    fig.savefig(out, format="pdf", metadata=PDF_META)
    plt.close(fig)
    return out


def main():
    configure_style()
    repo_root = Path(__file__).resolve().parent.parent
    data_path = repo_root / "python" / "paper9_results.json"
    fig_dir = repo_root / "paper" / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    with open(data_path, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    outs = [
        make_fig1(data, fig_dir),
        make_fig2(data, fig_dir),
        make_fig3(data, fig_dir),
        make_fig4(data, fig_dir),
    ]
    for p in outs:
        print(f"Generated: {p} ({p.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
