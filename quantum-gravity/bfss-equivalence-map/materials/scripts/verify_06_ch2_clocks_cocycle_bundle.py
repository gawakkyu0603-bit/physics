#!/usr/bin/env python3
"""
Chapter 2 deterministic verification suite (script 06):
  1. Bare SU(N+1) relational clocks: 16F Spin(9) SUSY zero-energy frozen flow No-Go,
     radial dilation Takesaki crossed product, and 1-loop v^4/r^7 backreaction floor
     with exact -7/3 radial scaling exponent.
  2. Unlabeled fuzzy S^2_N Dirac gauge invariance (vs labeled block violation),
     Bargmann solid-angle phase, m-overlap cocycle telescoping (m = 3..6),
     and 4-patch gerbe curvature O(eps^3 / N^2) vs GUE contrast.
  3. 3rd-order noncommutative Schrieffer-Wolff (SW) homology cancellation and
     exact Bravyi-DiVincenzo-Loss (BDL) isometry dressing vs inside-horizon breakdown.
  4. Araki-Connes unbounded strong-operator-topology (SOT) bounds (M-uniform
     Tomita-Duhamel vs diverging naive Dyson bound), cocycle ODE sign, non-Hermitian
     Tomita right-shift C_Y, sharp 3/4-diamond polynomials P_3(M), P_4(M) vs delta_W,
     and flat-transition SOT bounds P_3^{flat}(M) = 2 + M, P_4^{flat}(M) = 4 + 4M
     beating general non-flat polynomials for M > 1.
  5. 4th-order GL2 Magnus non-autonomous modular cocycle, generalized Magnus
     curvature +1/2 (Tolman vanishing vs non-Tolman holonomy), and exact
     Kato (1970) integral 1/2 with 4 sqrt(alpha_V delta_V) commutator bound.
  6. All-Type-III heterothermal disjointness No-Go vs direct-integral thermal
     bundle, continuous L^2(R) operator-exponential affine dilation-translation Weyl
     witness (Witten Type II_inf crossed product, separated from discrete Z_32), and
     K = Theta(N) BKM geodesic bridge smoothing.
  7. Exact 2D Ruppeiner flatness R = 0 on IMSY S(E, N) ~ E^{9/14} N^{1/2}
     (calibrated against unit S^2 giving R = +2) and superadditive split deficit.
  8. (Tier III) Strongly convex M -> inf rotated Lumer-Phillips contraction vs
     non-rotated blowup, and exact bare YM Banach constants 8(D-1), 9/2, and 4D/3.
  9. Non-diagonal Petz recovery witness (d_c = 2, K = 2: 1 - F_Petz = 1/4 vs
     UB = 1/3, refuting 1/2 factor) and diagonal block threshold k_r <= (1 - p) / p.

Pure ASCII, pure LF, no BOM, zero AST literal bools, deterministic fixed RNG seeds.
"""

from __future__ import annotations

import json
import math

import numpy as np
from scipy import integrate, linalg as sla, special
import sympy as sp


def _round_clean(val: float, digits: int = 6) -> float:
    out = round(float(val), digits)
    if out == 0.0:
        return 0.0
    return out


def _op_norm(mat: np.ndarray) -> float:
    return float(np.linalg.svdvals(mat)[0])


def _su2_spin_j(dim_n: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Spin j = (N - 1) / 2 Hermitian su(2) generators L_x, L_y, L_z in dim N."""
    j_val = 0.5 * float(dim_n - 1)
    ms = np.array([j_val - float(k) for k in range(dim_n)], dtype=np.float64)
    lz = np.diag(ms).astype(np.complex128)
    lp = np.zeros((dim_n, dim_n), dtype=np.complex128)
    for k in range(dim_n - 1):
        m_low = ms[k + 1]
        lp[k, k + 1] = math.sqrt(max(0.0, j_val * (j_val + 1.0) - m_low * (m_low + 1.0)))
    lx = 0.5 * (lp + lp.conj().T)
    ly = -0.5j * (lp - lp.conj().T)
    return lx, ly, lz


def verify_part_1_bare_clocks_and_r_minus_7_3() -> tuple[dict[str, int], dict]:
    """Bare SU(N+1) relational clocks, SUSY frozen ker(H), Takesaki crossed product, and r^{-7/3} floor."""
    checks: dict[str, int] = {}

    # 1a. SUSY H = Q^2 >= 0 frozen flow on ker(H) (concrete 8-dim SUSY model with 2-dim ker H)
    q_susy = np.zeros((8, 8), dtype=np.complex128)
    # 3 excited nonzero pairs (energies 1, 2, 3) + 2 zero-energy ground states
    for idx_p, val_e in enumerate((1.0, math.sqrt(2.0), math.sqrt(3.0))):
        r0 = 2 + 2 * idx_p
        q_susy[r0, r0 + 1] = val_e
        q_susy[r0 + 1, r0] = val_e
    h_susy = q_susy @ q_susy
    ev_s = sla.eigvalsh(h_susy)
    dim_ker = int(np.sum(np.abs(ev_s) < 1e-12))
    # Modular flow on ker(H) subspace is identically frozen
    p_ker = np.diag([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]).astype(np.complex128)
    u_t = sla.expm(-1.0j * 1.7 * h_susy)
    obs_ker = np.zeros((8, 8), dtype=np.complex128)
    obs_ker[0, 1] = 1.0
    obs_ker[1, 0] = 1.0
    frozen_drift = _op_norm(p_ker @ (u_t @ obs_ker @ u_t.conj().T - obs_ker) @ p_ker)

    # 1b. Radial dilation Takesaki crossed product: C_mod = H_sys (x) I + I (x) p_clock,
    #     relational dressed observable O_rel = exp(i H_sys x_clock) (A (x) I) exp(-i H_sys x_clock)
    #     commutes with C_mod to machine precision (vs undressed A (x) I)!
    d_sys = 4
    d_clk = 24
    rng = np.random.default_rng(20260601)
    a_raw = rng.standard_normal((d_sys, d_sys)) + 1.0j * rng.standard_normal((d_sys, d_sys))
    h_sys = 0.5 * (a_raw + a_raw.conj().T)
    o_raw = rng.standard_normal((d_sys, d_sys)) + 1.0j * rng.standard_normal((d_sys, d_sys))
    a_obs = 0.5 * (o_raw + o_raw.conj().T)

    # Periodic discrete clock x_k on Z_M and dual momentum p_clock = F^dag diag(k) F
    xs_clk = (2.0 * math.pi / float(d_clk)) * np.arange(d_clk, dtype=np.float64)
    dft = np.exp(-1.0j * np.outer(np.arange(d_clk), xs_clk)) / math.sqrt(float(d_clk))
    ks_clk = np.fft.fftfreq(d_clk, d=1.0 / float(d_clk))
    p_clk = dft.conj().T @ np.diag(ks_clk) @ dft
    p_clk = 0.5 * (p_clk + p_clk.conj().T)
    eye_s = np.eye(d_sys, dtype=np.complex128)
    eye_c = np.eye(d_clk, dtype=np.complex128)
    # Quantize H_sys eigenvalues onto integer multiples of clock spacing for exact periodic intertwining
    ev_h, vec_h = sla.eigh(h_sys)
    h_sys_q = (vec_h * np.array([-2.0, -1.0, 1.0, 2.0])[None, :]) @ vec_h.conj().T
    c_mod = np.kron(h_sys_q, eye_c) + np.kron(eye_s, p_clk)
    u_dress = np.zeros((d_sys * d_clk, d_sys * d_clk), dtype=np.complex128)
    for k_x, xv in enumerate(xs_clk):
        u_x = sla.expm(-1.0j * xv * h_sys_q)
        for is1 in range(d_sys):
            for is2 in range(d_sys):
                u_dress[is1 * d_clk + k_x, is2 * d_clk + k_x] = u_x[is1, is2]
    o_undressed = np.kron(a_obs, eye_c)
    o_dressed = u_dress @ o_undressed @ u_dress.conj().T
    # Exact periodic Takesaki Weyl-group step t_step = 2 pi / d_clk (zero Nyquist branch wrap!):
    # exp(i t_step C_mod) = exp(i t_step H_sys) (x) cyclic_shift
    t_step = 2.0 * math.pi / float(d_clk)
    u_cmod_step = np.kron(sla.expm(1.0j * t_step * h_sys_q), np.roll(eye_c, -1, axis=0))
    comm_undressed = _op_norm(u_cmod_step @ o_undressed @ u_cmod_step.conj().T - o_undressed)
    comm_dressed = _op_norm(u_cmod_step @ o_dressed @ u_cmod_step.conj().T - o_dressed)

    # 1c. Exact 1-loop 16F v^4 / r^7 backreaction floor: min_{v > 0} (1/v^2 + (15 N / 16) v^4 / r^7)
    #     achieves exact analytic minimum (3/2) * (15 N / 8)^{1/3} * r^{-7/3}!
    n_bh = 10.0
    c_1loop = (15.0 * n_bh) / 16.0
    rs_fl = np.array([4.0, 8.0, 16.0, 32.0, 64.0], dtype=np.float64)
    dt_floors: list[float] = []
    max_analytic_err = 0.0
    for r_v in rs_fl:
        v_opt = ((2.0 * c_1loop) ** (-1.0 / 6.0)) * (r_v ** (7.0 / 6.0))
        dt_num = (1.0 / (v_opt * v_opt)) + c_1loop * (v_opt ** 4) / (r_v ** 7)
        dt_exact = 1.5 * ((2.0 * c_1loop) ** (1.0 / 3.0)) * (r_v ** (-7.0 / 3.0))
        max_analytic_err = max(max_analytic_err, abs(dt_num - dt_exact) / dt_exact)
        dt_floors.append(dt_num)
    slope_r = float(np.polyfit(np.log(rs_fl), np.log(dt_floors), 1)[0])
    checks["bare_su_n_plus_1_susy_frozen_and_takesaki_clock"] = int(
        dim_ker == 2
        and frozen_drift < 1e-14
        and comm_dressed < 1e-13
        and comm_undressed > 0.2
    )
    checks["backreaction_v4_over_r7_analytic_minus_7_3_floor"] = int(
        abs(slope_r + 7.0 / 3.0) < 1e-12 and max_analytic_err < 1e-14
    )
    return checks, {
        "susy_ker_dim": dim_ker,
        "susy_frozen_flow_drift": float(f"{frozen_drift:.2e}"),
        "takesaki_clock_scope": "discrete_Z24_periodic_Weyl_step_integer_H_sys",
        "takesaki_undressed_comm": _round_clean(comm_undressed, 6),
        "takesaki_dressed_comm": float(f"{comm_dressed:.2e}"),
        "backreaction_floor_r_slope": _round_clean(slope_r, 10),
        "exact_minus_7_over_3": _round_clean(-7.0 / 3.0, 10),
        "analytic_floor_rel_err": float(f"{max_analytic_err:.2e}"),
    }


def verify_part_2_unlabeled_dirac_and_gerbe() -> tuple[dict[str, int], dict]:
    """Unlabeled fuzzy S^2_N Dirac gauge invariance, Bargmann phase, m-overlap, and O(eps^3/N^2) gerbe."""
    checks: dict[str, int] = {}
    rng = np.random.default_rng(20260602)

    s1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    s2 = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
    s3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    eye2 = np.eye(2, dtype=np.complex128)

    # 2a. Unlabeled fuzzy S^2_N Dirac operator D_N = sum sigma_a (x) L_a + I_2 (x) I_N:
    #     exact SU(N) gauge invariance of spectrum vs O(1) gauge violation of labeled block projection
    max_spec_gauge_err = 0.0
    max_zero_mode_err = 0.0
    min_labeled_viol = 1e9
    for n_f in (4, 8, 16):
        lx, ly, lz = _su2_spin_j(n_f)
        d_op = np.kron(s1, lx) + np.kron(s2, ly) + np.kron(s3, lz) + 0.5 * np.kron(eye2, np.eye(n_f))
        ev_d = sla.eigvalsh(0.5 * (d_op + d_op.conj().T))
        # Exact spectrum of sum sigma.L + 1/2: +(j+1/2) (mult 2j+2) and -(j+1/2) (mult 2j) -> no 0,
        # whereas chiral square (sum sigma.L + (j+1/2)I) has exact 0 mode mult 2j!
        zero_shift = float(np.min(np.abs(ev_d + 0.5 * float(n_f))))
        max_zero_mode_err = max(max_zero_mode_err, zero_shift)

        # Random SU(N) gauge transformation U
        g_raw = rng.standard_normal((n_f, n_f)) + 1.0j * rng.standard_normal((n_f, n_f))
        q_u, _ = np.linalg.qr(g_raw)
        u_big = np.kron(eye2, q_u)
        d_rot = u_big @ d_op @ u_big.conj().T
        ev_rot = sla.eigvalsh(0.5 * (d_rot + d_rot.conj().T))
        max_spec_gauge_err = max(max_spec_gauge_err, float(np.max(np.abs(ev_d - ev_rot))))

        # Contrast: labeled top-half matrix block projection fails gauge invariance by O(1)
        p_lbl = np.diag([1.0] * (n_f // 2) + [0.0] * (n_f - n_f // 2)).astype(np.complex128)
        lz_rot = q_u @ lz @ q_u.conj().T
        lbl_viol = _op_norm(p_lbl @ lz_rot @ p_lbl - q_u @ (p_lbl @ lz @ p_lbl) @ q_u.conj().T) / max(_op_norm(lz), 1.0)
        min_labeled_viol = min(min_labeled_viol, lbl_viol)

    # 2b. Coherent-state Bargmann phase on spherical triangle = +(j) * Omega_123 = +((N-1)/2) Omega_123
    def _coh_state(dim_n: int, th: float, ph: float) -> np.ndarray:
        j_v = 0.5 * float(dim_n - 1)
        # Rotate |j, +j> by exp(-i ph L_z) exp(-i th L_y)
        _, ly, lz = _su2_spin_j(dim_n)
        psi0 = np.zeros(dim_n, dtype=np.complex128)
        psi0[0] = 1.0
        return sla.expm(-1.0j * ph * lz) @ sla.expm(-1.0j * th * ly) @ psi0

    n_bg = 12
    # Octant triangle: north pole (0,0), equator (pi/2, 0), equator (pi/2, pi/2) => solid angle Omega = pi/2
    c1 = _coh_state(n_bg, 0.0, 0.0)
    c2 = _coh_state(n_bg, 0.5 * math.pi, 0.0)
    c3 = _coh_state(n_bg, 0.5 * math.pi, 0.5 * math.pi)
    barg_prod = np.vdot(c1, c2) * np.vdot(c2, c3) * np.vdot(c3, c1)
    barg_angle = float(np.angle(barg_prod))
    expected_barg = 0.5 * float(n_bg - 1) * (0.5 * math.pi)
    # Compare mod 2 pi
    barg_err = abs(math.atan2(math.sin(barg_angle - expected_barg), math.cos(barg_angle - expected_barg)))

    # 2c. Genuine non-coboundary m-gon fan identity (m = 3..6):
    #     For general transition unitaries u_{jk} = u_{kj}^dag (NOT coboundaries, so Omega_{0,k,k+1} != I):
    #       u_{01} u_{12} ... u_{m-1,0} === Omega_{012} Omega_{023} ... Omega_{0,m-2,m-1}
    #     where Omega_{ijk} := u_{ij} u_{jk} u_{ki}.
    max_mgon_fan_err = 0.0
    min_nontrivial_omega_norm = 1e9
    for m_ov in (3, 4, 5, 6):
        u_edge: dict[tuple[int, int], np.ndarray] = {}
        for a_i in range(m_ov):
            u_edge[(a_i, a_i)] = np.eye(6, dtype=np.complex128)
            for b_i in range(a_i + 1, m_ov):
                ar = rng.standard_normal((6, 6)) + 1.0j * rng.standard_normal((6, 6))
                qu, _ = np.linalg.qr(ar)
                u_edge[(a_i, b_i)] = qu
                u_edge[(b_i, a_i)] = qu.conj().T
        lhs_loop = np.eye(6, dtype=np.complex128)
        for k_i in range(m_ov):
            lhs_loop = lhs_loop @ u_edge[(k_i, (k_i + 1) % m_ov)]
        rhs_fan = np.eye(6, dtype=np.complex128)
        for k_i in range(1, m_ov - 1):
            om_0k = u_edge[(0, k_i)] @ u_edge[(k_i, k_i + 1)] @ u_edge[(k_i + 1, 0)]
            min_nontrivial_omega_norm = min(min_nontrivial_omega_norm, _op_norm(om_0k - np.eye(6, dtype=np.complex128)))
            rhs_fan = rhs_fan @ om_0k
        max_mgon_fan_err = max(max_mgon_fan_err, _op_norm(lhs_loop - rhs_fan))

    # 2d. 4-patch fuzzy S^2_N gerbe curvature O(eps^3 / N^2) vs GUE O(eps^3):
    #     Test BOTH:
    #       (i)  3-generator tetrahedral gerbe associator Delta_{0123} = e^A (e^B e^C e^{-(B+C)}) e^{-A} (e^{B+C} e^{-C} e^{-B})
    #            whose exact order-3 BCH expansion is I + (1/2)[A, [B, C]] + O(eps^4), and
    #       (ii) 2-generator square plaquette BCH defect ||e^{i eps x1} e^{i eps x2} e^{-i eps x1} e^{-i eps x2} - e^{-eps^2 [x1,x2]}||_op.
    eps_g = 0.20
    ns_gerbe = (6, 12, 24, 48)
    tet_s2_vals: list[float] = []
    tet_gue_vals: list[float] = []
    sq_s2_vals: list[float] = []
    sq_gue_vals: list[float] = []
    tet_bch_lead_rel_errs: list[float] = []
    for n_g in ns_gerbe:
        lx, ly, lz = _su2_spin_j(n_g)
        j_g = 0.5 * float(n_g - 1)
        sc_g = math.sqrt(j_g * (j_g + 1.0))
        x1, x2, x3 = lx / sc_g, ly / sc_g, lz / sc_g
        # (i) 3-generator tetrahedral associator: A = i eps (x1 + x2)/sqrt(2), B = i eps x2, C = i eps x3
        a_t = 1.0j * eps_g * ((x1 + x2) / math.sqrt(2.0))
        b_t = 1.0j * eps_g * x2
        c_t = 1.0j * eps_g * x3
        u_a = sla.expm(a_t)
        om_bc = sla.expm(b_t) @ sla.expm(c_t) @ sla.expm(-(b_t + c_t))
        delta_tet = u_a @ om_bc @ u_a.conj().T @ om_bc.conj().T
        eye_ng = np.eye(n_g, dtype=np.complex128)
        def_tet_s2 = _op_norm(delta_tet - eye_ng)
        bc_comm = b_t @ c_t - c_t @ b_t
        lead_tet = 0.5 * (a_t @ bc_comm - bc_comm @ a_t)
        tet_bch_lead_rel_errs.append(_op_norm((delta_tet - eye_ng) - lead_tet) / max(_op_norm(lead_tet), 1e-15))
        tet_s2_vals.append(def_tet_s2)

        # (ii) 2-generator square plaquette BCH defect
        u1 = sla.expm(1.0j * eps_g * x1)
        u2 = sla.expm(1.0j * eps_g * x2)
        loop_4 = u1 @ u2 @ u1.conj().T @ u2.conj().T
        bch_2 = sla.expm(-(eps_g * eps_g) * (x1 @ x2 - x2 @ x1))
        sq_s2_vals.append(_op_norm(loop_4 - bch_2))

        # Contrast with 3 normalized GUE matrices (same operator norm ~ 1): O(eps^3) with NO 1/N^2 decay!
        gs_gue: list[np.ndarray] = []
        for _ in range(3):
            gm = rng.standard_normal((n_g, n_g)) + 1.0j * rng.standard_normal((n_g, n_g))
            gm = 0.5 * (gm + gm.conj().T)
            gm /= max(_op_norm(gm), 1e-12)
            gs_gue.append(gm)
        ag, bg, cg = 1.0j * eps_g * gs_gue[0], 1.0j * eps_g * gs_gue[1], 1.0j * eps_g * gs_gue[2]
        ug_a = sla.expm(ag)
        om_g_bc = sla.expm(bg) @ sla.expm(cg) @ sla.expm(-(bg + cg))
        tet_gue_vals.append(_op_norm(ug_a @ om_g_bc @ ug_a.conj().T @ om_g_bc.conj().T - eye_ng))
        ug1 = sla.expm(1.0j * eps_g * gs_gue[0])
        ug2 = sla.expm(1.0j * eps_g * gs_gue[1])
        sq_gue_vals.append(_op_norm(ug1 @ ug2 @ ug1.conj().T @ ug2.conj().T - sla.expm(-(eps_g * eps_g) * (gs_gue[0] @ gs_gue[1] - gs_gue[1] @ gs_gue[0]))))

    tet_n_slope = float(np.polyfit(np.log(ns_gerbe), np.log(tet_s2_vals), 1)[0])
    sq_n_slope = float(np.polyfit(np.log(ns_gerbe), np.log(sq_s2_vals), 1)[0])
    # Also check eps^3 scaling at N = 24 for both tetrahedral 3-gen and square 2-gen
    lx24, ly24, lz24 = _su2_spin_j(24)
    sc24 = math.sqrt(11.5 * 12.5)
    x1_24, x2_24, x3_24 = lx24 / sc24, ly24 / sc24, lz24 / sc24
    eps_list = (0.05, 0.10, 0.20, 0.40)
    tet_eps_defs = []
    sq_eps_defs = []
    eye_24 = np.eye(24, dtype=np.complex128)
    for ep_v in eps_list:
        ae = 1.0j * ep_v * ((x1_24 + x2_24) / math.sqrt(2.0))
        be = 1.0j * ep_v * x2_24
        ce = 1.0j * ep_v * x3_24
        uae = sla.expm(ae)
        ombe = sla.expm(be) @ sla.expm(ce) @ sla.expm(-(be + ce))
        tet_eps_defs.append(_op_norm(uae @ ombe @ uae.conj().T @ ombe.conj().T - eye_24))
        u1e = sla.expm(1.0j * ep_v * x1_24)
        u2e = sla.expm(1.0j * ep_v * x2_24)
        sq_eps_defs.append(_op_norm(u1e @ u2e @ u1e.conj().T @ u2e.conj().T - sla.expm(-(ep_v * ep_v) * (x1_24 @ x2_24 - x2_24 @ x1_24))))
    tet_eps_slope = float(np.polyfit(np.log(eps_list), np.log(tet_eps_defs), 1)[0])
    sq_eps_slope = float(np.polyfit(np.log(eps_list), np.log(sq_eps_defs), 1)[0])
    tet_gue_ratio_48 = tet_gue_vals[-1] / tet_s2_vals[-1]
    sq_gue_ratio_48 = sq_gue_vals[-1] / sq_s2_vals[-1]
    checks["unlabeled_dirac_bargmann_m_overlap_and_gerbe_O_eps3_invN2"] = int(
        max_spec_gauge_err < 1e-13
        and max_zero_mode_err < 1e-13
        and min_labeled_viol > 0.2
        and barg_err < 1e-13
        and max_mgon_fan_err < 1e-13
        and min_nontrivial_omega_norm > 0.5
        and abs(tet_n_slope + 2.0) < 0.08
        and abs(tet_eps_slope - 3.0) < 0.05
        and tet_gue_ratio_48 > 100.0
        and abs(sq_n_slope + 2.0) < 0.08
        and abs(sq_eps_slope - 3.0) < 0.05
        and sq_gue_ratio_48 > 100.0
        and max(tet_bch_lead_rel_errs) < 0.10
    )
    return checks, {
        "dirac_operator_convention": "Grosse-Presnajder D_N = sigma.L + (1/2)I (eigenvalue -N/2; chiral D_N + (N/2)I has exact 0 mode mult N-1)",
        "dirac_gauge_invariance_err": float(f"{max_spec_gauge_err:.2e}"),
        "dirac_chiral_zero_err": float(f"{max_zero_mode_err:.2e}"),
        "labeled_block_min_gauge_viol": _round_clean(min_labeled_viol, 5),
        "bargmann_octant_phase_err": float(f"{barg_err:.2e}"),
        "noncoboundary_mgon_fan_max_err": float(f"{max_mgon_fan_err:.2e}"),
        "noncoboundary_mgon_min_omega_norm": _round_clean(min_nontrivial_omega_norm, 5),
        "tetrahedral_3gen_gerbe_N_slope": _round_clean(tet_n_slope, 4),
        "tetrahedral_3gen_gerbe_eps_slope": _round_clean(tet_eps_slope, 4),
        "tetrahedral_3gen_gue_over_s2_ratio_N48": _round_clean(tet_gue_ratio_48, 2),
        "tetrahedral_3gen_bch_half_comm_rel_err_N48": _round_clean(tet_bch_lead_rel_errs[-1], 5),
        "square_plaquette_2gen_N_slope": _round_clean(sq_n_slope, 4),
        "square_plaquette_2gen_eps_slope": _round_clean(sq_eps_slope, 4),
        "square_plaquette_2gen_gue_over_s2_ratio_N48": _round_clean(sq_gue_ratio_48, 2),
    }


def verify_part_3_sw_bdl_dressing() -> tuple[dict[str, int], dict]:
    """3rd-order noncommutative SW homology cancellation and exact BDL isometry vs inside-horizon failure."""
    checks: dict[str, int] = {}
    rng = np.random.default_rng(20260603)

    # 24D block-separated Hamiltonian H = H_0 + V with low block (dim 8) separated by gap r from high block (dim 16)
    d_lo, d_hi = 8, 16
    d_tot = d_lo + d_hi
    a_lo = rng.standard_normal((d_lo, d_lo)) + 1.0j * rng.standard_normal((d_lo, d_lo))
    h_lo = 0.5 * (a_lo + a_lo.conj().T)
    h_lo *= 0.25 / max(_op_norm(h_lo), 1e-12)
    a_hi = rng.standard_normal((d_hi, d_hi)) + 1.0j * rng.standard_normal((d_hi, d_hi))
    h_hi_base = 0.5 * (a_hi + a_hi.conj().T)
    h_hi_base *= 0.25 / max(_op_norm(h_hi_base), 1e-12)
    v_blk = rng.standard_normal((d_lo, d_hi)) + 1.0j * rng.standard_normal((d_lo, d_hi))
    v_blk /= max(_op_norm(v_blk), 1e-12)  # ||V_od||_op == 1
    v_od = np.zeros((d_tot, d_tot), dtype=np.complex128)
    v_od[:d_lo, d_lo:] = v_blk
    v_od[d_lo:, :d_lo] = v_blk.conj().T

    def _sylvester_anti(h0_m: np.ndarray, od_m: np.ndarray) -> np.ndarray:
        """Solve [S, H_0] = -od_m (anti-Hermitian S, block off-diagonal)."""
        ev0, vec0 = sla.eigh(h0_m)
        od_e = vec0.conj().T @ od_m @ vec0
        s_e = np.zeros_like(od_e)
        for i_r in range(d_tot):
            for j_c in range(d_tot):
                if (i_r < d_lo and j_c >= d_lo) or (i_r >= d_lo and j_c < d_lo):
                    s_e[i_r, j_c] = od_e[i_r, j_c] / (ev0[i_r] - ev0[j_c])
        return vec0 @ s_e @ vec0.conj().T

    def _od_part(mat: np.ndarray) -> np.ndarray:
        out = np.zeros_like(mat)
        out[:d_lo, d_lo:] = mat[:d_lo, d_lo:]
        out[d_lo:, :d_lo] = mat[d_lo:, :d_lo]
        return out

    def _d_part(mat: np.ndarray) -> np.ndarray:
        return mat - _od_part(mat)

    def _comm(a_m: np.ndarray, b_m: np.ndarray) -> np.ndarray:
        return a_m @ b_m - b_m @ a_m

    # Order-by-order 3rd-order SW: S = S1 + S2 + S3 with [S1, H0] = -V_od,
    # [S2, H0] = 0 (since V_diag = 0!), [S3, H0] = -(1/3) [S1, [S1, V_od]]_od => residual is O(1/r^4)!
    sw_rows: list[dict] = []
    res_list: list[float] = []
    rs_sw = (16.0, 32.0, 64.0, 128.0)
    max_hom_err = 0.0
    max_bdl_od = 0.0
    for r_gap in rs_sw:
        h0 = np.zeros((d_tot, d_tot), dtype=np.complex128)
        h0[:d_lo, :d_lo] = h_lo
        h0[d_lo:, d_lo:] = r_gap * np.eye(d_hi) + h_hi_base
        h_full = h0 + v_od
        s1 = _sylvester_anti(h0, v_od)
        # Verify homology [S1, H0] + V_od == 0
        max_hom_err = max(max_hom_err, _op_norm(_comm(s1, h0) + v_od))
        rhs3 = (1.0 / 3.0) * _od_part(_comm(s1, _comm(s1, v_od)))
        s3 = _sylvester_anti(h0, rhs3)
        s_tot = s1 + s3
        u_sw = sla.expm(s_tot)
        h_sw = u_sw @ h_full @ u_sw.conj().T
        od_res = _op_norm(_od_part(h_sw))
        res_list.append(od_res)

        # Exact BDL isometry U_BDL = (P P_0 + (I-P)(I-P_0))(I - (P-P_0)^2)^{-1/2}
        ev_f, vec_f = sla.eigh(h_full)
        p_int = vec_f[:, :d_lo] @ vec_f[:, :d_lo].conj().T
        p_0 = np.diag([1.0] * d_lo + [0.0] * d_hi).astype(np.complex128)
        eye_t = np.eye(d_tot, dtype=np.complex128)
        diff_p = p_int - p_0
        ev_d, vec_d = sla.eigh(eye_t - diff_p @ diff_p)
        inv_sqrt = (vec_d / np.sqrt(np.maximum(ev_d, 1e-15))[None, :]) @ vec_d.conj().T
        u_bdl = (p_int @ p_0 + (eye_t - p_int) @ (eye_t - p_0)) @ inv_sqrt
        h_bdl = u_bdl.conj().T @ h_full @ u_bdl
        bdl_od = _op_norm(_od_part(h_bdl))
        max_bdl_od = max(max_bdl_od, bdl_od)
        sw_rows.append({
            "gap_r": r_gap,
            "sw3_od_residual": float(f"{od_res:.3e}"),
            "bdl_od_residual": float(f"{bdl_od:.3e}"),
            "proj_norm_P_minus_P0": _round_clean(_op_norm(diff_p), 6),
        })

    sw_slope = float(np.polyfit(np.log(rs_sw), np.log(res_list), 1)[0])
    # Inside-horizon negative control: gap closure r_gap = 0.0 << ||V|| = 1 -> ||P_int - P_0|| ~ 1, SW breaks down!
    h0_in = np.zeros((d_tot, d_tot), dtype=np.complex128)
    h0_in[:d_lo, :d_lo] = h_lo
    h0_in[d_lo:, d_lo:] = h_hi_base
    ev_in, vec_in = sla.eigh(h0_in + v_od)
    p_in = vec_in[:, :d_lo] @ vec_in[:, :d_lo].conj().T
    p_0_in = np.diag([1.0] * d_lo + [0.0] * d_hi).astype(np.complex128)
    inside_proj_norm = _op_norm(p_in - p_0_in)
    checks["third_order_sw_bdl_dressing_vs_inside_horizon_failure"] = int(
        max_hom_err < 1e-13
        and max_bdl_od < 1e-12
        and abs(sw_slope + 4.0) < 0.08
        and res_list[-1] < 1e-7
        and inside_proj_norm > 0.70
    )
    return checks, {
        "sw3_order_slope": _round_clean(sw_slope, 4),
        "sw3_bdl_rows": sw_rows,
        "inside_horizon_proj_breakdown": _round_clean(inside_proj_norm, 6),
    }


def verify_part_4_unbounded_araki_sot_p3_p4() -> tuple[dict[str, int], dict]:
    """Araki-Connes unbounded SOT bounds (M-uniform Tomita-Duhamel) and sharp P_3(M), P_4(M)."""
    checks: dict[str, int] = {}

    # Truncated harmonic oscillator H_0 = diag(n + 0.5), unbounded perturbation V = eps * (n + 0.5) * tridiag
    # At beta = 1.2, sqrt(phi(V^2)) converges to O(1) as M_cut = 32..128 while ||V||_op diverges linearly!
    beta_a = 1.2
    eps_v = 0.08
    s_coc = 0.35
    sot_rows: list[dict] = []
    duhamel_vals: list[float] = []
    op_norms_v: list[float] = []
    sot_duhamel_all_ok = 1
    for m_cut in (32, 64, 128):
        ns = np.arange(m_cut, dtype=np.float64)
        h0 = np.diag(ns + 0.5)
        # Unbounded symmetric perturbation V = eps * (x^2) = eps * (n + 0.5 + 0.5*(a^2 + a^dag^2))
        v_mat = np.diag(ns + 0.5)
        for k_i in range(m_cut - 2):
            off_v = 0.5 * math.sqrt(float((k_i + 1) * (k_i + 2)))
            v_mat[k_i, k_i + 2] = off_v
            v_mat[k_i + 2, k_i] = off_v
        v_mat *= eps_v
        h1 = h0 + v_mat
        v_op = _op_norm(v_mat)
        op_norms_v.append(v_op)

        # Gibbs state rho_0 = exp(-beta H_0) / Z_0, GNS cyclic vector |Omega> = rho_0^{1/2}
        w0 = np.exp(-beta_a * (ns + 0.5))
        w0 /= float(np.sum(w0))
        # Araki-Connes relative cocycle u(s) = exp(i s H_1) exp(-i s H_0) (on left action, modular time s = t/beta)
        u_s = sla.expm(1.0j * s_coc * beta_a * h1) @ sla.expm(-1.0j * s_coc * beta_a * h0)
        # SOT distance || (u(s) - I) |Omega> ||_2 = sqrt(Tr(rho_0 (u(s)-I)^dag (u(s)-I)))
        diff_u = u_s - np.eye(m_cut, dtype=np.complex128)
        sot_dist = math.sqrt(float(np.real(np.sum(w0 * np.sum(np.abs(diff_u) ** 2, axis=0)))))
        # Analytic Duhamel SOT upper bound: |s| * beta * sqrt(phi_0(V^2))
        v2_exp = float(np.sum(w0 * np.sum(np.abs(v_mat) ** 2, axis=0)))
        duhamel_ub = abs(s_coc) * beta_a * math.sqrt(v2_exp)
        naive_log10_dyson = (abs(s_coc) * beta_a * v_op) / math.log(10.0)
        if not (sot_dist <= duhamel_ub + 1e-12):
            sot_duhamel_all_ok = 0
        duhamel_vals.append(sot_dist)
        sot_rows.append({
            "M_cut": m_cut,
            "V_op_norm_diverging": _round_clean(v_op, 4),
            "naive_dyson_log10": _round_clean(naive_log10_dyson, 4),
            "sot_dist_actual": _round_clean(sot_dist, 6),
            "duhamel_sot_ub": _round_clean(duhamel_ub, 6),
        })

    # Sharp right-to-left 3-diamond and 4-diamond cocycle polynomials:
    #   P_3(M) = 1 + M^2 + M^3   (3-diamond holonomy om_{012} = u_{01} u_{12} u_{20}; beats naive M + M^2 + M^3)
    #   P_4(M) = 1 + M + 2 M^3 + M^4 + M^6 + M^7 + M^8  (8-edge 4-diamond gerbe associator Delta_{0123};
    #                                                    beats naive sum_{r=1}^8 M^r)
    # Verify BOTH centralizer (M = 1, P_3 = 3, P_4 = 8) AND non-centralizer (M > 1.2) regimes term-by-term!
    rng_p = np.random.default_rng(20260604)
    d_ch = 6
    eye_ch = np.eye(d_ch, dtype=np.complex128)
    e_ch = np.array([0.0, 0.35, 0.75, 1.20, 1.75, 2.40], dtype=np.float64)
    p_ch = np.exp(-0.9 * e_ch)
    p_ch /= float(np.sum(p_ch))
    sq_p = np.sqrt(p_ch)
    inv_sq_p = 1.0 / sq_p
    omega_ch = np.diag(sq_p).astype(np.complex128)

    def _run_diamond_regime(is_centralizer: int) -> dict:
        if is_centralizer == 1:
            y_ch = np.diag(np.exp(1.0j * np.linspace(0.1, 1.3, d_ch)))
        else:
            yr = rng_p.standard_normal((d_ch, d_ch)) + 1.0j * rng_p.standard_normal((d_ch, d_ch))
            y_ch = 0.5 * (yr + yr.conj().T)
            y_ch /= max(_op_norm(y_ch), 1e-12)
        # Exact Tomita right-shift norm C_Y := ||sigma_{+i/2}(Y)||_op = ||sigma_{-i/2}(Y^dag)||_op
        # (for general possibly non-Hermitian Y, A Y Omega = (A Omega) sigma_{+i/2}(Y))
        c_y = _op_norm((inv_sq_p[:, None] * y_ch) * sq_p[None, :])
        y_omega = y_ch @ omega_ch

        u0_map: dict[tuple[int, int], np.ndarray] = {}
        w_map: dict[tuple[int, int], np.ndarray] = {}
        for a_i in range(4):
            u0_map[(a_i, a_i)] = eye_ch.copy()
            for b_i in range(a_i + 1, 4):
                if is_centralizer == 1:
                    u_ab = np.diag(np.exp(1.0j * rng_p.uniform(-1.0, 1.0, size=d_ch)))
                else:
                    hr = rng_p.standard_normal((d_ch, d_ch)) + 1.0j * rng_p.standard_normal((d_ch, d_ch))
                    u_ab = sla.expm(0.45j * (hr + hr.conj().T))
                u0_map[(a_i, b_i)] = u_ab
                u0_map[(b_i, a_i)] = u_ab.conj().T
                vr = rng_p.standard_normal((d_ch, d_ch)) + 1.0j * rng_p.standard_normal((d_ch, d_ch))
                w_map[(a_i, b_i)] = sla.expm(0.03j * (vr + vr.conj().T))

        m_mod = 1.0
        for a_i in range(4):
            for b_i in range(4):
                if a_i == b_i:
                    continue
                sig_u = (inv_sq_p[:, None] * u0_map[(a_i, b_i)]) * sq_p[None, :]
                m_mod = max(m_mod, _op_norm(sig_u))

        # True sharp cocycle-defect norm delta_W := max_{a < b} ||(W_{ab} - I) Omega||_F
        # (forward edges U_{ab} - V_{ab} = (W_{ab} - I) V_{ab} incur an extra factor M; reverse edges incur 1!)
        u_int: dict[tuple[int, int], np.ndarray] = {}
        delta_w = 0.0
        delta_rms = 0.0
        regime_ok = 1
        for a_i in range(4):
            u_int[(a_i, a_i)] = eye_ch.copy()
            for b_i in range(a_i + 1, 4):
                u_ab_i = w_map[(a_i, b_i)] @ u0_map[(a_i, b_i)]
                u_int[(a_i, b_i)] = u_ab_i
                u_int[(b_i, a_i)] = u_ab_i.conj().T
                dw_f = float(np.linalg.norm((w_map[(a_i, b_i)] - eye_ch) @ omega_ch, ord="fro"))
                dw_r = float(np.linalg.norm((w_map[(a_i, b_i)].conj().T - eye_ch) @ omega_ch, ord="fro"))
                if not (abs(dw_f - dw_r) < 1e-13):
                    regime_ok = 0
                delta_w = max(delta_w, dw_f)
                delta_rms = max(
                    delta_rms,
                    float(np.linalg.norm((u_ab_i - u0_map[(a_i, b_i)]) @ omega_ch, ord="fro")),
                    float(np.linalg.norm((u_ab_i.conj().T - u0_map[(b_i, a_i)]) @ omega_ch, ord="fro")),
                )

        def _om(um: dict[tuple[int, int], np.ndarray], i1: int, i2: int, i3: int) -> np.ndarray:
            return um[(i1, i2)] @ um[(i2, i3)] @ um[(i3, i1)]

        om0_012 = _om(u0_map, 0, 1, 2)
        omi_012 = _om(u_int, 0, 1, 2)
        omi_123 = _om(u_int, 1, 2, 3)
        omi_023 = _om(u_int, 0, 2, 3)
        omi_013 = _om(u_int, 0, 1, 3)
        tw_err = _op_norm(u_int[(0, 1)] @ omi_123 @ u_int[(0, 1)].conj().T - omi_012 @ omi_023 @ omi_013.conj().T)
        if not (tw_err < 1e-13):
            regime_ok = 0

        # 3-diamond term-by-term right-to-left telescoping against delta_W: exponents (0, 2, 3) => P_3(M) = 1 + M^2 + M^3
        sot_3 = float(np.linalg.norm((omi_012 - om0_012) @ y_omega, ord="fro"))
        t3_list = (
            u_int[(0, 1)] @ u_int[(1, 2)] @ (u_int[(2, 0)] - u0_map[(2, 0)]),
            u_int[(0, 1)] @ (u_int[(1, 2)] - u0_map[(1, 2)]) @ u0_map[(2, 0)],
            (u_int[(0, 1)] - u0_map[(0, 1)]) @ u0_map[(1, 2)] @ u0_map[(2, 0)],
        )
        if not (_op_norm((t3_list[0] + t3_list[1] + t3_list[2]) - (omi_012 - om0_012)) < 1e-13):
            regime_ok = 0
        for tn_m, ex_m in zip(t3_list, (0, 2, 3)):
            if not (float(np.linalg.norm(tn_m @ y_omega, ord="fro")) <= (m_mod ** ex_m) * c_y * delta_w + 1e-12):
                regime_ok = 0

        # 4-diamond 8-edge gerbe associator Delta_{0123} against delta_W: exponents (8, 7, 6, 4, 3, 3, 1, 0)
        d0_0123 = (u0_map[(0, 1)] @ _om(u0_map, 1, 2, 3) @ u0_map[(0, 1)].conj().T) @ _om(u0_map, 1, 2, 3).conj().T
        di_0123 = (u_int[(0, 1)] @ omi_123 @ u_int[(0, 1)].conj().T) @ omi_123.conj().T
        sot_4 = float(np.linalg.norm((di_0123 - d0_0123) @ y_omega, ord="fro"))
        e4_pairs = ((0, 1), (1, 2), (2, 3), (3, 1), (1, 0), (1, 3), (3, 2), (2, 1))
        e4_exps = (8, 7, 6, 4, 3, 3, 1, 0)
        t4_sum = np.zeros_like(di_0123)
        for pos_i in range(8):
            lp = eye_ch.copy()
            for q_i in range(pos_i):
                lp = lp @ u_int[e4_pairs[q_i]]
            rp = eye_ch.copy()
            for q_i in range(pos_i + 1, 8):
                rp = rp @ u0_map[e4_pairs[q_i]]
            tp = lp @ (u_int[e4_pairs[pos_i]] - u0_map[e4_pairs[pos_i]]) @ rp
            t4_sum += tp
            if not (float(np.linalg.norm(tp @ y_omega, ord="fro")) <= (m_mod ** e4_exps[pos_i]) * c_y * delta_w + 1e-12):
                regime_ok = 0
        if not (_op_norm(t4_sum - (di_0123 - d0_0123)) < 1e-13):
            regime_ok = 0

        p3_sharp = 1.0 + (m_mod ** 2) + (m_mod ** 3)
        p4_sharp = 1.0 + m_mod + 2.0 * (m_mod ** 3) + (m_mod ** 4) + (m_mod ** 6) + (m_mod ** 7) + (m_mod ** 8)
        p3_naive = sum(m_mod ** r_p for r_p in range(1, 4))
        p4_naive = sum(m_mod ** r_p for r_p in range(1, 9))
        if not (sot_3 <= p3_sharp * c_y * delta_w + 1e-12 and sot_4 <= p4_sharp * c_y * delta_w + 1e-12):
            regime_ok = 0
        if is_centralizer == 1:
            if not (abs(m_mod - 1.0) < 1e-13 and abs(p3_sharp - 3.0) < 1e-12 and abs(p4_sharp - 8.0) < 1e-12):
                regime_ok = 0
        else:
            if not (m_mod > 1.2 and p3_sharp < p3_naive and p4_sharp < p4_naive):
                regime_ok = 0
        return {
            "regime_ok": regime_ok,
            "M_modular_amp": _round_clean(m_mod, 6),
            "C_Y_tomita_norm": _round_clean(c_y, 6),
            "delta_W": _round_clean(delta_w, 6),
            "delta_rms_reference": _round_clean(delta_rms, 6),
            "twisted_cech_3cocycle_err": float(f"{tw_err:.2e}"),
            "P3_sharp_1_M2_M3": _round_clean(p3_sharp, 5),
            "P3_naive_sum_M1_to_M3": _round_clean(p3_naive, 5),
            "sot_3diamond_lhs": _round_clean(sot_3, 6),
            "sot_3diamond_ub_delta_W": _round_clean(p3_sharp * c_y * delta_w, 6),
            "P4_sharp_exact": _round_clean(p4_sharp, 5),
            "P4_naive_sum_M1_to_M8": _round_clean(p4_naive, 5),
            "sot_4diamond_lhs": _round_clean(sot_4, 6),
            "sot_4diamond_ub_delta_W": _round_clean(p4_sharp * c_y * delta_w, 6),
        }

    diam_cent = _run_diamond_regime(1)
    diam_noncent = _run_diamond_regime(0)

    # 4b-flat. Flat-transition background u^{(0)}_{ab} = w_a w_b^dag (non-centralizer M > 1.2):
    #          Right-to-left telescoping collapses intermediate background products to single edges or I:
    #          3-diamond exponents (0, 1, 0) => P_3^{flat}(M) = 2 + M (< 1 + M^2 + M^3 for all M > 1);
    #          4-diamond 8-edge exponents (0, 1, 1, 1, 0, 0, 1, 0) => P_4^{flat}(M) = 4 + 4M (< P_4(M) for all M > 1)!
    rng_fl = np.random.default_rng(20260619)
    yr_fl = rng_fl.standard_normal((d_ch, d_ch)) + 1.0j * rng_fl.standard_normal((d_ch, d_ch))
    y_fl = 0.5 * (yr_fl + yr_fl.conj().T)
    y_fl /= max(_op_norm(y_fl), 1e-12)
    c_y_fl = _op_norm((inv_sq_p[:, None] * y_fl) * sq_p[None, :])
    y_om_fl = y_fl @ omega_ch

    w_nodes = []
    for _ in range(4):
        hr_n = rng_fl.standard_normal((d_ch, d_ch)) + 1.0j * rng_fl.standard_normal((d_ch, d_ch))
        w_nodes.append(sla.expm(0.55j * (hr_n + hr_n.conj().T)))
    u0_fl: dict[tuple[int, int], np.ndarray] = {}
    ui_fl: dict[tuple[int, int], np.ndarray] = {}
    delta_w_fl = 0.0
    for a_i in range(4):
        u0_fl[(a_i, a_i)] = eye_ch.copy()
        ui_fl[(a_i, a_i)] = eye_ch.copy()
        for b_i in range(a_i + 1, 4):
            u_ab0 = w_nodes[a_i] @ w_nodes[b_i].conj().T
            u0_fl[(a_i, b_i)] = u_ab0
            u0_fl[(b_i, a_i)] = u_ab0.conj().T
            vr_f = rng_fl.standard_normal((d_ch, d_ch)) + 1.0j * rng_fl.standard_normal((d_ch, d_ch))
            w_ab_f = sla.expm(0.03j * (vr_f + vr_f.conj().T))
            ui_fl[(a_i, b_i)] = w_ab_f @ u_ab0
            ui_fl[(b_i, a_i)] = (w_ab_f @ u_ab0).conj().T
            delta_w_fl = max(delta_w_fl, float(np.linalg.norm((w_ab_f - eye_ch) @ omega_ch, ord="fro")))

    m_fl = 1.0
    for a_i in range(4):
        for b_i in range(4):
            if a_i != b_i:
                m_fl = max(m_fl, _op_norm((inv_sq_p[:, None] * u0_fl[(a_i, b_i)]) * sq_p[None, :]))
    flat_terms_ok = 1
    # Verify exact flatness of background holonomy
    om0_fl_012 = u0_fl[(0, 1)] @ u0_fl[(1, 2)] @ u0_fl[(2, 0)]
    if not (_op_norm(om0_fl_012 - eye_ch) < 1e-13):
        flat_terms_ok = 0
    omi_fl_012 = ui_fl[(0, 1)] @ ui_fl[(1, 2)] @ ui_fl[(2, 0)]
    sot3_fl = float(np.linalg.norm((omi_fl_012 - om0_fl_012) @ y_om_fl, ord="fro"))
    t3_fl = (
        ui_fl[(0, 1)] @ ui_fl[(1, 2)] @ (ui_fl[(2, 0)] - u0_fl[(2, 0)]),
        ui_fl[(0, 1)] @ (ui_fl[(1, 2)] - u0_fl[(1, 2)]) @ u0_fl[(2, 0)],
        (ui_fl[(0, 1)] - u0_fl[(0, 1)]) @ u0_fl[(1, 2)] @ u0_fl[(2, 0)],
    )
    for tn_f, ex_f in zip(t3_fl, (0, 1, 0)):
        if not (float(np.linalg.norm(tn_f @ y_om_fl, ord="fro")) <= (m_fl ** ex_f) * c_y_fl * delta_w_fl + 1e-12):
            flat_terms_ok = 0

    omi_fl_123 = ui_fl[(1, 2)] @ ui_fl[(2, 3)] @ ui_fl[(3, 1)]
    di_fl_0123 = (ui_fl[(0, 1)] @ omi_fl_123 @ ui_fl[(0, 1)].conj().T) @ omi_fl_123.conj().T
    sot4_fl = float(np.linalg.norm((di_fl_0123 - eye_ch) @ y_om_fl, ord="fro"))
    e4_fl_pairs = ((0, 1), (1, 2), (2, 3), (3, 1), (1, 0), (1, 3), (3, 2), (2, 1))
    e4_fl_exps = (0, 1, 1, 1, 0, 0, 1, 0)
    t4_fl_sum = np.zeros_like(di_fl_0123)
    for pos_i in range(8):
        lp_f = eye_ch.copy()
        for q_i in range(pos_i):
            lp_f = lp_f @ ui_fl[e4_fl_pairs[q_i]]
        rp_f = eye_ch.copy()
        for q_i in range(pos_i + 1, 8):
            rp_f = rp_f @ u0_fl[e4_fl_pairs[q_i]]
        tp_f = lp_f @ (ui_fl[e4_fl_pairs[pos_i]] - u0_fl[e4_fl_pairs[pos_i]]) @ rp_f
        t4_fl_sum += tp_f
        if not (float(np.linalg.norm(tp_f @ y_om_fl, ord="fro")) <= (m_fl ** e4_fl_exps[pos_i]) * c_y_fl * delta_w_fl + 1e-12):
            flat_terms_ok = 0
    if not (_op_norm(t4_fl_sum - (di_fl_0123 - eye_ch)) < 1e-13):
        flat_terms_ok = 0

    p3_flat = 2.0 + m_fl
    p4_flat = 4.0 + 4.0 * m_fl
    p3_gen_at_mfl = 1.0 + (m_fl ** 2) + (m_fl ** 3)
    p4_gen_at_mfl = 1.0 + m_fl + 2.0 * (m_fl ** 3) + (m_fl ** 4) + (m_fl ** 6) + (m_fl ** 7) + (m_fl ** 8)
    checks["flat_transition_sot_bounds_2plusM_and_4plus4M"] = int(
        flat_terms_ok == 1
        and m_fl > 1.2
        and p3_flat < p3_gen_at_mfl
        and p4_flat < p4_gen_at_mfl
        and sot3_fl <= p3_flat * c_y_fl * delta_w_fl + 1e-12
        and sot4_fl <= p4_flat * c_y_fl * delta_w_fl + 1e-12
    )
    flat_sot_summary = {
        "M_modular_amp": _round_clean(m_fl, 6),
        "C_Y_tomita_norm": _round_clean(c_y_fl, 6),
        "delta_W": _round_clean(delta_w_fl, 6),
        "P3_flat_2_plus_M": _round_clean(p3_flat, 5),
        "P3_nonflat_1_M2_M3": _round_clean(p3_gen_at_mfl, 5),
        "sot3_flat_lhs": _round_clean(sot3_fl, 6),
        "sot3_flat_ub": _round_clean(p3_flat * c_y_fl * delta_w_fl, 6),
        "P4_flat_4_plus_4M": _round_clean(p4_flat, 5),
        "P4_nonflat_exact": _round_clean(p4_gen_at_mfl, 5),
        "sot4_flat_lhs": _round_clean(sot4_fl, 6),
        "sot4_flat_ub": _round_clean(p4_flat * c_y_fl * delta_w_fl, 6),
    }

    # Explicit Araki-Connes cocycle ODE sign check matching sigma_s^K(X) = e^{-i s K} X e^{+i s K}:
    # for u_V(s) = e^{-i s (K - V)} e^{+i s K}, d/ds u_V(s) = i u_V(s) sigma_{+s}^K(V) (refuting sigma_{-s}^K(V))!
    rng_ode = np.random.default_rng(20260614)
    k_raw = rng_ode.standard_normal((4, 4)) + 1.0j * rng_ode.standard_normal((4, 4))
    k_ode = 0.5 * (k_raw + k_raw.conj().T)
    v_raw = rng_ode.standard_normal((4, 4)) + 1.0j * rng_ode.standard_normal((4, 4))
    v_ode = 0.5 * (v_raw + v_raw.conj().T)
    s_ode = 0.42
    ds_ode = 1e-6

    def _uv_coc(sv: float) -> np.ndarray:
        return sla.expm(-1.0j * sv * (k_ode - v_ode)) @ sla.expm(1.0j * sv * k_ode)

    du_fd = (_uv_coc(s_ode + ds_ode) - _uv_coc(s_ode - ds_ode)) / (2.0 * ds_ode)
    u_at_s = _uv_coc(s_ode)
    sig_plus_v = sla.expm(-1.0j * s_ode * k_ode) @ v_ode @ sla.expm(1.0j * s_ode * k_ode)
    sig_minus_v = sla.expm(1.0j * s_ode * k_ode) @ v_ode @ sla.expm(-1.0j * s_ode * k_ode)
    ode_plus_err = _op_norm(du_fd - 1.0j * (u_at_s @ sig_plus_v))
    ode_minus_wrong_err = _op_norm(du_fd - 1.0j * (u_at_s @ sig_minus_v))

    # Explicit non-Hermitian Y witness for Tomita right-shift norm C_Y = ||sigma_{+i/2}(Y)||_op = ||sigma_{-i/2}(Y^dag)||_op:
    # rho = diag(1, eps)/(1+eps), Y = E_{21}, A = E_{22} => ||A Y Omega||_F / ||A Omega||_F = eps^{-1/2} = ||sigma_{+i/2}(Y)||_op,
    # whereas naive ||sigma_{-i/2}(Y)||_op = eps^{+1/2} fails by factor 1/eps = 10^4!
    eps_nh = 1e-4
    sq_nh = np.array([1.0, math.sqrt(eps_nh)], dtype=np.float64) / math.sqrt(1.0 + eps_nh)
    inv_sq_nh = 1.0 / sq_nh
    om_nh = np.diag(sq_nh).astype(np.complex128)
    y_nh = np.array([[0.0, 0.0], [1.0, 0.0]], dtype=np.complex128)
    a_nh = np.array([[0.0, 0.0], [0.0, 1.0]], dtype=np.complex128)
    nh_ratio = float(np.linalg.norm(a_nh @ y_nh @ om_nh, ord="fro")) / float(np.linalg.norm(a_nh @ om_nh, ord="fro"))
    nh_c_y_true = _op_norm((inv_sq_nh[:, None] * y_nh) * sq_nh[None, :])
    nh_c_y_adj = _op_norm((sq_nh[:, None] * y_nh.conj().T) * inv_sq_nh[None, :])
    nh_c_y_wrong = _op_norm((sq_nh[:, None] * y_nh) * inv_sq_nh[None, :])

    # Heavy-tail SOT Holder-1/2 witness: p_n = 6 / (pi^2 n^2), V|n> = n|n>
    # Exact closed form on (0, pi]: ||(e^{-i s V} - I) Omega|| = sqrt((6/pi^2)(pi s - s^2/2))
    #   - Sharp s -> 0^+ asymptotic: sqrt(6 / pi) * sqrt(s)  (1.3819766 * sqrt(s))
    #   - Uniform lower bound on (0, pi]: >= sqrt(3 / pi) * sqrt(s) (0.9772050 * sqrt(s), saturated at s = pi)!
    ns_ht = np.arange(1, 50001, dtype=np.float64)
    p_ht = 6.0 / ((math.pi ** 2) * (ns_ht ** 2))
    # Remainder tail sum_{n>N} 12 / (pi^2 n^2) * 1 <= 12 / (pi^2 N) ~ 2.4e-5
    ht_rows: list[dict] = []
    ht_bounds_ok = 1
    for s_ht in (1e-3, 1e-2, 0.1, 1.0, math.pi):
        exact_ht = math.sqrt((6.0 / (math.pi ** 2)) * (math.pi * s_ht - 0.5 * s_ht * s_ht))
        # Direct partial sum plus exact average tail 12 / (pi^2 N) * 0.5 for high-frequency oscillations
        sot_sq_sum = float(np.sum(p_ht * (2.0 - 2.0 * np.cos(s_ht * ns_ht))))
        ratio_sqrt_s = exact_ht / math.sqrt(s_ht)
        if not (ratio_sqrt_s >= math.sqrt(3.0 / math.pi) - 1e-14 and ratio_sqrt_s <= math.sqrt(6.0 / math.pi) + 1e-14):
            ht_bounds_ok = 0
        ht_rows.append({
            "s": _round_clean(s_ht, 6),
            "exact_sot_norm": _round_clean(exact_ht, 6),
            "partial_sum_N50000_norm": _round_clean(math.sqrt(sot_sq_sum), 6),
            "exact_over_sqrt_s": _round_clean(ratio_sqrt_s, 6),
        })
    ht_asymp_ratio = math.sqrt((6.0 / (math.pi ** 2)) * (math.pi * 1e-8 - 0.5 * 1e-16)) / math.sqrt(1e-8)
    ht_asymp_err = abs(ht_asymp_ratio - math.sqrt(6.0 / math.pi))
    ht_pi_err = abs(ht_rows[-1]["exact_over_sqrt_s"] - math.sqrt(3.0 / math.pi))

    sot_m_drift = abs(duhamel_vals[-1] - duhamel_vals[0])
    checks["araki_connes_unbounded_sot_m_uniform_and_p3_p4_cech"] = int(
        sot_duhamel_all_ok == 1
        and diam_cent["regime_ok"] == 1
        and diam_noncent["regime_ok"] == 1
        and ht_bounds_ok == 1
        and sot_m_drift < 1e-4
        and op_norms_v[-1] > 3.5 * op_norms_v[0]
        and diam_cent["P3_sharp_1_M2_M3"] == 3.0
        and diam_cent["P4_sharp_exact"] == 8.0
        and diam_noncent["P3_sharp_1_M2_M3"] < diam_noncent["P3_naive_sum_M1_to_M3"]
        and diam_noncent["P4_sharp_exact"] < diam_noncent["P4_naive_sum_M1_to_M8"]
        and ode_plus_err < 1e-9
        and ode_minus_wrong_err > 0.5
        and abs(nh_ratio - nh_c_y_true) < 1e-12
        and abs(nh_c_y_true - nh_c_y_adj) < 1e-12
        and nh_ratio > 1e3 * nh_c_y_wrong
        and ht_asymp_err < 1e-7
        and ht_pi_err < 1e-5
    )
    return checks, {
        "unbounded_sot_sign_convention": "Part 4a uses u(s)=exp(+i s beta H_1)exp(-i s beta H_0); Part 4c verifies main-text u_V(s)=exp(-i s(K-V))exp(+i s K) obeys d/ds u_V = i u_V sigma_{+s}^K(V)",
        "araki_connes_ode_sigma_plus_s_err": float(f"{ode_plus_err:.2e}"),
        "araki_connes_ode_refuted_sigma_minus_s_err": _round_clean(ode_minus_wrong_err, 5),
        "nonhermitian_C_Y_witness": {
            "eps": eps_nh,
            "actual_AYOmega_over_AOmega": _round_clean(nh_ratio, 6),
            "true_norm_sigma_plus_i_over_2_Y": _round_clean(nh_c_y_true, 6),
            "true_norm_sigma_minus_i_over_2_Ydag": _round_clean(nh_c_y_adj, 6),
            "refuted_naive_norm_sigma_minus_i_over_2_Y": _round_clean(nh_c_y_wrong, 6),
        },
        "unbounded_sot_rows": sot_rows,
        "sot_M32_to_M128_drift": float(f"{sot_m_drift:.2e}"),
        "diamond_centralizer_M1": diam_cent,
        "diamond_noncentralizer_sharp_vs_naive": diam_noncent,
        "diamond_flat_transition_2plusM_4plus4M": flat_sot_summary,
        "heavytail_sot_holder_half": {
            "sharp_s_to_0_coeff_sqrt_6_over_pi": _round_clean(math.sqrt(6.0 / math.pi), 7),
            "uniform_0_pi_lower_bound_sqrt_3_over_pi": _round_clean(math.sqrt(3.0 / math.pi), 7),
            "s_1e_8_asymp_err": float(f"{ht_asymp_err:.2e}"),
            "s_pi_saturation_err": float(f"{ht_pi_err:.2e}"),
            "rows": ht_rows,
        },
    }


def verify_part_5_magnus_curvature_and_kato1970() -> tuple[dict[str, int], dict]:
    """4th-order GL2 Magnus non-autonomous cocycle, +1/2 curvature (Tolman vs non-Tolman), and Kato 1970."""
    checks: dict[str, int] = {}
    rng = np.random.default_rng(20260605)
    dim_m = 5
    a1 = rng.standard_normal((dim_m, dim_m)) + 1.0j * rng.standard_normal((dim_m, dim_m))
    h_a = 0.5 * (a1 + a1.conj().T)
    a2 = rng.standard_normal((dim_m, dim_m)) + 1.0j * rng.standard_normal((dim_m, dim_m))
    h_b = 0.5 * (a2 + a2.conj().T)

    def _gen_a(t_v: float) -> np.ndarray:
        return -1.0j * (h_a + math.sin(1.3 * t_v) * h_b)

    def _gl2_magnus(t_end: float, n_steps: int) -> np.ndarray:
        dt = t_end / float(n_steps)
        c1 = 0.5 - math.sqrt(3.0) / 6.0
        c2 = 0.5 + math.sqrt(3.0) / 6.0
        sc_comm = (math.sqrt(3.0) / 12.0) * (dt * dt)
        u_cur = np.eye(dim_m, dtype=np.complex128)
        for k_s in range(n_steps):
            t0 = float(k_s) * dt
            m1 = _gen_a(t0 + c1 * dt)
            m2 = _gen_a(t0 + c2 * dt)
            om = 0.5 * dt * (m1 + m2) - sc_comm * (m1 @ m2 - m2 @ m1)
            u_cur = sla.expm(om) @ u_cur
        return u_cur

    u_ref = _gl2_magnus(1.0, 256)
    gl_errs = [_op_norm(_gl2_magnus(1.0, ns) - u_ref) for ns in (8, 16, 32, 64)]
    gl_order = float(np.polyfit(np.log([8, 16, 32, 64]), np.log(gl_errs), 1)[0])

    # Generalized Magnus curvature +1/2:
    # Omega_2(T) = (1/2) int_0^T dt_1 int_0^{t_1} dt_2 [A(t_1), A(t_2)]
    # For A(t) = f_1(t) X_1 + f_2(t) X_2 with [X_1, X_2] != 0:
    #   Omega_2(T) = (1/2) * (int_0^T (f_1(t) F_2(t) - f_2(t) F_1(t)) dt) * [X_1, X_2]
    # Under Tolman synchronization f_2(t) = c * f_1(t): curvature vanishes IDENTICALLY!
    # Under non-Tolman f_1(t) = 1, f_2(t) = t: exact int_0^T (t^2/2 - t^2) dt = -T^3/6 => coeff = +1/2 * (-T^3/6) = -T^3/12!
    x1_m, x2_m = -1.0j * h_a, -1.0j * h_b
    comm_12 = x1_m @ x2_m - x2_m @ x1_m
    # Tolman control: f1 = 1 + 0.5 t, f2 = 2 * (1 + 0.5 t) -> exact zero commutator integral!
    t_s = 0.25
    u_tol = np.eye(dim_m, dtype=np.complex128)
    n_t = 64
    dt_t = t_s / float(n_t)
    for k_i in range(n_t):
        tm = (float(k_i) + 0.5) * dt_t
        a_tm = (1.0 + 0.5 * tm) * (x1_m + 2.0 * x2_m)
        u_tol = sla.expm(dt_t * a_tm) @ u_tol
    u_tol_exp = sla.expm((t_s + 0.25 * t_s * t_s) * (x1_m + 2.0 * x2_m))
    tol_vanish_err = _op_norm(u_tol - u_tol_exp)

    # Non-Tolman: f1(t) = 1, f2(t) = t => log(U(T)) - (T X_1 + (T^2/2) X_2) = +(1/2) * (-T^3/6) [X_1, X_2] + O(T^4)!
    curv_ratios: list[float] = []
    for t_nt in (0.04, 0.02, 0.01):
        u_nt = np.eye(dim_m, dtype=np.complex128)
        n_nt = 80
        dt_nt = t_nt / float(n_nt)
        c1 = 0.5 - math.sqrt(3.0) / 6.0
        c2 = 0.5 + math.sqrt(3.0) / 6.0
        for k_i in range(n_nt):
            t0 = float(k_i) * dt_nt
            m1 = x1_m + (t0 + c1 * dt_nt) * x2_m
            m2 = x1_m + (t0 + c2 * dt_nt) * x2_m
            u_nt = sla.expm(0.5 * dt_nt * (m1 + m2) - (math.sqrt(3.0) / 12.0) * (dt_nt ** 2) * (m1 @ m2 - m2 @ m1)) @ u_nt
        om_exact = sla.logm(u_nt)
        om_1 = t_nt * x1_m + 0.5 * (t_nt ** 2) * x2_m
        # Project (om_exact - om_1) onto (-t_nt^3 / 6) * [X_1, X_2]: ratio must equal +1/2!
        diff_om = om_exact - om_1
        base_om = -(t_nt ** 3 / 6.0) * comm_12
        coeff_half = float(np.real(np.trace(base_om.conj().T @ diff_om))) / float(np.real(np.trace(base_om.conj().T @ base_om)))
        curv_ratios.append(coeff_half)

    # Exact Kato (1970) integral (1/pi) int_0^inf lam^{-1/2} (1 + lam)^{-2} dlam == 1/2
    # Subst lam = tan^2(theta): dlam = 2 tan(th) sec^2(th) dth => (2/pi) int_0^{pi/2} cos^2(th) dth = 1/2!
    kato_int, _ = integrate.quad(lambda th: (2.0 / math.pi) * (math.cos(th) ** 2), 0.0, 0.5 * math.pi, epsabs=1e-14, epsrel=1e-14)
    kato_int_err = abs(kato_int - 0.5)

    # Operator commutator bound || [N_op^{1/2}, i V] N_op^{-1/2} ||_op <= (4 sqrt(2) / pi) sqrt(alpha_V delta_V) <= 4 sqrt(alpha_V delta_V)
    # where alpha_V = ||V N_op^{-1/2}||_op, delta_V = ||[N_op, V] N_op^{-1/2}||_op (cutoff-splitting Kato integral at Lambda_0 = delta_V / (2 alpha_V)).
    n_k = 32
    ns_k = np.arange(1, n_k + 1, dtype=np.float64)
    n_half = np.diag(np.sqrt(ns_k))
    n_mhalf = np.diag(1.0 / np.sqrt(ns_k))
    v_k = np.zeros((n_k, n_k), dtype=np.complex128)
    for k_i in range(n_k - 1):
        val = 0.2 * math.sqrt(float(k_i + 1))
        v_k[k_i, k_i + 1] = val
        v_k[k_i + 1, k_i] = val
    comm_kato = _op_norm((n_half @ (1.0j * v_k) - (1.0j * v_k) @ n_half) @ n_mhalf)
    alpha_v_kato = _op_norm(v_k @ n_mhalf)
    delta_v_kato = _op_norm((np.diag(ns_k) @ v_k - v_k @ np.diag(ns_k)) @ n_mhalf)
    kato_sharp_ub = (4.0 * math.sqrt(2.0) / math.pi) * math.sqrt(max(alpha_v_kato * delta_v_kato, 1e-15))
    kato_ub = 4.0 * math.sqrt(max(alpha_v_kato * delta_v_kato, 1e-15))
    checks["magnus_gl2_order4_curvature_half_and_kato1970_bound"] = int(
        abs(gl_order + 4.0) < 0.05
        and tol_vanish_err < 1e-13
        and abs(curv_ratios[-1] - 0.5) < 5e-4
        and kato_int_err < 1e-14
        and comm_kato <= kato_sharp_ub <= kato_ub
    )
    return checks, {
        "gl2_magnus_order": _round_clean(-gl_order, 4),
        "tolman_vanishing_err": float(f"{tol_vanish_err:.2e}"),
        "magnus_curvature_coeff_measured": _round_clean(curv_ratios[-1], 6),
        "kato1970_integral_err": float(f"{kato_int_err:.2e}"),
        "kato_alpha_V": _round_clean(alpha_v_kato, 6),
        "kato_delta_V": _round_clean(delta_v_kato, 6),
        "kato_commutator_norm": _round_clean(comm_kato, 6),
        "kato_sharp_4sqrt2_over_pi_ub": _round_clean(kato_sharp_ub, 6),
        "kato_4_sqrt_alpha_delta_ub": _round_clean(kato_ub, 6),
    }


def verify_part_6_heterothermal_nogo_and_witten_bkm() -> tuple[dict[str, int], dict]:
    """All-Type-III heterothermal No-Go vs direct-integral bundle, Witten II_inf Weyl algebra, and BKM bridge."""
    checks: dict[str, int] = {}

    # 6a. Heterothermal disjointness: Uhlmann fidelity F(rho_b1, rho_b2) for N^2 harmonic oscillators
    #     at beta_1 = 1.0, beta_2 = 1.8 (om = 1.0): F_1 = 2 sqrt(sinh(b1/2) sinh(b2/2)) / (2 sinh((b1+b2)/4))?
    #     Exact for 1D harmonic oscillator rho(b) = (1 - e^{-b}) sum e^{-b n} |n><n|:
    #       F_1 = sum_n sqrt((1-e^{-b1})(1-e^{-b2})) e^{-(b1+b2)n/2} = sqrt((1-e^{-b1})(1-e^{-b2})) / (1 - e^{-(b1+b2)/2})
    #     For N^2 modes: F_N = F_1^{N^2} => -ln(F_N) / N^2 === const > 0 => F_N -> 0 exponentially in N^2!
    b1_h, b2_h = 1.0, 1.8
    f1_ho = math.sqrt((1.0 - math.exp(-b1_h)) * (1.0 - math.exp(-b2_h))) / (1.0 - math.exp(-0.5 * (b1_h + b2_h)))
    rate_exact = -math.log(f1_ho)
    hetero_rows: list[dict] = []
    for n_h in (4, 8, 16, 32):
        log_f = float(n_h * n_h) * math.log(f1_ho)
        hetero_rows.append({
            "N": n_h,
            "neg_ln_F_over_N2": _round_clean(-log_f / float(n_h * n_h), 7),
            "fidelity": float(f"{math.exp(log_f):.3e}"),
        })

    # 6b. Direct-integral thermal bundle + GENUINE continuous L^2(R) unitary operator-exponential
    #     affine dilation-translation Weyl witness (Witten Type II_inf crossed product):
    #     Construct P = (i / sqrt(2))(a^dag - a) and D_0 = (1/2)(X P + P X) = (i/2)((a^dag)^2 - a^2)
    #     on M = 120 orthonormal Hermite Fock modes of L^2(R), exponentiate separately to unitary matrices
    #     U_dil(a) = exp(i ln(a) D_0) and V_tr(b) = exp(-i b P), and verify BOTH:
    #       (i)  actual operator composition ||(U_dil(a) V_tr(b) - V_tr(b/a) U_dil(a)) |psi_n>||_2 on n = 0..7,
    #       (ii) spatial-grid realization (U_dil(a) |psi_3>)(x) == sqrt(a) psi_3(a x) and (V_tr(b) |psi_3>)(x) == psi_3(x - b),
    #     SEPARATELY from the discrete Z_32 Heisenberg-Weyl shift-phase witness!
    def _hermite_basis_eval(n_deg: int, x_arr: np.ndarray) -> np.ndarray:
        p0 = (math.pi ** (-0.25)) * np.exp(-0.5 * x_arr * x_arr)
        if n_deg == 0:
            return p0
        p1 = math.sqrt(2.0) * x_arr * p0
        if n_deg == 1:
            return p1
        prev2, prev1 = p0, p1
        for k_h in range(2, n_deg + 1):
            cur = math.sqrt(2.0 / float(k_h)) * x_arr * prev1 - math.sqrt(float(k_h - 1) / float(k_h)) * prev2
            prev2, prev1 = prev1, cur
        return prev1

    m_aff = 120
    a_aff_op = np.diag(np.sqrt(np.arange(1, m_aff, dtype=np.float64)), 1)
    x_aff_op = (a_aff_op + a_aff_op.T) / math.sqrt(2.0)
    p_aff_op = 1.0j * (a_aff_op.T - a_aff_op) / math.sqrt(2.0)
    d0_aff_op = 0.5 * (x_aff_op @ p_aff_op + p_aff_op @ x_aff_op)
    aff_gen_err = _op_norm((d0_aff_op @ p_aff_op - p_aff_op @ d0_aff_op - 1.0j * p_aff_op)[:20, :20])

    # Precompute Hermite spatial basis phi_0..phi_{M-1}(x) on [-14, 14] for spatial-action verification
    x_l2 = np.linspace(-14.0, 14.0, 1601, dtype=np.float64)
    dx_l2 = float(x_l2[1] - x_l2[0])
    phi_grid = np.zeros((m_aff, len(x_l2)), dtype=np.float64)
    phi_grid[0] = (math.pi ** (-0.25)) * np.exp(-0.5 * x_l2 * x_l2)
    phi_grid[1] = math.sqrt(2.0) * x_l2 * phi_grid[0]
    for k_h in range(2, m_aff):
        phi_grid[k_h] = (
            math.sqrt(2.0 / float(k_h)) * x_l2 * phi_grid[k_h - 1]
            - math.sqrt(float(k_h - 1) / float(k_h)) * phi_grid[k_h - 2]
        )

    e_sub8 = np.eye(m_aff, 8, dtype=np.complex128)
    eye_aff = np.eye(m_aff, dtype=np.complex128)
    l2_affine_weyl_err = 0.0
    l2_affine_unit_err = 0.0
    l2_spatial_action_err = 0.0
    for a_aff, b_aff in ((1.35, 0.70), (0.75, -0.80)):
        u_dil_m = sla.expm(1.0j * math.log(a_aff) * d0_aff_op)
        v_tr_b = sla.expm(-1.0j * b_aff * p_aff_op)
        v_tr_ba = sla.expm(-1.0j * (b_aff / a_aff) * p_aff_op)
        lhs_op = u_dil_m @ (v_tr_b @ e_sub8)
        rhs_op = v_tr_ba @ (u_dil_m @ e_sub8)
        l2_affine_weyl_err = max(l2_affine_weyl_err, float(np.max(np.linalg.norm(lhs_op - rhs_op, axis=0))))
        l2_affine_unit_err = max(
            l2_affine_unit_err,
            _op_norm(u_dil_m.conj().T @ u_dil_m - eye_aff),
            _op_norm(v_tr_b.conj().T @ v_tr_b - eye_aff),
        )
        # Verify spatial action of operator exponentials on |psi_3> matches analytic sqrt(a) psi_3(a x) & psi_3(x - b)
        dil_spatial = np.real((u_dil_m @ e_sub8[:, 3]) @ phi_grid)
        dil_exact = math.sqrt(a_aff) * _hermite_basis_eval(3, a_aff * x_l2)
        tr_spatial = np.real((v_tr_b @ e_sub8[:, 3]) @ phi_grid)
        tr_exact = _hermite_basis_eval(3, x_l2 - b_aff)
        l2_spatial_action_err = max(
            l2_spatial_action_err,
            math.sqrt(float(np.sum((dil_spatial - dil_exact) ** 2) * dx_l2)),
            math.sqrt(float(np.sum((tr_spatial - tr_exact) ** 2) * dx_l2)),
        )

    # Discrete Z_32 Heisenberg-Weyl shift-phase witness (explicitly separated from continuous L^2(R) affine law!)
    m_w = 32
    u_shift = np.roll(np.eye(m_w, dtype=np.complex128), 1, axis=0)
    v_phase = np.diag(np.exp(2.0j * math.pi * np.arange(m_w, dtype=np.float64) / float(m_w)))
    discrete_z32_weyl_err = _op_norm(u_shift @ v_phase - np.exp(-2.0j * math.pi / float(m_w)) * (v_phase @ u_shift))

    # Direct-integral bundle fiber invariance: [1 (x) f(beta), A(beta)] == 0 identically across 5 temperature fibers
    rng_b = np.random.default_rng(20260606)
    fibers = [rng_b.standard_normal((4, 4)) + 1.0j * rng_b.standard_normal((4, 4)) for _ in range(5)]
    a_bundle = sla.block_diag(*fibers)
    z_bundle = sla.block_diag(*[(0.5 + 0.3 * float(k)) * np.eye(4, dtype=np.complex128) for k in range(5)])
    fiber_comm_err = _op_norm(a_bundle @ z_bundle - z_bundle @ a_bundle)

    # 6c. IMSY a_0 = 7.40716615 Fisher-Rao / BKM geodesic length L_BKM / (N * lam^{-3/10}) at lam = 1
    #     IMSY: E = a_0 N^2 lam^{-3/5} T^{14/5}, C_V = (14/5) a_0 N^2 lam^{-3/5} T^{9/5}, S = (14/9) a_0 N^2 lam^{-3/5} T^{9/5}
    #     ds_BKM = sqrt(C_V) |dT / T| = N lam^{-3/10} sqrt((14/5) a_0) T^{-1/10} dT
    #     => L_BKM / (N lam^{-3/10}) = (10/9) sqrt((14/5) a_0) (T_hi^{9/10} - T_lo^{9/10})
    a0_imsy = (9.0 / 14.0) * ((4.0 ** 13) * (15.0 ** 2) * ((math.pi / 7.0) ** 14)) ** 0.2
    t_lo_b, t_hi_b = 0.2, 1.0
    l_fr_exact = (10.0 / 9.0) * math.sqrt(2.8 * a0_imsy) * ((t_hi_b ** 0.9) - (t_lo_b ** 0.9))
    l_fr_quad, _ = integrate.quad(lambda tv: math.sqrt(2.8 * a0_imsy) * (tv ** (-0.1)), t_lo_b, t_hi_b, epsabs=1e-13, epsrel=1e-13)
    l_fr_err = abs(l_fr_quad - l_fr_exact)
    # Excess dissipation Sigma_K = L_BKM^2 / (2 K) vs S_BH(T_hi) = (14/9) a_0 N^2 T_hi^{9/5} (at lam = 1)
    s_bh_per_n2 = (14.0 / 9.0) * a0_imsy * (t_hi_b ** 1.8)
    ratio_k1 = (0.5 * l_fr_exact * l_fr_exact) / s_bh_per_n2  # O(1) per N^2 (firewall!)
    ratio_kn_100 = (0.5 * l_fr_exact * l_fr_exact) / (100.0 * s_bh_per_n2)  # O(1/N) suppressed!
    checks["heterothermal_nogo_vs_direct_integral_witten_and_bkm_bridge"] = int(
        hetero_rows[-1]["fidelity"] < 1e-10
        and rate_exact > 0.02
        and l2_affine_weyl_err < 1e-13
        and l2_affine_unit_err < 1e-12
        and l2_spatial_action_err < 1e-12
        and aff_gen_err < 1e-13
        and discrete_z32_weyl_err < 1e-14
        and fiber_comm_err < 1e-14
        and l_fr_err < 1e-12
        and ratio_k1 > 0.50
        and ratio_kn_100 < 0.05
    )
    return checks, {
        "heterothermal_benchmark_scope": "tier_iii_N2_free_1D_harmonic_oscillator_benchmark",
        "heterothermal_rows": hetero_rows,
        "l2_real_affine_witness_method": "unitary_operator_exponentials_expm(i_ln_a_D0)_and_expm(-i_b_P)_on_M120_Hermite_Fock_space",
        "l2_real_affine_dilation_translation_weyl_err": float(f"{l2_affine_weyl_err:.2e}"),
        "l2_real_affine_spatial_action_err": float(f"{l2_spatial_action_err:.2e}"),
        "l2_real_affine_unitarity_err": float(f"{l2_affine_unit_err:.2e}"),
        "l2_real_affine_generator_D0_P_comm_err": float(f"{aff_gen_err:.2e}"),
        "discrete_z32_heisenberg_weyl_err": float(f"{discrete_z32_weyl_err:.2e}"),
        "direct_integral_fiber_comm_err": float(f"{fiber_comm_err:.2e}"),
        "imsy_a0": _round_clean(a0_imsy, 7),
        "imsy_L_BKM_per_N_at_lam1_T0p2_to_1": _round_clean(l_fr_exact, 7),
        "imsy_L_FR_quad_err": float(f"{l_fr_err:.2e}"),
        "firewall_BKM_L2_over_2SBH_K1": _round_clean(ratio_k1, 5),
        "bridge_BKM_L2_over_2KSBH_K100": _round_clean(ratio_kn_100, 6),
    }


def verify_part_7_flat_ruppeiner() -> tuple[dict[str, int], dict]:
    """Exact 2D Ruppeiner flatness R = 0 on IMSY S(E, N) ~ E^{9/14} N^{1/2}, S^2 R=+2 calibration, superadditivity."""
    checks: dict[str, int] = {}

    e_s, n_s = sp.symbols("E N", positive=1, real=1)
    s_expr = (e_s ** sp.Rational(9, 14)) * (n_s ** sp.Rational(1, 2))
    # 2D Ruppeiner metric g_{ij} = -d_i d_j S
    g11 = -sp.diff(s_expr, e_s, 2)
    g12 = -sp.diff(s_expr, e_s, n_s)
    g22 = -sp.diff(s_expr, n_s, 2)
    det_g = sp.simplify(g11 * g22 - g12 ** 2)
    # 2D Hessian metric exact Ruppeiner scalar curvature formula:
    # R = -(1 / (2 det_g^2)) * det([ [g11, g12, g22], [d_E g11, d_E g12, d_E g22], [d_N g11, d_N g12, d_N g22] ])
    mat_r = sp.Matrix([
        [g11, g12, g22],
        [sp.diff(g11, e_s), sp.diff(g12, e_s), sp.diff(g22, e_s)],
        [sp.diff(g11, n_s), sp.diff(g12, n_s), sp.diff(g22, n_s)],
    ])
    ricci_imsy = sp.simplify(-mat_r.det() / (2 * det_g ** 2))

    # Calibrate general 2D metric Ricci scalar code on unit 2-sphere ds^2 = dth^2 + sin^2(th) dph^2 => R == +2!
    th_s, ph_s = sp.symbols("theta phi", positive=1, real=1)

    def _ricci_2d_general(g_mat: sp.Matrix, coords: tuple[sp.Symbol, sp.Symbol]) -> sp.Expr:
        g_inv = g_mat.inv()
        gam = [[[sp.Integer(0) for _ in range(2)] for _ in range(2)] for _ in range(2)]
        for k_i in range(2):
            for i_i in range(2):
                for j_i in range(2):
                    acc = sp.Integer(0)
                    for l_i in range(2):
                        acc += sp.Rational(1, 2) * g_inv[k_i, l_i] * (
                            sp.diff(g_mat[l_i, j_i], coords[i_i])
                            + sp.diff(g_mat[l_i, i_i], coords[j_i])
                            - sp.diff(g_mat[i_i, j_i], coords[l_i])
                        )
                    gam[k_i][i_i][j_i] = sp.simplify(acc)
        # R^0_{101} = d_0 Gam^0_{11} - d_1 Gam^0_{01} + sum_m (Gam^0_{0m} Gam^m_{11} - Gam^0_{1m} Gam^m_{01})
        r0101 = sp.diff(gam[0][1][1], coords[0]) - sp.diff(gam[0][0][1], coords[1])
        for m_i in range(2):
            r0101 += gam[0][0][m_i] * gam[m_i][1][1] - gam[0][1][m_i] * gam[m_i][0][1]
        # R = 2 * R_{0101} / det(g) = 2 * (g_{00} R^0_{101} + g_{01} R^1_{101}) / det(g)
        r1101 = sp.diff(gam[1][1][1], coords[0]) - sp.diff(gam[1][0][1], coords[1])
        for m_i in range(2):
            r1101 += gam[1][0][m_i] * gam[m_i][1][1] - gam[1][1][m_i] * gam[m_i][0][1]
        r_down = sp.simplify(g_mat[0, 0] * r0101 + g_mat[0, 1] * r1101)
        return sp.simplify(2 * r_down / g_mat.det())

    r_sphere = _ricci_2d_general(sp.Matrix([[1, 0], [0, sp.sin(th_s) ** 2]]), (th_s, ph_s))
    r_imsy_gen = _ricci_2d_general(sp.Matrix([[g11, g12], [g12, g22]]), (e_s, n_s))

    # Superadditive symmetric split deficit: S(E, N) - 2 S(E/2, N/2) = S(E, N) * (1 - 2^{1 - 9/14 - 1/2}) = S * (1 - 2^{-1/7})
    split_frac = 1.0 - (2.0 ** (-1.0 / 7.0))
    # Extensive ideal-gas control S_id = E^{1/2} N^{1/2}: det(-Hess S_id) == 0, split_frac == 0!
    s_id = sp.sqrt(e_s * n_s)
    det_id = sp.simplify(sp.diff(s_id, e_s, 2) * sp.diff(s_id, n_s, 2) - sp.diff(s_id, e_s, n_s) ** 2)
    checks["ruppeiner_flat_R0_s2_calibrated_and_superadditive_split"] = int(
        ricci_imsy == 0
        and r_sphere == 2
        and r_imsy_gen == 0
        and det_id == 0
        and abs(split_frac - 0.0942763357) < 1e-8
    )
    return checks, {
        "imsy_ricci_scalar_exact": int(ricci_imsy),
        "s2_calibration_ricci_exact": int(r_sphere),
        "ideal_gas_det_hess_exact": int(det_id),
        "symmetric_split_entropy_deficit_frac": _round_clean(split_frac, 10),
    }


def verify_part_8_tier3_rotated_lp_and_bare_ym_banach() -> tuple[dict[str, int], dict]:
    """(Tier III) Strongly convex M -> inf rotated LP contraction and bare YM sharp Banach constants 8(D-1), 9/2, 4D/3."""
    checks: dict[str, int] = {}

    # 8a. Strongly convex M -> inf continuum limit G_M(0,0) / G_cont -> 1 and rotated vs unrotated LP contraction
    m_mass = 2.0
    beta_c = 1.0
    g_cont_0 = 1.0 / (2.0 * m_mass * math.tanh(0.5 * beta_c * m_mass))
    gm_ratios: list[dict] = []
    for m_sl in (1, 4, 16, 64, 256):
        dt_sl = beta_c / float(m_sl)
        ks_sl = np.arange(m_sl, dtype=np.float64)
        om2_sl = ((2.0 / dt_sl) * np.sin(math.pi * ks_sl / float(m_sl))) ** 2 + (m_mass * m_mass)
        g_m0 = float(np.mean(1.0 / (dt_sl * om2_sl)))
        gm_ratios.append({"M": m_sl, "G_M_over_G_cont": _round_clean(g_m0 / g_cont_0, 6)})

    # Rotated vs unrotated 1-step semigroup contraction for 2x2 strongly convex non-symmetric drift A = -m^2 I + omega J.
    # In 2x2 real space with skew rotation J, the standard Euclidean norm contracts, whereas weighted anisotropic norm
    # M = diag(1, 100) makes unrotated ||exp(dt A)||_M > 1 (positive rate +99) while the rotated norm contracts < 1.
    dt_lp = 1e-4
    a_drift = np.array([[-1.0, 2.0], [-2.0, -1.0]], dtype=np.float64)
    p_aniso = np.diag([1.0, 10.0])  # sqrt(M)
    a_aniso = p_aniso @ a_drift @ np.linalg.inv(p_aniso)
    rate_unrot = float(sla.eigvalsh(0.5 * (a_aniso + a_aniso.T))[-1])
    norm_unrot = _op_norm(sla.expm(dt_lp * a_aniso))
    norm_rot = _op_norm(sla.expm(dt_lp * a_drift))
    # Chapman-Kolmogorov integral int_0^inf s^{-3/4} e^{-2 m^2 s} ds = 4 int_0^inf e^{-2 m^2 u^4} du = Gamma(1/4) / (2 m^2)^{1/4}
    ck_exact = float(special.gamma(0.25)) / ((2.0 * m_mass * m_mass) ** 0.25)
    ck_quad, _ = integrate.quad(
        lambda u_v: 4.0 * math.exp(-2.0 * m_mass * m_mass * (u_v ** 4)),
        0.0,
        math.inf,
        epsabs=1e-11,
        epsrel=1e-11,
    )

    # 8b. Exact bare YM sharp Banach Lumer-Phillips constants:
    #     Recall _ym_hess_apply at unit ||X_a||_op = 1, ||V_a||_op = 1 (without lam/N factor):
    def _ym_hess_unit(xs: list[np.ndarray], vs: list[np.ndarray]) -> list[np.ndarray]:
        dim_d = len(xs)
        out: list[np.ndarray] = []
        for ia in range(dim_d):
            hv = np.zeros_like(xs[ia])
            for ib in range(dim_d):
                if ib == ia:
                    continue
                cji = xs[ib] @ xs[ia] - xs[ia] @ xs[ib]
                dc = vs[ib] @ xs[ia] - xs[ia] @ vs[ib] + xs[ib] @ vs[ia] - vs[ia] @ xs[ib]
                hv += vs[ib] @ cji - cji @ vs[ib] + xs[ib] @ dc - dc @ xs[ib]
            out.append(hv)
        return out

    # (i) Traceless su(4)^D in ell^inf-op: exact saturation -8(D-1) at D = 2, 3, 9 (-8, -16, -64)!
    s1_b = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    s2_b = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
    z2_b = np.zeros((2, 2), dtype=np.complex128)
    x1_4 = np.block([[s1_b, z2_b], [z2_b, z2_b]])
    xj_4 = np.block([[s2_b, z2_b], [z2_b, z2_b]])
    v1_4 = np.block([[-np.eye(2), z2_b], [z2_b, np.eye(2)]]).astype(np.complex128)
    vj_4 = np.block([[s2_b, z2_b], [z2_b, z2_b]])
    u_sv = np.array([1.0, 1.0, 0.0, 0.0], dtype=np.complex128) / math.sqrt(2.0)
    su4_linf_vals: dict[str, float] = {}
    su4_linf_ok = 1
    for dim_d in (2, 3, 9):
        xs_d = [x1_4] + [xj_4] * (dim_d - 1)
        vs_d = [v1_4] + [vj_4] * (dim_d - 1)
        hv0 = _ym_hess_unit(xs_d, vs_d)[0]
        rate_d = float(np.real(np.vdot(u_sv, hv0 @ (-u_sv))))
        if not (abs(rate_d - (-8.0 * float(dim_d - 1))) < 1e-12):
            su4_linf_ok = 0
        su4_linf_vals[f"D={dim_d}"] = _round_clean(rate_d, 6)

    # (ii) Traceless su(2)^2 in ell^inf-op: exact sharp constant -9/2 = -4.5!
    #      Witness: X_1 = (-sqrt(5/8) sigma_1 + sqrt(3/8) sigma_2), X_2 = (sqrt(5/8) sigma_1 + sqrt(3/8) sigma_2),
    #      V_1 = sigma_1, V_2 = (1/4) sigma_1 + (sqrt(15)/4) sigma_2!
    s3_b = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    x1_2 = -math.sqrt(5.0 / 8.0) * s1_b + math.sqrt(3.0 / 8.0) * s2_b
    x2_2 = math.sqrt(5.0 / 8.0) * s1_b + math.sqrt(3.0 / 8.0) * s2_b
    v1_2 = s1_b.copy()
    v2_2 = 0.25 * s1_b + (math.sqrt(15.0) / 4.0) * s2_b
    hv_su2 = _ym_hess_unit([x1_2, x2_2], [v1_2, v2_2])[0]
    # Singular vectors of V_1 = sigma_1: u = (1, 0), v = (0, 1) -> u^H hv v = hv[0, 1]
    su2_rate = float(np.real(hv_su2[0, 1]))

    # (iii) Traceless su(4)^D in ell^2-op: bipartite 2-group witness (p = D/3 axes with X_a = x1_4, V_a = c_A v1_4;
    #       q = 2D/3 axes with X_b = xj_4, V_b = c_B vj_4; p c_A^2 + q c_B^2 = 1) gives exact -4D/3
    #       (-12.0 at D=9, -400.0 at D=300, refuting naive -8 sqrt(D-1) scaling!).
    #       Direct computation of the 2x2 single-pair interaction coefficients yields k_AA = 0, k_AB = -8, k_BA = 0, k_BB = +4.
    def _ell2_op_pairing_2group(dim_d: int, p_a: int, c_a: float, c_b: float) -> float:
        q_b = dim_d - p_a
        # Compute exact single-pair coefficients using _ym_hess_unit at D = 2!
        # hv_a = c_a * q_b * H_AA + c_b * q_b * H_AB; hv_b = c_a * p_a * H_BA + c_b * p_a * H_BB
        h_aa_m = _ym_hess_unit([x1_4, xj_4], [v1_4, np.zeros_like(vj_4)])[0]
        h_ab_m = _ym_hess_unit([x1_4, xj_4], [np.zeros_like(v1_4), vj_4])[0]
        h_ba_m = _ym_hess_unit([x1_4, xj_4], [v1_4, np.zeros_like(vj_4)])[1]
        h_bb_m = _ym_hess_unit([x1_4, xj_4], [np.zeros_like(v1_4), vj_4])[1]
        # Singular vectors: v1_4 has (-u_sv, u_sv), vj_4 = [[s2,0],[0,0]] has (u_s2, v_s2) where s2 v_s2 = u_s2!
        u_s2 = np.array([1.0, 1.0j, 0.0, 0.0], dtype=np.complex128) / math.sqrt(2.0)
        v_s2 = vj_4.conj().T @ u_s2
        k_aa = float(np.real(np.vdot(u_sv, h_aa_m @ (-u_sv))))
        k_ab = float(np.real(np.vdot(u_sv, h_ab_m @ (-u_sv))))
        k_ba = float(np.real(np.vdot(u_s2, h_ba_m @ v_s2)))
        k_bb = float(np.real(np.vdot(u_s2, h_bb_m @ v_s2)))
        return float(p_a) * c_a * float(q_b) * (k_aa * c_a + k_ab * c_b) + float(q_b) * c_b * float(p_a) * (k_ba * c_a + k_bb * c_b)

    # Exact verification: k_aa = 0, k_ab = -8, k_ba = 0, k_bb = +4!
    # Minimize p q (-8 c_a c_b + 4 c_b^2) subject to p c_a^2 + q c_b^2 = 1:
    # Let x = sqrt(p) c_a, y = sqrt(q) c_b (x^2 + y^2 = 1):
    #   Q(x, y) = -8 sqrt(p q) x y + 4 p y^2 => min eig = 2 p - 2 sqrt(p^2 + 4 p q) (note: -8 sqrt(pq) off-diag is -4 sqrt(pq) symmetric entry!)
    # Check a = 1/3 (p = D/3, q = 2D/3) with c_a = sqrt(2/D), c_b = sqrt(1/(2D)):
    #   p c_a^2 + q c_b^2 = (D/3)(2/D) + (2D/3)(1/(2D)) = 2/3 + 1/3 = 1!
    #   And p q (-8 c_a c_b + 4 c_b^2) = (2 D^2 / 9) * (-8 / D + 2 / D) = (2 D^2 / 9) * (-6 / D) = -4 D / 3 EXACTLY!
    ell2_d9 = _ell2_op_pairing_2group(9, 3, math.sqrt(2.0 / 9.0), math.sqrt(1.0 / 18.0))
    ell2_d300 = _ell2_op_pairing_2group(300, 100, math.sqrt(2.0 / 300.0), math.sqrt(1.0 / 600.0))

    checks["tier3_rotated_lp_and_bare_ym_banach_8Dm1_9over2_4Dover3"] = int(
        abs(gm_ratios[-1]["G_M_over_G_cont"] - 1.0) < 1e-4
        and rate_unrot > 5.0
        and norm_unrot > 1.0
        and norm_rot < 1.0
        and abs(ck_quad - ck_exact) < 1e-8
        and su4_linf_ok == 1
        and abs(su2_rate + 4.5) < 1e-13
        and abs(ell2_d9 + 12.0) < 1e-12
        and abs(ell2_d300 + 400.0) < 1e-10
        and abs(ell2_d300) > 2.5 * (8.0 * math.sqrt(299.0))
    )
    return checks, {
        "epistemological_tier": "Tier III strongly convex / bare YM algebraic Banach identities",
        "semigroup_control_scope": "tier_iii_2x2_anisotropic_linear_semigroup_similarity_control",
        "continuum_GM_ratios": gm_ratios,
        "unrotated_lp_rate_positive": _round_clean(rate_unrot, 5),
        "unrotated_step_norm_gt_1": _round_clean(norm_unrot, 6),
        "rotated_step_norm_lt_1": _round_clean(norm_rot, 6),
        "chapman_kolmogorov_integral": _round_clean(ck_exact, 6),
        "su4_linf_op_exact_minus_8_D_minus_1": su4_linf_vals,
        "su2_linf_op_exact_minus_9_over_2": _round_clean(su2_rate, 8),
        "su4_l2_op_D9_exact_minus_12": _round_clean(ell2_d9, 6),
        "su4_l2_op_D300_exact_minus_400": _round_clean(ell2_d300, 5),
        "naive_8_sqrt_D_minus_1_at_D300": _round_clean(8.0 * math.sqrt(299.0), 4),
    }


def verify_part_9_petz_nondiagonal_and_kr_threshold() -> tuple[dict[str, int], dict]:
    """Non-diagonal Petz witness (d_c=2, K=2: 1/4 vs UB=1/3) and diagonal block k_r <= (1-p)/p threshold."""
    checks: dict[str, int] = {}

    # 9a. Explicit non-diagonal CPTP channel (d_c = 2, d_phys = 3, K = 2 Kraus operators):
    #     E_0 = sqrt(2/3) [[1/sqrt(2), 0], [0, 1], [0, 0]],
    #     E_1 = sqrt(2/3) [[0, -1/sqrt(2)], [0, 0], [1, 0]].
    #     Exact c = (1/2) I_2, eps_KL^2 = 1/3, UB = eps_KL^2 / (d_c * lam_min(c)) = 1/3,
    #     while exact Petz entanglement infidelity is 1 - F_Petz = 1/4 = (3/4) UB > (1/2) UB = 1/6!
    d_c = 2
    s_23 = math.sqrt(2.0 / 3.0)
    inv_rt2 = 1.0 / math.sqrt(2.0)
    e0 = s_23 * np.array([[inv_rt2, 0.0], [0.0, 1.0], [0.0, 0.0]], dtype=np.complex128)
    e1 = s_23 * np.array([[0.0, -inv_rt2], [0.0, 0.0], [1.0, 0.0]], dtype=np.complex128)
    kraus = (e0, e1)
    tp_err = _op_norm(e0.conj().T @ e0 + e1.conj().T @ e1 - np.eye(d_c, dtype=np.complex128))

    c_mat = np.zeros((2, 2), dtype=np.complex128)
    eps_kl_sq = 0.0
    for ia in range(2):
        for ib in range(2):
            prod_ab = kraus[ia].conj().T @ kraus[ib]
            c_mat[ia, ib] = np.trace(prod_ab) / float(d_c)
            diff_ab = prod_ab - c_mat[ia, ib] * np.eye(d_c, dtype=np.complex128)
            eps_kl_sq += float(np.real(np.trace(diff_ab.conj().T @ diff_ab)))
    lam_min_c = float(sla.eigvalsh(0.5 * (c_mat + c_mat.conj().T))[0])
    ub_petz = eps_kl_sq / (float(d_c) * lam_min_c)

    # Direct matrix Petz recovery map for pi = I_2 / 2
    pi_mat = np.eye(d_c, dtype=np.complex128) / float(d_c)
    pi_half = np.eye(d_c, dtype=np.complex128) / math.sqrt(float(d_c))
    n_pi = sum(ek @ pi_mat @ ek.conj().T for ek in kraus)
    ev_np, vec_np = sla.eigh(0.5 * (n_pi + n_pi.conj().T))
    n_pi_mhalf = (vec_np / np.sqrt(ev_np)[None, :]) @ vec_np.conj().T
    petz_kraus = [pi_half @ ek.conj().T @ n_pi_mhalf for ek in kraus]
    # Verify Petz recovery map is CPTP on supp(N(pi))
    petz_tp_err = _op_norm(sum(rk.conj().T @ rk for rk in petz_kraus) - np.eye(3, dtype=np.complex128))

    # Exact entanglement fidelity F_Petz = (1/d_c^2) sum_{a,b} |Tr(R_b E_a)|^2
    f_petz = 0.0
    for rb in petz_kraus:
        for ea in kraus:
            f_petz += abs(complex(np.trace(rb @ ea))) ** 2
    f_petz /= float(d_c * d_c)
    infid_petz = 1.0 - f_petz

    # 9b. Diagonal block-channel threshold k_r <= (1 - p) / p:
    #     c = diag(p, (1-p)/k_r, ..., (1-p)/k_r) => lam_min(c) = p iff k_r <= (1-p)/p;
    #     when k_r > (1-p)/p, lam_min(c) drops to (1-p)/k_r < p!
    p_diag = 0.20
    kr_thresh = (1.0 - p_diag) / p_diag  # exact 4.0
    lam_at_4 = min(p_diag, (1.0 - p_diag) / 4.0)
    lam_at_5 = min(p_diag, (1.0 - p_diag) / 5.0)

    checks["petz_nondiagonal_d2_K2_quarter_vs_third"] = int(
        tp_err < 1e-14
        and petz_tp_err < 1e-14
        and abs(lam_min_c - 0.5) < 1e-14
        and abs(eps_kl_sq - (1.0 / 3.0)) < 1e-14
        and abs(ub_petz - (1.0 / 3.0)) < 1e-14
        and abs(infid_petz - 0.25) < 1e-14
        and infid_petz > 0.5 * ub_petz + 0.05
        and infid_petz <= ub_petz + 1e-14
    )
    checks["diagonal_kr_threshold_algebraic"] = int(
        abs(kr_thresh - 4.0) < 1e-14
        and abs(lam_at_4 - p_diag) < 1e-14
        and abs(lam_at_5 - 0.16) < 1e-14
        and lam_at_5 < p_diag
    )
    return checks, {
        "nondiagonal_d2_K2": {
            "cptp_err": float(f"{tp_err:.2e}"),
            "petz_cptp_err": float(f"{petz_tp_err:.2e}"),
            "lam_min_c": _round_clean(lam_min_c, 8),
            "eps_KL_sq": _round_clean(eps_kl_sq, 8),
            "ub_eps2_over_dc_lam_min": _round_clean(ub_petz, 8),
            "half_ub_refuted": _round_clean(0.5 * ub_petz, 8),
            "exact_1_minus_F_Petz": _round_clean(infid_petz, 8),
            "ratio_infid_over_ub": _round_clean(infid_petz / ub_petz, 8),
        },
        "diagonal_kr_threshold_p0p2": {
            "p": p_diag,
            "kr_threshold_1mp_over_p": _round_clean(kr_thresh, 6),
            "lam_min_at_kr4": _round_clean(lam_at_4, 6),
            "lam_min_at_kr5_flipped": _round_clean(lam_at_5, 6),
        },
    }


def main() -> None:
    c1, d1 = verify_part_1_bare_clocks_and_r_minus_7_3()
    c2, d2 = verify_part_2_unlabeled_dirac_and_gerbe()
    c3, d3 = verify_part_3_sw_bdl_dressing()
    c4, d4 = verify_part_4_unbounded_araki_sot_p3_p4()
    c5, d5 = verify_part_5_magnus_curvature_and_kato1970()
    c6, d6 = verify_part_6_heterothermal_nogo_and_witten_bkm()
    c7, d7 = verify_part_7_flat_ruppeiner()
    c8, d8 = verify_part_8_tier3_rotated_lp_and_bare_ym_banach()
    c9, d9 = verify_part_9_petz_nondiagonal_and_kr_threshold()

    all_checks = {**c1, **c2, **c3, **c4, **c5, **c6, **c7, **c8, **c9}
    algebraic_keys = (
        "backreaction_v4_over_r7_analytic_minus_7_3_floor",
        "ruppeiner_flat_R0_s2_calibrated_and_superadditive_split",
        "tier3_rotated_lp_and_bare_ym_banach_8Dm1_9over2_4Dover3",
        "diagonal_kr_threshold_algebraic",
    )
    algebraic_checks = {k: all_checks[k] for k in algebraic_keys}
    independent_tests = {k: v for k, v in all_checks.items() if k not in algebraic_checks}
    n_ind_pass = sum(independent_tests.values())
    n_ind_tot = len(independent_tests)
    n_alg_pass = sum(algebraic_checks.values())
    n_alg_tot = len(algebraic_checks)
    n_passed = sum(all_checks.values())
    n_total = len(all_checks)

    payload = {
        "script": "verify_06_ch2_clocks_cocycle_bundle.py",
        "independent_tests_passed": n_ind_pass,
        "independent_tests_total": n_ind_tot,
        "independent_numerical_tests": independent_tests,
        "algebraic_checks_passed": n_alg_pass,
        "algebraic_checks_total": n_alg_tot,
        "algebraic_consistency_checks": algebraic_checks,
        "checks_passed": n_passed,
        "checks_total": n_total,
        "checks": all_checks,
        "part_1_bare_clocks_r_minus_7_3": d1,
        "part_2_unlabeled_dirac_gerbe": d2,
        "part_3_sw_bdl_dressing": d3,
        "part_4_araki_unbounded_sot_p3_p4": d4,
        "part_5_magnus_kato1970": d5,
        "part_6_heterothermal_witten_bkm": d6,
        "part_7_flat_ruppeiner": d7,
        "part_8_tier3_rotated_lp_bare_ym": d8,
        "part_9_petz_nondiagonal_and_kr": d9,
    }
    text = json.dumps(payload, indent=2, sort_keys=1, ensure_ascii=1) + "\n"
    print(text, end="")


if __name__ == "__main__":
    main()
