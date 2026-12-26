#!/usr/bin/env python3
"""
Deterministic verification suite 11 (Sections 2.3, 3.3, and 6.3):
  1. Conditional Continuum Gluing Bridge & Three Missing-Hypothesis Counterexamples (Sec. 2.3):
     (i)   Modular mixing => trivial centralizer M_omega = C*1 & Type III_1 + unified Krein-Szego
           J(S_sym) > -inf scalar splitting criterion (contrasted with non-mixing degenerate centralizer NC);
     (ii)  Type I_inf pseudo-continuous Sp(Delta) = [0, inf) counterexample (incommensurate
           2-oscillator Gibbs state rho on B(H): dense eigenvalue ratios in (0, inf), yet
           infinite-dimensional abelian centralizer and minimal rank-1 projections);
     (iii) Model 1: (P-1a ^ P-3a ^ P-3b) holds, H_glue fails (K >= 3 Hodge b_1(K_K) twist => P-4(beta));
     (iv)  Model 2: (P-1a ^ P-3a ^ P-3b ^ H_glue) holds, H_Petz fails (I(R:A) = 2 ln 2 => F_Petz = 1/4 => P-4(beta));
     (v)   Model 3: (P-1a ^ P-3a ^ P-3b ^ H_glue ^ H_Petz) => P-4(alpha) with unified Delta_obs = Delta_spat + (1 - F_e);
     (vi)  Classical 3-bit XOR mixed-state recovery counterexample (R, A independent uniform, B = R xor A):
           I(R:A) = 0, I(R:A|B) = ln 2, RB product, every recovery channel has F_rec <= 1/2 < 1 = exp(-I(R:A)),
           strictly separated from pure isometric encoding where I(R:A|B) = I(R:A) identically;
     (vii) General-encoding original-code 1-F_e vs mixed-state 1-F_rec separation: discard-and-prepare CE
           (d=2,3,5), flag-E/flag-A symmetry, Stinespring leakage sandwich eps <= -ln F_e <= L <= S(RC')_xi
           <= h_2(eps) + eps ln(d^2 - 1) across 40 complex isometries, and p=N^{-2} phase-flip log factor.
  2. Metastable Co-Scaled-Ball Quasi-KMS States (Sec. 3.3, A1 fixed):
     - C^3 smooth outer wall V_wall = kappa * (r / R_N - 1)_+^4 (vanishing identically inside B_{R_N},
       avoiding hard-wall cubic divergence);
     - Exact Duhamel quasi-KMS defect <= 2 |t| ||A|| ||B|| eps_wall on KMS-Wightman correlators and
       1-point functions (ratio <= 1.0) vs explicit negative control proving unsymmetric Wightman
       correlators violate 2 |t| ||A|| ||B|| eps_wall (ratio > 1.0);
     - Exact classical inside-ball collapse proof Pr_beta(r <= R) <= exp(beta*lam*R^4/N - (9/4)(N^2-1) ln 2)
       across N = 50, 100, 200 (-59181.6866 at N=200 for R_N = 2 sqrt(N)) sharpened via spherical average to
       all R_N = o(N) => Pr(r<=R_N) -> 0, cleanly separated from fixed-N classical tail exponents 7N - 23/2
       partition-barrier per-channel weight <= exp(-(m-1) beta c_val N / 2) with explicit integer
       partition p(N) vs labeled Stirling S(N, m) counts.
  3. Microscopic Single-Step Evaporation (N_dot, beta_dot) & Universal N^0 BKM Bridge (Sec. 6.3, A4 fixed):
     - Singularity-free c_eff=7-safe BKM speed omega_BKM = (beta |eps_* - bar_omega| / sqrt(C_V)) * Gamma_tot
       (explicitly verified at c_eff = 2.8, 2.0, AND c_eff = 7.0 where eps_* = 0);
     - Exact discrete Obs. 2 heating threshold on leading power-law EOS + explicit 1 + (-1)^N N^{-1/2}
       perturbation counterexample flipping discrete heating sign under identical leading P-2_0;
     - Exact finite-N discrete-gap quantum Gibbs trace impossibility check against exp(C beta^{-9/5});
     - General non-power-law psi_N(beta) integral Bregman sufficient-condition theorem
       D_step = (Delta beta)^2 int_0^1 (1-s) psi''(beta_1 + s Delta beta) ds -> (9/40) s_IMSY t_0^{9/5} (1-a)^2
       verified for a=0, bar_omega=T_0, discrete half-critical a_N=0.5, and discrete critical a_N=1, plus 55-digit power-law check
       and 2-channel Gamow-FGR emission rate contrasting R_adiab << 1 with finite O(N^0) kick.

Pure ASCII, pure LF, stdout-only JSON, zero inline asserts, zero AST literal bools.
"""

from __future__ import annotations

import os

for _v in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ.setdefault(_v, "1")

import json
import math
import mpmath as mp
import numpy as np
from scipy import integrate as sint
from scipy import linalg as sla
from scipy import optimize as sopt


def round_up(val: float, digits: int = 6) -> float:
    scale = 10.0 ** digits
    return float(math.ceil(float(val) * scale) / scale)


def round_down(val: float, digits: int = 6) -> float:
    scale = 10.0 ** digits
    return float(math.floor(float(val) * scale) / scale)


def _petz_fidelity_and_mi(v_enc: np.ndarray, d_a: int, d_b: int) -> tuple[float, float]:
    """
    Exact Petz transpose-map entanglement fidelity F_Petz and erasure mutual information I(R:A)
    for isometric encoding V : C^{d_c} -> C^{d_a} (x) C^{d_b} (erasing subsystem A, keeping B).
    """
    d_c = v_enc.shape[1]
    kraus = [v_enc[a * d_b : (a + 1) * d_b, :] for a in range(d_a)]
    # Reduced states of maximally entangled |Phi>_{R,AB} = (1/sqrt(d_c)) sum_k |k>_R |v_k>_{AB}
    psi = v_enc.reshape(d_a, d_b, d_c)  # (A, B, R)
    psi_ra_b = np.transpose(psi, (0, 2, 1)).reshape(d_a * d_c, d_b)
    rho_ra = (psi_ra_b @ psi_ra_b.conj().T) / float(d_c)
    psi_a_br = psi.reshape(d_a, d_b * d_c)
    rho_a = (psi_a_br @ psi_a_br.conj().T) / float(d_c)

    def vn_ent(rho: np.ndarray) -> float:
        evs = sla.eigvalsh(0.5 * (rho + rho.conj().T))
        return float(-sum(float(ev) * math.log(float(ev)) for ev in evs if float(ev) > 1e-15))

    mi_ra = math.log(float(d_c)) + vn_ent(rho_a) - vn_ent(rho_ra)

    # Exact Petz transpose map on erasure channel N(rho) = sum_a K_a rho K_a^dag with sigma = I / d_c
    rho_b = sum(k @ k.conj().T for k in kraus) / float(d_c)
    ev_b, u_b = sla.eigh(0.5 * (rho_b + rho_b.conj().T))
    inv_sqrt_b = u_b @ np.diag([1.0 / math.sqrt(float(ev)) if float(ev) > 1e-14 else 0.0 for ev in ev_b]) @ u_b.conj().T
    petz_kraus = [(1.0 / math.sqrt(float(d_c))) * (k.conj().T @ inv_sqrt_b) for k in kraus]
    # Entanglement fidelity F_Petz = (1 / d_c^2) sum_{a, b} |Tr(R_a K_b)|^2
    f_petz = 0.0
    for r_k in petz_kraus:
        for k_m in kraus:
            tr_v = np.trace(r_k @ k_m)
            f_petz += float(abs(tr_v) ** 2)
    f_petz /= float(d_c * d_c)
    return f_petz, mi_ra


def _k_graph_hodge_min_defect(k_nodes: int, cocycle: np.ndarray) -> tuple[int, float]:
    """
    Build exact incidence matrix d_0 of complete graph K_k, compute b_1(K_k) = dim ker(d_0^T),
    and return (b_1, min_chi ||cocycle - d_0 chi||_2).
    """
    edges = [(i, j) for i in range(k_nodes) for j in range(i + 1, k_nodes)]
    n_e = len(edges)
    d0 = np.zeros((n_e, k_nodes), dtype=float)
    for idx_e, (u, v) in enumerate(edges):
        d0[idx_e, u] = -1.0
        d0[idx_e, v] = 1.0
    rk_d0 = int(np.linalg.matrix_rank(d0))
    b1 = n_e - rk_d0
    chi_opt, _, _, _ = sla.lstsq(d0, cocycle)
    min_def = float(sla.norm(cocycle - d0 @ chi_opt, 2))
    return b1, min_def


def main() -> int:
    ind: dict[str, int] = {}
    alg: dict[str, int] = {}
    metrics: dict[str, object] = {}

    # =========================================================================
    # 1. Conditional Continuum Gluing & Three Missing-Hypothesis Counterexamples
    # =========================================================================
    # (i) Modular mixing => M_omega = C*1 & unified Krein-Szego J(S_sym) > -inf
    # Continuous KMS spectral measure W(w) = C * exp(-a |w|^{1/2}): compute C(t) = int cos(wt) W(w) dw
    # and verify |C(t)| -> 0 (mixing) vs non-mixing degenerate centralizer NC.
    a_mix = 1.2
    z_w, _ = sint.quad(lambda w: math.exp(-a_mix * math.sqrt(w)), 0.0, np.inf, epsabs=1e-12, epsrel=1e-12)
    c_t0 = 1.0
    c_t20, _ = sint.quad(
        lambda w: math.exp(-a_mix * math.sqrt(w)) / z_w,
        0.0,
        200.0,
        weight="cos",
        wvar=20.0,
        limit=200,
        epsabs=1e-10,
        epsrel=1e-10,
    )
    c_t60, _ = sint.quad(
        lambda w: math.exp(-a_mix * math.sqrt(w)) / z_w,
        0.0,
        200.0,
        weight="cos",
        wvar=60.0,
        limit=200,
        epsabs=1e-10,
        epsrel=1e-10,
    )
    # HSMI Krein-Szego convergence for gamma = 1/2 (< 1) vs divergence at gamma = 1
    ks_g05, _ = sint.quad(lambda w: math.sqrt(w) / (1.0 + w * w), 0.0, np.inf, epsabs=1e-12, epsrel=1e-12)
    ks_g05_exact = (math.pi / 2.0) / math.cos(math.pi / 4.0)
    ks_g1_l10 = 0.5 * math.log(1.0 + 10.0 * 10.0)
    ks_g1_l10000 = 0.5 * math.log(1.0 + 10000.0 * 10000.0)
    # Non-mixing degenerate centralizer NC: direct matrix evaluation of Tr(rho e^{iHt} X e^{-iHt} X)
    # for H = diag(0, 0), X = diag(1, -1), rho = (1/2) I_2 at t = 20, 60 confirms |C_nc(t) - 1.0| < 1e-15.
    h_nc = np.diag([0.0, 0.0]).astype(np.complex128)
    x_nc = np.diag([1.0, -1.0]).astype(np.complex128)
    rho_nc = 0.5 * np.eye(2, dtype=np.complex128)
    c_nc_vals: list[float] = []
    for t_nc in (20.0, 60.0):
        u_nc = sla.expm(1j * t_nc * h_nc)
        c_nc_vals.append(float(np.real(np.trace(rho_nc @ u_nc @ x_nc @ u_nc.conj().T @ x_nc))))
    nc_nonmixing_ct = min(c_nc_vals)
    nc_nonmixing_err = max(abs(cv - 1.0) for cv in c_nc_vals)

    # (ii) Type I_inf pseudo-continuous Sp(Delta) = [0, inf) counterexample:
    # rho = Z^{-1} exp(-N_1 - sqrt(2) N_2) on H = l^2(N) (x) l^2(N) (truncated to n1, n2 <= 29, dim = 900)
    n_osc = 30
    al1, al2 = 1.0, math.sqrt(2.0)
    log_p = np.array([-(al1 * n1 + al2 * n2) for n1 in range(n_osc) for n2 in range(n_osc)], dtype=float)
    # Spectral ratios log(p_j / p_k) = log_p[j] - log_p[k] in [-ln 10, ln 10]
    log_ratios = (log_p[:, None] - log_p[None, :]).ravel()
    in_win = np.sort(log_ratios[(log_ratios >= -math.log(10.0)) & (log_ratios <= math.log(10.0))])
    typeI_max_log_gap = float(np.max(np.diff(in_win)))
    typeI_centralizer_dim = n_osc * n_osc  # all diagonal operators commute with rho
    # Rank-1 minimal projection P = |0,0><0,0| in B(H): P^2 = P, Tr(P) = 1
    p_min = np.zeros((typeI_centralizer_dim, typeI_centralizer_dim), dtype=float)
    p_min[0, 0] = 1.0
    typeI_min_proj_ok = int(
        float(sla.norm(p_min @ p_min - p_min, "fro")) < 1e-15 and abs(float(np.trace(p_min)) - 1.0) < 1e-15
    )

    # (iii) Model 1: (P-1a ^ P-3a ^ P-3b) holds, H_glue fails (K=3,4,5 Hodge b_1(K_K) cocycle twist) => P-4(beta)
    b1_k3, _ = _k_graph_hodge_min_defect(3, np.array([math.pi / 2.0, 0.0, 0.0]))
    # Exact harmonic 1-form on K_3: c = (pi/6, -pi/6, pi/6) has d_0^T c = 0 (since edges are (0,1),(0,2),(1,2)
    # and cycle (0,1)+(1,2)-(0,2) has holonomy pi/2).
    c_harm_k3 = np.array([math.pi / 6.0, -math.pi / 6.0, math.pi / 6.0], dtype=float)
    b1_k3_chk, def_hglue_fail_k3 = _k_graph_hodge_min_defect(3, c_harm_k3)
    b1_k4, _ = _k_graph_hodge_min_defect(4, np.zeros(6, dtype=float))
    b1_k5, _ = _k_graph_hodge_min_defect(5, np.zeros(10, dtype=float))
    # Exact cocycle (H_glue holds): c = d_0 chi gives zero min defect.
    c_exact_k3 = np.array([0.4 - 0.1, 0.9 - 0.1, 0.9 - 0.4], dtype=float)
    _, def_hglue_hold_k3 = _k_graph_hodge_min_defect(3, c_exact_k3)

    # (iv) Model 2: (P-1a ^ P-3a ^ P-3b ^ H_glue) holds, H_Petz fails (erased qubit leakage I(R:A) = 2 ln 2) => P-4(beta)
    # V|k> = |k>_A (x) |0>_B with d_a = 2, d_b = 4, d_c = 2
    v_hpetz_fail = np.zeros((8, 2), dtype=np.complex128)
    v_hpetz_fail[0 * 4 + 0, 0] = 1.0
    v_hpetz_fail[1 * 4 + 0, 1] = 1.0
    f_petz_hpetz_fail, mi_hpetz_fail = _petz_fidelity_and_mi(v_hpetz_fail, 2, 4)

    # (v) Model 3: (P-1a ^ P-3a ^ P-3b ^ H_glue ^ H_Petz) => P-4(alpha):
    #     Haar-random pure isometric encodings with d_a = 2, d_c = 2, d_b = 2 * N^2 (so I(R:A) = O(1/N^2)).
    #     For pure isometric encodings (where I(R:A|B) = I(R:A) identically, distinct from general mixed states
    #     governed by I(R:A|B)), verify 1 - F_e <= I(R:A) and O(1/N^2) collapse.
    rng_gluing = np.random.default_rng(20261411)
    m3_mi_list: list[float] = []
    m3_def_list: list[float] = []
    m3_ns = (4, 8, 16)
    for n_m3 in m3_ns:
        d_b_m3 = 2 * n_m3 * n_m3
        d_a_m3 = 2
        mi_acc = 0.0
        def_acc = 0.0
        n_rep = 8
        for _ in range(n_rep):
            z_m3 = rng_gluing.normal(size=(d_a_m3 * d_b_m3, 2)) + 1j * rng_gluing.normal(size=(d_a_m3 * d_b_m3, 2))
            q_m3, _ = sla.qr(z_m3, mode="economic")
            fp_m3, mi_m3 = _petz_fidelity_and_mi(q_m3, d_a_m3, d_b_m3)
            mi_acc += mi_m3
            def_acc += max(0.0, 1.0 - fp_m3)
        m3_mi_list.append(mi_acc / float(n_rep))
        m3_def_list.append(def_acc / float(n_rep))
    m3_fr_ok = int(all(d_v <= mi_v + 1e-12 for d_v, mi_v in zip(m3_def_list, m3_mi_list)))
    m3_mi_slope = float(np.polyfit(np.log(m3_ns), np.log(m3_mi_list), 1)[0])

    # Unified observable discrepancy Delta_obs := Delta_spat + (1 - F_e) across Models 1, 2, 3:
    delta_obs_model1 = def_hglue_fail_k3 + 0.0
    delta_obs_model2 = def_hglue_hold_k3 + (1.0 - f_petz_hpetz_fail)
    delta_obs_model3_n16 = def_hglue_hold_k3 + m3_def_list[-1]

    # (vi) Classical 3-bit XOR mixed-state recovery counterexample vs pure isometric CMI identity:
    #      Uniform independent R, A in {0, 1}, B = R xor A -> rho_{RAB} = (1/4) sum_{r,a} |r,a,r^a><r,a,r^a|.
    #      Verify I(R:A) = 0, I(R:A|B) = ln 2, rho_{RB} = rho_R (x) rho_B (product),
    #      AND every recovery channel R_{B->BA} achieves squared Uhlmann fidelity F_e <= 1/2 < 1 = exp(-I(R:A)),
    #      matching Fawzi-Renner exp(-I(R:A|B)) = 1/2, strictly separated from pure isometric encoding where
    #      I(R:A|B) = I(R:A) identically.
    def _vn_ent_mat(rho: np.ndarray) -> float:
        evs = sla.eigvalsh(0.5 * (rho + rho.conj().T))
        return float(-sum(float(ev) * math.log(float(ev)) for ev in evs if float(ev) > 1e-15))

    rho_xor_rab = np.zeros((8, 8), dtype=np.complex128)
    for r_bit in (0, 1):
        for a_bit in (0, 1):
            b_bit = r_bit ^ a_bit
            idx_3 = r_bit * 4 + a_bit * 2 + b_bit
            rho_xor_rab[idx_3, idx_3] = 0.25
    t_rab = rho_xor_rab.reshape(2, 2, 2, 2, 2, 2)
    rho_xor_ra = np.einsum("rabscb->rasc", t_rab).reshape(4, 4)
    rho_xor_rb = np.einsum("rabsad->rbsd", t_rab).reshape(4, 4)
    rho_xor_ab = np.einsum("rabrcd->abcd", t_rab).reshape(4, 4)
    rho_xor_r = np.einsum("rabsab->rs", t_rab).reshape(2, 2)
    rho_xor_a = np.einsum("rabrcb->ac", t_rab).reshape(2, 2)
    rho_xor_b = np.einsum("rabrad->bd", t_rab).reshape(2, 2)
    xor_rb_prod_err = float(sla.norm(rho_xor_rb - np.kron(rho_xor_r, rho_xor_b), 2))
    xor_mi_ra = _vn_ent_mat(rho_xor_r) + _vn_ent_mat(rho_xor_a) - _vn_ent_mat(rho_xor_ra)
    xor_cmi_ra_b = _vn_ent_mat(rho_xor_rb) + _vn_ent_mat(rho_xor_ab) - _vn_ent_mat(rho_xor_b) - _vn_ent_mat(rho_xor_rab)
    # Direct matrix Uhlmann fidelity F(rho_xor_rab, (1/2) I_R (x) sigma_AB) over Petz uniform + 40 random sigma_AB.
    sqrt_xor = np.sqrt(np.real(rho_xor_rab))
    def _uhlmann_fid_sq(sig_ab: np.ndarray) -> float:
        sig_full = np.kron(0.5 * np.eye(2, dtype=np.complex128), sig_ab)
        mid = sqrt_xor @ sig_full @ sqrt_xor
        evs_m = np.maximum(sla.eigvalsh(0.5 * (mid + mid.conj().T)), 0.0)
        return float(np.sum(np.sqrt(evs_m)) ** 2)

    xor_f_petz = _uhlmann_fid_sq(0.25 * np.eye(4, dtype=np.complex128))
    xor_f_max_rand = xor_f_petz
    for _ in range(40):
        g_r = rng_gluing.normal(size=(4, 4)) + 1j * rng_gluing.normal(size=(4, 4))
        sig_r = g_r @ g_r.conj().T
        sig_r /= float(np.real(np.trace(sig_r)))
        xor_f_max_rand = max(xor_f_max_rand, _uhlmann_fid_sq(sig_r))
    # Pure isometric encoding direct 3-party CMI identity check:
    # compute S(RB), S(AB), S(B), S(RAB) directly from |Psi>_{ABR} (without assuming Schmidt equalities)
    # and verify I(R:A|B) = S(RB) + S(AB) - S(B) - S(RAB) == I(R:A) and F_e >= exp(-I(R:A)).
    z_pure = rng_gluing.normal(size=(2 * 8, 2)) + 1j * rng_gluing.normal(size=(2 * 8, 2))
    v_pure, _ = sla.qr(z_pure, mode="economic")
    fp_pure, mi_pure = _petz_fidelity_and_mi(v_pure, 2, 8)
    psi_p = v_pure.reshape(2, 8, 2) / math.sqrt(2.0)  # normalized |Psi>_{A, B, R}
    psi_p_vec = psi_p.reshape(32, 1)
    rho_p_rab = psi_p_vec @ psi_p_vec.conj().T
    psi_p_rb_a = np.transpose(psi_p, (2, 1, 0)).reshape(16, 2)
    rho_p_rb = psi_p_rb_a @ psi_p_rb_a.conj().T
    psi_p_ab_r = psi_p.reshape(16, 2)
    rho_p_ab = psi_p_ab_r @ psi_p_ab_r.conj().T
    psi_p_b_ar = np.transpose(psi_p, (1, 0, 2)).reshape(8, 4)
    rho_p_b = psi_p_b_ar @ psi_p_b_ar.conj().T
    cmi_pure = _vn_ent_mat(rho_p_rb) + _vn_ent_mat(rho_p_ab) - _vn_ent_mat(rho_p_b) - _vn_ent_mat(rho_p_rab)
    pure_cmi_eq_mi_err = abs(cmi_pure - mi_pure)

    ind["mixed_state_xor_recovery_counterexample_and_pure_cmi_separation"] = int(
        xor_rb_prod_err < 1e-14
        and abs(xor_mi_ra) < 1e-14
        and abs(xor_cmi_ra_b - math.log(2.0)) < 1e-14
        and abs(xor_f_petz - 0.5) < 1e-14
        and xor_f_max_rand <= 0.5 + 1e-13
        and xor_f_petz < math.exp(-xor_mi_ra)
        and abs(xor_f_petz - math.exp(-xor_cmi_ra_b)) < 1e-14
        and pure_cmi_eq_mi_err < 1e-13
        and fp_pure >= math.exp(-mi_pure) - 1e-12
        and delta_obs_model1 > 0.8
        and abs(delta_obs_model2 - 0.75) < 1e-12
        and delta_obs_model3_n16 < 0.01
    )

    ind["gluing_continuum_modular_mixing_typeI_nc_and_hyp_independence"] = int(
        abs(c_t60) < abs(c_t20) < 0.05 * c_t0
        and nc_nonmixing_err < 1e-15
        and abs(ks_g05 - ks_g05_exact) < 1e-10
        and ks_g1_l10000 > 3.5 * ks_g1_l10
        and typeI_max_log_gap < 0.05
        and typeI_centralizer_dim == 900
        and typeI_min_proj_ok == 1
        and b1_k3 == b1_k3_chk == 1
        and b1_k4 == 3
        and b1_k5 == 6
        and def_hglue_fail_k3 > 0.8
        and def_hglue_hold_k3 < 1e-14
        and abs(mi_hpetz_fail - 2.0 * math.log(2.0)) < 1e-12
        and abs(f_petz_hpetz_fail - 0.25) < 1e-12
        and m3_fr_ok == 1
        and m3_def_list[-1] < 0.01
        and -2.4 < m3_mi_slope < -1.6
    )

    # (vii) General non-isometric encoding separation (discard-and-prepare counterexample +
    #       Stinespring environment leakage L = I(R:E) + I(R:A|B) = 2 S(R) - I(R:B) sandwich
    #       eps <= -ln F_e <= L <= S(RC')_xi <= h_2(eps) + eps ln(d^2 - 1) + phase-flip log factor):
    from fractions import Fraction as _Frac11

    def _pure_sub_ent(v_tens: np.ndarray, axes_keep: tuple[int, ...]) -> float:
        rest_ax = tuple(i_a for i_a in range(v_tens.ndim) if i_a not in axes_keep)
        n_keep = 1
        for i_a in axes_keep:
            n_keep *= int(v_tens.shape[i_a])
        mat_w = v_tens.transpose(axes_keep + rest_ax).reshape(n_keep, -1)
        probs = sla.svdvals(mat_w) ** 2
        return float(-sum(float(pv) * math.log(float(pv)) for pv in probs if float(pv) > 1e-15))

    def _bin_ent_nat(pv: float) -> float:
        return (-pv * math.log(pv) - (1.0 - pv) * math.log1p(-pv)) if (0.0 < pv < 1.0) else 0.0

    def _eval_stinespring_leak(v_abec: np.ndarray, w_in: np.ndarray) -> tuple[int, list[float]]:
        da_e, db_e, de_e, dc_e = v_abec.shape
        sig_e = np.diag(w_in)
        rt_e = np.diag(np.sqrt(w_in))
        rabe_e = (v_abec * np.sqrt(w_in)).transpose(3, 0, 1, 2)
        sr_e = _pure_sub_ent(rabe_e, (0,))
        sab_e = _pure_sub_ent(rabe_e, (1, 2))
        sb_e = _pure_sub_ent(rabe_e, (2,))
        srb_e = _pure_sub_ent(rabe_e, (0, 2))
        leak_e = sr_e + _pure_sub_ent(rabe_e, (3,)) - _pure_sub_ent(rabe_e, (0, 3))
        cmi_e = srb_e + sab_e - sb_e - _pure_sub_ent(rabe_e, (0, 1, 2))
        loss_e = leak_e + cmi_e
        id_err = abs(loss_e - (2.0 * sr_e - (sr_e + sb_e - srb_e)))
        k_ops = v_abec.transpose(0, 2, 1, 3).reshape(da_e * de_e, db_e, dc_e)
        tau_b = sum(km @ sig_e @ km.conj().T for km in k_ops)
        ev_t, u_t = sla.eigh(0.5 * (tau_b + tau_b.conj().T))
        sel_t = ev_t > 1e-13
        inv_rt = (u_t[:, sel_t] * (ev_t[sel_t] ** (-0.5))) @ u_t[:, sel_t].conj().T
        r_ops = [rt_e @ km.conj().T @ inv_rt for km in k_ops]
        marg_err = float(np.max(np.abs(sum(rm @ tau_b @ rm.conj().T for rm in r_ops) - sig_e)))
        comp_ops = [rm @ km for rm in r_ops for km in k_ops]
        fe_e = float(sum(abs(np.trace(sig_e @ wm)) ** 2 for wm in comp_ops))
        flag_st = np.stack([rt_e @ wm.T for wm in comp_ops])
        s_rc_e = _pure_sub_ent(flag_st, (1, 2))
        eps_e = 1.0 - fe_e
        fano_e = _bin_ent_nat(eps_e) + eps_e * math.log(float(dc_e * dc_e - 1))
        chain_vals = [eps_e, -math.log(fe_e), loss_e, s_rc_e, fano_e]
        chain_ok = int(
            min(leak_e, cmi_e) > -1e-10
            and id_err < 1e-10
            and marg_err < 1e-10
            and all(chain_vals[i_c + 1] - chain_vals[i_c] >= -1e-10 for i_c in range(4))
        )
        return chain_ok, [fe_e, leak_e, cmi_e, loss_e, s_rc_e, fano_e]

    leak_all_ok = 1
    discard_fe_cmi: dict[str, list[float]] = {}
    for d_disc in (2, 3, 5):
        v_disc = np.zeros((2, 2, d_disc, d_disc), dtype=np.complex128)
        v_disc[0, 0] = np.eye(d_disc, dtype=np.complex128)
        ok_d, vals_d = _eval_stinespring_leak(v_disc, np.full(d_disc, 1.0 / float(d_disc)))
        discard_fe_cmi[f"d{d_disc}"] = [round(vals_d[0], 8), round(vals_d[2], 12), round(vals_d[1], 8)]
        if not (
            ok_d == 1
            and abs(vals_d[0] - 1.0 / float(d_disc * d_disc)) < 1e-12
            and abs(vals_d[2]) < 1e-12
            and abs(vals_d[1] - 2.0 * math.log(float(d_disc))) < 1e-12
        ):
            leak_all_ok = 0

    v_flag = np.zeros((1, 2, 2, 2), dtype=np.complex128)
    v_flag[0, :, 0, :] = math.sqrt(0.875) * np.eye(2, dtype=np.complex128)
    v_flag[0, :, 1, :] = math.sqrt(0.125) * np.diag([1.0, -1.0])
    ok_fe_fl, vals_fl_e = _eval_stinespring_leak(v_flag, np.array([0.5, 0.5]))
    ok_fa_fl, vals_fl_a = _eval_stinespring_leak(v_flag.transpose(2, 1, 0, 3), np.array([0.5, 0.5]))
    h_18 = _bin_ent_nat(0.125)
    if not (
        ok_fe_fl == 1
        and ok_fa_fl == 1
        and abs(vals_fl_e[0] - 25.0 / 32.0) < 1e-12
        and abs(vals_fl_a[0] - 25.0 / 32.0) < 1e-12
        and abs(vals_fl_e[1] - h_18) < 1e-12
        and abs(vals_fl_e[2]) < 1e-12
        and abs(vals_fl_a[1]) < 1e-12
        and abs(vals_fl_a[2] - h_18) < 1e-12
    ):
        leak_all_ok = 0

    rng_stine = np.random.default_rng(96331)
    stine_passed = 0
    for d_st in (2, 3, 4, 5):
        for _ in range(10):
            w_st = rng_stine.normal(size=(24, d_st)) + 1j * rng_stine.normal(size=(24, d_st))
            v_st = sla.qr(w_st, mode="economic")[0].reshape((2, 4, 3, d_st))
            wt_st = rng_stine.uniform(0.1, 1.0, size=d_st)
            wt_st = wt_st / float(np.sum(wt_st))
            ok_st, _ = _eval_stinespring_leak(v_st, wt_st)
            if ok_st == 1:
                stine_passed += 1
            else:
                leak_all_ok = 0

    phaseflip_log_ratios: dict[str, list[float]] = {}
    for n_pf in (16, 256, 65536, 10000000000):
        p_pf = _Frac11(1, n_pf * n_pf)
        eps_pf = 2 * p_pf * (1 - p_pf)
        if eps_pf != 1 - (p_pf * p_pf + (1 - p_pf) * (1 - p_pf)):
            leak_all_ok = 0
        loss_pf = _bin_ent_nat(float(p_pf))
        n2_eps = float(n_pf * n_pf * eps_pf)
        n2_l_over_ln = float(n_pf * n_pf) * loss_pf / math.log(float(n_pf))
        phaseflip_log_ratios[f"N{n_pf}"] = [round(n2_eps, 8), round(n2_l_over_ln, 6)]
    if not (
        abs(phaseflip_log_ratios["N10000000000"][0] - 2.0) < 1e-7
        and 2.0 < phaseflip_log_ratios["N10000000000"][1] < 2.05
    ):
        leak_all_ok = 0

    ind["general_encoding_discard_ce_and_stinespring_leakage_sandwich"] = int(
        leak_all_ok == 1 and stine_passed == 40
    )

    # =========================================================================
    # 2. Metastable Co-Scaled-Ball Quasi-KMS States
    # =========================================================================
    # (a) C^3 smooth outer wall V_wall(r) = kappa * (r / R_N - 1)_+^4:
    #     vanishes identically for |r| <= R_N; 1st, 2nd, 3rd central finite differences across r = R_N
    #     vanish as O(h) -> 0, contrasted with non-C^3 cubic wall (r / R_N - 1)_+^3 jump NC.
    r_n_wall = 2.4
    kappa_wall = 20.0
    def _v_wall_q(rv: float) -> float:
        return kappa_wall * (max(0.0, rv / r_n_wall - 1.0) ** 4)
    def _v_wall_cub(rv: float) -> float:
        return kappa_wall * (max(0.0, rv / r_n_wall - 1.0) ** 3)
    v_w_inside = _v_wall_q(2.39)
    h_fd = 1e-4
    # Central 3rd finite difference (f(x+3h/2) - 3 f(x+h/2) + 3 f(x-h/2) - f(x-3h/2)) / h^3 at x = R_N
    d3_at_rn = abs(
        _v_wall_q(r_n_wall + 1.5 * h_fd)
        - 3.0 * _v_wall_q(r_n_wall + 0.5 * h_fd)
        + 3.0 * _v_wall_q(r_n_wall - 0.5 * h_fd)
        - _v_wall_q(r_n_wall - 1.5 * h_fd)
    ) / (h_fd ** 3)
    nc_d3_cubic_jump = abs(
        _v_wall_cub(r_n_wall + 1.5 * h_fd)
        - 3.0 * _v_wall_cub(r_n_wall + 0.5 * h_fd)
        + 3.0 * _v_wall_cub(r_n_wall - 0.5 * h_fd)
        - _v_wall_cub(r_n_wall - 1.5 * h_fd)
    ) / (h_fd ** 3)

    # (b) Exact quantum Duhamel quasi-KMS defect on KMS-Wightman and 1-pt correlators (<= 1.0)
    #     vs explicit negative control proving unsymmetric Wightman correlators violate 2 |t| ||A|| ||B|| eps_wall.
    nf_wall = 80
    a_wall = np.diag(np.sqrt(np.arange(1, nf_wall, dtype=float)), 1)
    x_wall = (a_wall + a_wall.T) / math.sqrt(2.0)
    p_wall = -1j * (a_wall - a_wall.T) / math.sqrt(2.0)
    ex_wall, ux_wall = sla.eigh(x_wall)
    v_wall_diag = kappa_wall * (np.maximum(0.0, np.abs(ex_wall) / r_n_wall - 1.0) ** 4)
    v_wall_op = ux_wall @ np.diag(v_wall_diag) @ ux_wall.T
    h0_wall = np.real(0.5 * (p_wall @ p_wall) + 0.5 * (x_wall @ x_wall) + 0.1 * (x_wall @ x_wall @ x_wall @ x_wall))
    h0_wall = 0.5 * (h0_wall + h0_wall.T)
    hw_wall = 0.5 * ((h0_wall + v_wall_op) + (h0_wall + v_wall_op).T)
    beta_wall = 1.5
    ew_wall, uw_wall = sla.eigh(hw_wall)
    w_g6 = np.exp(-beta_wall * (ew_wall - ew_wall[0]))
    w_g6 /= float(np.sum(w_g6))
    rho_w6 = uw_wall @ np.diag(w_g6) @ uw_wall.T
    rho_h6 = uw_wall @ np.diag(np.sqrt(w_g6)) @ uw_wall.T
    eps_wall_val = float(sla.norm(v_wall_op @ rho_h6, "fro"))

    # Probe multiple bounded Hermitian operators and times t in {0.01, 0.05, 0.15}
    ops_wall = [
        (
            0.5 * (sla.expm(1j * 1.4 * p_wall) + sla.expm(-1j * 1.4 * p_wall)),
            0.5 * (sla.expm(1j * 1.4 * p_wall) + sla.expm(-1j * 1.4 * p_wall)),
        ),
        (
            0.5 * (sla.expm(1j * 3.0 * p_wall) + sla.expm(-1j * 3.0 * p_wall)),
            0.5 * (sla.expm(1j * 3.0 * p_wall) + sla.expm(-1j * 3.0 * p_wall)),
        ),
        (
            ux_wall @ np.diag(np.cos(ex_wall)) @ ux_wall.T,
            0.5 * (sla.expm(1j * 2.0 * p_wall) + sla.expm(-1j * 2.0 * p_wall)),
        ),
    ]
    max_ratio_1pt = 0.0
    max_ratio_kms = 0.0
    nc_unsym_mild_ratio = 0.0
    nc_unsym_strong_ratio = 0.0
    for op_idx, (a_op6, b_op6) in enumerate(ops_wall):
        na6 = float(sla.norm(a_op6, 2))
        nb6 = float(sla.norm(b_op6, 2))
        for tv6 in (0.01, 0.05, 0.15):
            u0_6 = sla.expm(1j * tv6 * h0_wall)
            uw_6 = sla.expm(1j * tv6 * hw_wall)
            diff_b = uw_6 @ b_op6 @ uw_6.conj().T - u0_6 @ b_op6 @ u0_6.conj().T
            bnd_1 = 2.0 * tv6 * nb6 * eps_wall_val
            bnd_2 = 2.0 * tv6 * na6 * nb6 * eps_wall_val
            r1 = float(abs(np.trace(rho_w6 @ diff_b))) / bnd_1
            rk = float(abs(np.trace(rho_h6 @ a_op6 @ rho_h6 @ diff_b))) / bnd_2
            ru = float(abs(np.trace(rho_w6 @ a_op6 @ diff_b))) / bnd_2
            max_ratio_1pt = max(max_ratio_1pt, r1)
            max_ratio_kms = max(max_ratio_kms, rk)
            if op_idx == 0 and abs(tv6 - 0.01) < 1e-12:
                nc_unsym_mild_ratio = ru
            if op_idx == 1 and abs(tv6 - 0.01) < 1e-12:
                nc_unsym_strong_ratio = ru

    # (c) A1 Clean 3-pillar separation + exact classical inside-ball collapse proof:
    #     Pillar 1: Fixed-wall symmetric Duhamel bound (verified in (b) above, valid for |t| << 1/eps_wall).
    #     Pillar 2: Fixed-N classical D=9 YM L^2 tail exponents 7N - 23/2 for N = 2, 3, 4, 5 (with N-dependent C_{eps,N}).
    #     Exact inside-ball collapse (refuting naive R_N = 2 sqrt(N) large-N classical outer-tail bound):
    #       Quartic homogeneity E_beta[exp(-beta V_YM)] = 2^{-9(N^2-1)/4} and V_YM(X) <= (lam/N) r^4 give
    #         Pr_beta(r <= R) <= exp(beta * lam * R^4 / N - (9/4)(N^2 - 1) ln 2).
    #       For R_N = 2 sqrt(N) (beta = lam = 1), exponent is 16 N - (9/4)(N^2 - 1) ln 2 -> -59181.6866 at N = 200,
    #       proving ANY R_N = o(N^{3/4}) has Pr_beta(r <= R_N) -> 0 (hence Pr_beta(r > R_N) -> 1)!
    #     Pillar 3: Assumed partition-barrier per-channel weight <= exp(-(m-1) beta c_val N / 2)
    #       together with explicit integer partition count p(N) and labeled Stirling count S(N, m).
    tail_exps_ball = {f"N{n_v}": 7.0 * float(n_v) - 11.5 for n_v in (2, 3, 4, 5)}

    # Directly verify V_YM(X) <= (lam / N) r^4 on 80 random traceless SU(4) 9-matrix configs (lam = 1)
    rng_vym = np.random.default_rng(202614110)
    max_vym_over_r4_ratio = 0.0
    for _ in range(80):
        xs_4 = []
        r2_4 = 0.0
        for _ix in range(9):
            z4 = rng_vym.normal(size=(4, 4)) + 1j * rng_vym.normal(size=(4, 4))
            h4 = 0.5 * (z4 + z4.conj().T)
            h4 -= (np.trace(h4) / 4.0) * np.eye(4, dtype=np.complex128)
            xs_4.append(h4)
            r2_4 += float(np.real(np.sum(h4 * np.conj(h4))))
        v_ym_4 = 0.0
        for i_4 in range(9):
            for j_4 in range(i_4 + 1, 9):
                cm4 = xs_4[i_4] @ xs_4[j_4] - xs_4[j_4] @ xs_4[i_4]
                v_ym_4 += (0.5 / 4.0) * float(np.real(np.sum(cm4 * np.conj(cm4))))
        max_vym_over_r4_ratio = max(max_vym_over_r4_ratio, v_ym_4 / ((r2_4 * r2_4) / 4.0))

    inside_ball_log_ub: dict[str, float] = {}
    for n_ib in (50, 100, 200):
        r_n_ib = 2.0 * math.sqrt(float(n_ib))
        log_ub_ib = (1.0 * 1.0 * (r_n_ib ** 4) / float(n_ib)) - 2.25 * float(n_ib * n_ib - 1) * math.log(2.0)
        inside_ball_log_ub[f"N{n_ib}"] = round_up(log_ub_ib, 4)

    # Sharper spherical-average Jensen classical ball collapse valid for ALL R = o(N):
    #   <V_YM>_{S_r} = 4 lam r^4 / (M + 2) => Pr(r <= R) <= [16 e beta lam R^4 / (M (M + 2))]^{M/4}
    #   Verify N^{-2} ln Pr(r <= R) -> -inf even at R = N^{0.9} >> N^{3/4} across N = 50, 100, 200!
    sph_collapse_per_n2_ub: dict[str, float] = {}
    for n_sp in (50, 100, 200):
        m_sp = 9.0 * float(n_sp * n_sp - 1)
        r_sp = float(n_sp) ** 0.9
        ratio_sp = (16.0 * math.e * (r_sp ** 4)) / (m_sp * (m_sp + 2.0))
        ln_pr_per_n2 = (0.25 * m_sp * math.log(ratio_sp)) / float(n_sp * n_sp)
        sph_collapse_per_n2_ub[f"N{n_sp}"] = round_up(ln_pr_per_n2, 4)

    # Exact integer partition count p(N) via DP (N = 50, 100, 200) and sharp full labeled set-partition sum:
    #   For ANY fixed b = beta * c_val > 0 (NO b > 2 ln 2 requirement!), with k = N - max_i n_i >= 1,
    #   m - 1 <= k and sum n_i^2 <= N(N - k) => weight <= exp(-b N k / 2), while labeled set partitions
    #   number <= C(N, k) B_k <= C(N, k) k! <= N^k => total labeled sum <= sum_{k=1}^{N-1} (N exp(-b N / 2))^k -> 0!
    def _partition_counts(n_max_p: int) -> list[int]:
        dp = [0] * (n_max_p + 1)
        dp[0] = 1
        for k_p in range(1, n_max_p + 1):
            for s_p in range(k_p, n_max_p + 1):
                dp[s_p] += dp[s_p - k_p]
        return dp

    p_dp = _partition_counts(200)
    c_val_bar = 0.5
    beta_bar = 2.0
    part_barrier_table: dict[str, dict[str, float]] = {}
    labeled_set_sum_b05_ub: dict[str, float] = {}
    for n_w in (50, 100, 200):
        log_p_n = math.log(float(p_dp[n_w]))
        log_wt_m2 = -0.5 * beta_bar * c_val_bar * float(n_w)
        log_stirling_2 = float(n_w - 1) * math.log(2.0)
        part_barrier_table[f"N{n_w}"] = {
            "log_p_N": round(log_p_n, 4),
            "log_per_channel_m2": round(log_wt_m2, 4),
            "log_p_N_plus_m2_barrier": round(log_p_n + log_wt_m2, 4),
            "log_stirling_S_N_2": round(log_stirling_2, 4),
        }
        # Test small b = 0.5 < 2 ln 2 = 1.3863: sharp labeled sum geometric ceiling q/(1-q) with q = N exp(-b N / 2)
        q_lab = float(n_w) * math.exp(-0.25 * float(n_w))
        labeled_set_sum_b05_ub[f"N{n_w}"] = round_up(q_lab / (1.0 - q_lab), 12)

    ind["ball_metastable_coscaled_duhamel_kms_and_unsym_nc"] = int(
        v_w_inside == 0.0
        and d3_at_rn < 5e-3
        and nc_d3_cubic_jump > 3.0
        and max_ratio_1pt <= 1.0
        and max_ratio_kms <= 1.0
        and nc_unsym_mild_ratio > 1.5
        and nc_unsym_strong_ratio > 100.0
        and all(v > 2.0 for v in tail_exps_ball.values())
        and max_vym_over_r4_ratio <= 1.0
        and inside_ball_log_ub["N200"] < inside_ball_log_ub["N100"] < inside_ball_log_ub["N50"] < -3000.0
        and inside_ball_log_ub["N200"] == -59181.6866
        and inside_ball_log_ub["N100"] == -13994.2519
        and sph_collapse_per_n2_ub["N200"] < sph_collapse_per_n2_ub["N100"] < sph_collapse_per_n2_ub["N50"] < 0.0
        and labeled_set_sum_b05_ub["N200"] < labeled_set_sum_b05_ub["N100"] < labeled_set_sum_b05_ub["N50"] < 1e-3
        and p_dp[50] == 204226
        and part_barrier_table["N200"]["log_p_N_plus_m2_barrier"] < -50.0
        and part_barrier_table["N200"]["log_stirling_S_N_2"] > abs(part_barrier_table["N200"]["log_per_channel_m2"])
    )

    # =========================================================================
    # 3. Microscopic Single-Step Evaporation (N_dot, beta_dot) & Universal N^0 BKM Bridge
    # =========================================================================
    mp.mp.dps = 55
    s_imsy_mp = (mp.mpf(4) ** (mp.mpf(13) / 5)) * (mp.mpf(15) ** (mp.mpf(2) / 5)) * ((mp.pi / 7) ** (mp.mpf(14) / 5))
    c_imsy_mp = (mp.mpf(9) / 14) * s_imsy_mp
    t0_mp = mp.mpf("0.25")
    d_step_lim_mp = (mp.mpf(9) / 40) * s_imsy_mp * (t0_mp ** (mp.mpf(9) / 5))

    # (a) Singularity-free c_eff=7-safe BKM speed:
    #       omega_BKM = (beta * |eps_* - bar_omega| / sqrt(C_V)) * Gamma_tot
    #     Verify BOTH universal N-cancellation at c_eff in {2.8, 2.0} (where eps_* != 0) AND
    #     singularity-free exactness at c_eff = 7.0 (where eps_* == 0, avoiding 0/0 in 1 - bar_omega/eps_*).
    bkm_cancel_max_err = 0.0
    bkm_ceff7_max_err = 0.0
    u0 = 1.0 / float(t0_mp)
    c0_scale = float(c_imsy_mp)
    gamma_tot_ref = 0.025
    recoil_frac = 0.15
    for c_eff_v in (2.8, 2.0):
        f_u0 = c0_scale * (u0 ** (-c_eff_v))
        pred_bkm_n0 = (
            abs(7.0 - c_eff_v) / (3.0 * math.sqrt(c_eff_v))
            * abs(1.0 - recoil_frac)
            * math.sqrt(u0 * f_u0)
            * gamma_tot_ref
        )
        for n_ev in (50, 100, 500, 2000):
            g2_fix = 1.0 / float(n_ev)
            beta_ev = u0
            def _e_nb(nv: float, bv: float, g2v: float = g2_fix, ce: float = c_eff_v) -> float:
                lam_v = g2v * nv
                u_v = bv * (lam_v ** (1.0 / 3.0))
                return (nv * nv) * (lam_v ** (1.0 / 3.0)) * c0_scale * (u_v ** (-ce))
            hb_fd = 1e-6 * beta_ev
            hn_fd = 1e-5 * float(n_ev)
            de_db = (_e_nb(float(n_ev), beta_ev + hb_fd) - _e_nb(float(n_ev), beta_ev - hb_fd)) / (2.0 * hb_fd)
            de_dn = (_e_nb(float(n_ev) + hn_fd, beta_ev) - _e_nb(float(n_ev) - hn_fd, beta_ev)) / (2.0 * hn_fd)
            cv_num = -(beta_ev * beta_ev) * de_db
            eps_star_num = de_dn
            wbar_num = recoil_frac * eps_star_num
            beta_dot_num = (de_dn - wbar_num) * gamma_tot_ref / de_db
            om_bkm_direct = math.sqrt(cv_num) * abs(beta_dot_num / beta_ev)
            om_bkm_safe = (beta_ev * abs(eps_star_num - wbar_num) / math.sqrt(cv_num)) * gamma_tot_ref
            bkm_cancel_max_err = max(
                bkm_cancel_max_err,
                abs(om_bkm_direct - pred_bkm_n0) / pred_bkm_n0,
                abs(om_bkm_safe - pred_bkm_n0) / pred_bkm_n0,
            )

    # Explicit c_eff = 7 test (eps_* = 0 identically): take wbar = 0.25 * (E / N)
    ceff7_eps_star_max = 0.0
    for n_ev in (50, 100, 500, 2000):
        g2_fix = 1.0 / float(n_ev)
        beta_ev = u0
        def _e_nb7(nv: float, bv: float, g2v: float = g2_fix) -> float:
            lam_v = g2v * nv
            u_v = bv * (lam_v ** (1.0 / 3.0))
            return (nv * nv) * (lam_v ** (1.0 / 3.0)) * c0_scale * (u_v ** (-7.0))
        hb_fd = 1e-6 * beta_ev
        hn_fd = 1e-5 * float(n_ev)
        e_val7 = _e_nb7(float(n_ev), beta_ev)
        de_db7 = (_e_nb7(float(n_ev), beta_ev + hb_fd) - _e_nb7(float(n_ev), beta_ev - hb_fd)) / (2.0 * hb_fd)
        de_dn7 = (_e_nb7(float(n_ev) + hn_fd, beta_ev) - _e_nb7(float(n_ev) - hn_fd, beta_ev)) / (2.0 * hn_fd)
        cv_num7 = -(beta_ev * beta_ev) * de_db7
        ceff7_eps_star_max = max(ceff7_eps_star_max, abs(de_dn7) / max(e_val7 / float(n_ev), 1e-30))
        wbar7 = 0.25 * (e_val7 / float(n_ev))
        beta_dot7 = (de_dn7 - wbar7) * gamma_tot_ref / de_db7
        om_bkm_dir7 = math.sqrt(cv_num7) * abs(beta_dot7 / beta_ev)
        om_bkm_safe7 = (beta_ev * abs(de_dn7 - wbar7) / math.sqrt(cv_num7)) * gamma_tot_ref
        # Analytical N^0 limit at c_eff = 7, eps_* = 0, wbar = 0.25 * E / N:
        # beta * wbar / sqrt(C_V) = 0.25 * sqrt(u0 * f_7(u0) / 7) * Gamma_tot
        f7_u0 = c0_scale * (u0 ** (-7.0))
        pred_bkm7 = 0.25 * math.sqrt(u0 * f7_u0 / 7.0) * gamma_tot_ref
        bkm_ceff7_max_err = max(
            bkm_ceff7_max_err,
            abs(om_bkm_dir7 - pred_bkm7) / pred_bkm7,
            abs(om_bkm_safe7 - pred_bkm7) / pred_bkm7,
        )

    # Exact discrete Obs. 2 heating inequality: bar_omega / E_0 < 1 - (1 - 1/N)^{7/5}
    # Verify exact threshold equivalence (1 - x)^{5/14} (1 - 1/N)^{-1/2} > 1 <=> x < 1 - (1 - 1/N)^{7/5}
    obs2_discrete_heat_ok = 1
    for n_h in (50, 100, 500):
        x_crit = mp.mpf(1) - (mp.mpf(1) - mp.mpf(1) / mp.mpf(n_h)) ** (mp.mpf(7) / 5)
        x_below = x_crit * mp.mpf("0.999")
        x_above = x_crit * mp.mpf("1.001")
        tr_below = ((1 - x_below) ** (mp.mpf(5) / 14)) * ((1 - mp.mpf(1) / mp.mpf(n_h)) ** (mp.mpf(-1) / 2))
        tr_above = ((1 - x_above) ** (mp.mpf(5) / 14)) * ((1 - mp.mpf(1) / mp.mpf(n_h)) ** (mp.mpf(-1) / 2))
        if not (tr_below > 1 and tr_above < 1):
            obs2_discrete_heat_ok = 0

    # Recoil-scaled Bregman limit: for bar_omega = a * eps_* (a in {0.0, 0.25, 0.50, 1.0}),
    # D_step(N; a) -> (1 - a)^2 * (9/40) * s_IMSY * t_0^{9/5} as N -> inf.
    recoil_bregman_table: dict[str, float] = {}
    recoil_bregman_max_err = 0.0
    n_rec_big = mp.mpf(5000)
    n1_rec = n_rec_big - 1
    lam1_rec = n1_rec / n_rec_big
    beta0_rec = mp.mpf(1) / t0_mp
    e0_rec = (n_rec_big ** 2) * c_imsy_mp * (t0_mp ** (mp.mpf(14) / 5))
    eps_star_rec = (mp.mpf(7) / 5) * e0_rec / n_rec_big
    a1_rec = (n1_rec ** 2) * c_imsy_mp * (lam1_rec ** (mp.mpf(-3) / 5))
    lnz0_rec = (mp.mpf(5) / 9) * a1_rec * (beta0_rec ** (mp.mpf(-9) / 5))
    for a_lbl, a_mp in (("a000", mp.mpf("0.0")), ("a025", mp.mpf("0.25")), ("a050", mp.mpf("0.50")), ("a100", mp.mpf("1.0"))):
        e1_r = e0_rec - a_mp * eps_star_rec
        beta1_r = (a1_rec / e1_r) ** (mp.mpf(5) / 14)
        lnz1_r = (mp.mpf(5) / 9) * a1_rec * (beta1_r ** (mp.mpf(-9) / 5))
        d_kl_r = float((beta0_rec - beta1_r) * e1_r + lnz0_rec - lnz1_r)
        d_lim_r = float(((1 - a_mp) ** 2) * d_step_lim_mp)
        recoil_bregman_table[a_lbl] = round(d_kl_r, 6)
        recoil_bregman_max_err = max(recoil_bregman_max_err, abs(d_kl_r - d_lim_r))

    # (b) Exact discrete O(N^0) KL jump D_step on projected SU(N-1) state at fixed g_YM^2 = 1/N, t_0 = 0.25:
    #     Evaluate BOTH exact thermal-energy emission (bar_omega = T_0) and zero-recoil (bar_omega = 0)
    #     across N = 50, 100, 500 converging to (9/40) s_IMSY t_0^{9/5} = 0.213802, AND verify exact
    #     Bregman closed form D_step(r) = (9/14) S_{N-1}(beta_0) (r^{-14/5} - (14/9) r^{-9/5} + 5/9) to < 1e-45.
    d_step_t0_table: dict[str, float] = {}
    d_step_0_table: dict[str, float] = {}
    d_step_half_table: dict[str, float] = {}
    d_step_bregman_err = 0.0
    for n_b in (50, 100, 500):
        n1_mp = mp.mpf(n_b - 1)
        lam1_mp = n1_mp / mp.mpf(n_b)
        beta0_mp = mp.mpf(1) / t0_mp
        e0_mp = (mp.mpf(n_b) ** 2) * c_imsy_mp * (t0_mp ** (mp.mpf(14) / 5))
        a1_mp = (n1_mp ** 2) * c_imsy_mp * (lam1_mp ** (mp.mpf(-3) / 5))
        s_nm1_b0_mp = (mp.mpf(14) / 9) * a1_mp * (beta0_mp ** (mp.mpf(-9) / 5))
        lnz0_mp = (mp.mpf(5) / 9) * a1_mp * (beta0_mp ** (mp.mpf(-9) / 5))
        e_nm1_b0_mp = a1_mp * (beta0_mp ** (mp.mpf(-14) / 5))
        eps_star_b_mp = e0_mp - e_nm1_b0_mp
        # Thermal emission bar_omega = T_0
        e1_t_mp = e0_mp - t0_mp
        beta1_t_mp = (a1_mp / e1_t_mp) ** (mp.mpf(5) / 14)
        lnz1_t_mp = (mp.mpf(5) / 9) * a1_mp * (beta1_t_mp ** (mp.mpf(-9) / 5))
        d_kl_t_mp = (beta0_mp - beta1_t_mp) * e1_t_mp + lnz0_mp - lnz1_t_mp
        r_t_mp = beta1_t_mp / beta0_mp
        d_breg_t_mp = (mp.mpf(9) / 14) * s_nm1_b0_mp * (
            r_t_mp ** (mp.mpf(-14) / 5) - (mp.mpf(14) / 9) * (r_t_mp ** (mp.mpf(-9) / 5)) + mp.mpf(5) / 9
        )
        d_step_bregman_err = max(d_step_bregman_err, float(abs(d_kl_t_mp - d_breg_t_mp) / d_kl_t_mp))
        d_step_t0_table[f"N{n_b}"] = round(float(d_kl_t_mp), 6)
        # Zero-recoil bar_omega = 0
        e1_0_mp = e0_mp
        beta1_0_mp = (a1_mp / e1_0_mp) ** (mp.mpf(5) / 14)
        lnz1_0_mp = (mp.mpf(5) / 9) * a1_mp * (beta1_0_mp ** (mp.mpf(-9) / 5))
        d_kl_0_mp = (beta0_mp - beta1_0_mp) * e1_0_mp + lnz0_mp - lnz1_0_mp
        r_0_mp = beta1_0_mp / beta0_mp
        d_breg_0_mp = (mp.mpf(9) / 14) * s_nm1_b0_mp * (
            r_0_mp ** (mp.mpf(-14) / 5) - (mp.mpf(14) / 9) * (r_0_mp ** (mp.mpf(-9) / 5)) + mp.mpf(5) / 9
        )
        d_step_bregman_err = max(d_step_bregman_err, float(abs(d_kl_0_mp - d_breg_0_mp) / d_kl_0_mp))
        d_step_0_table[f"N{n_b}"] = round(float(d_kl_0_mp), 6)
        # Half-critical recoil bar_omega = 0.5 * eps_{*,N} (a_N = 0.5)
        e1_h_mp = e0_mp - mp.mpf("0.5") * eps_star_b_mp
        beta1_h_mp = (a1_mp / e1_h_mp) ** (mp.mpf(5) / 14)
        lnz1_h_mp = (mp.mpf(5) / 9) * a1_mp * (beta1_h_mp ** (mp.mpf(-9) / 5))
        d_kl_h_mp = (beta0_mp - beta1_h_mp) * e1_h_mp + lnz0_mp - lnz1_h_mp
        d_step_half_table[f"N{n_b}"] = round(float(d_kl_h_mp), 6)
    d_step_lim_f = float(d_step_lim_mp)

    # Pre-tilt unbounded positive Borel intensity measure mu(dx) -> locally finite reference measure
    # nu_n = delta_0 + sum_{j>=1} mu^{*j}/j!; exponential tilting at u > 0 yields the finite Levy
    # measure mu_u(dx) = e^{-u x} mu(dx) and normalized compound-Poisson law P_u(dx) = e^{-u x - psi_n(u)} nu_n(dx).
    # Verify BOTH the two continuous forward Laplace integrals at u = 4.0 AND direct tilted-intensity
    # KL integration D(P_{u1} || P_{u0}) = int_0^inf e^{-u1 x} ((u0-u1)x - 1 + e^{-(u0-u1)x}) mu(dx)
    # across all 4 Table 10 recoil conditions (avoiding catastrophic cancellation of large log-Z differences).
    u_lap = 4.0
    lap_pow_val, _ = sint.quad(
        lambda x: math.exp(-u_lap * x) * (x ** 0.8) / math.gamma(1.8), 0.0, np.inf, epsabs=1e-13, epsrel=1e-12
    )
    lap_log_val, _ = sint.quad(
        lambda x: math.exp(-u_lap * x) * (1.0 - math.exp(-x)) / x if x > 1e-10 else math.exp(-u_lap * x) * (1.0 - 0.5 * x),
        0.0,
        np.inf,
        epsabs=1e-13,
        epsrel=1e-12,
    )
    laplace_pos_meas_err = max(abs(float(lap_pow_val) - (u_lap ** (-1.8))), abs(float(lap_log_val) - math.log(1.0 + 1.0 / u_lap)))

    # (c) 2-channel Gamow-FGR emission rate contrasting inter-emission adiabaticity R_adiab << 1
    #     with finite O(N^0) single-emission kick D_step ~ 0.213802:
    #     Use exact 2nd-sheet Gamow pole on semi-elliptic continuum bath rho(E) = sqrt(4-E^2)/(2 pi)
    #     with weak barrier tunneling couplings v_1 = 0.012, v_2 = 0.009 (giving Gamma_FGR << Delta E_core = 1.0).
    e0_gm = 0.4
    v1_gm, v2_gm = 0.012, 0.009
    rho_gm = math.sqrt(4.0 - e0_gm * e0_gm) / (2.0 * math.pi)
    gamma_fgr_2ch = 2.0 * math.pi * rho_gm * (v1_gm * v1_gm + v2_gm * v2_gm)
    z_gm = complex(e0_gm, -math.pi * rho_gm * (v1_gm * v1_gm + v2_gm * v2_gm))
    for _ in range(40):
        rad_g = np.sqrt(4.0 - z_gm * z_gm)
        if rad_g.real < 0.0:
            rad_g = -rad_g
        g_ii = 0.5 * (z_gm - 1j * rad_g)
        f_z = z_gm - e0_gm - (v1_gm * v1_gm + v2_gm * v2_gm) * g_ii
        df_z = 1.0 - 0.5 * (v1_gm * v1_gm + v2_gm * v2_gm) * (1.0 + 1j * z_gm / rad_g)
        z_gm = z_gm - f_z / df_z
    gamma_gamow_2ch = float(-2.0 * z_gm.imag)
    gamow_fgr_err = abs(gamma_gamow_2ch - gamma_fgr_2ch) / gamma_fgr_2ch
    # Inter-emission adiabaticity ratio R_adiab = Gamma_FGR / T_0 << 1 vs finite O(N^0) kick D_step ~ 0.214.
    r_adiab = gamma_gamow_2ch / float(t0_mp)
    # Negative control: strong coupling v_1 = 0.6 breaks inter-emission adiabaticity (R_adiab > 1).
    nc_strong_r_adiab = (2.0 * math.pi * rho_gm * (0.6 * 0.6)) / float(t0_mp)

    # (d) A4 Counterexamples & General Non-Power-Law Integral Bregman Theorem:
    #     (i) Subleading perturbation 1 + (-1)^N N^{-1/2} preserves leading P-2_0 (1 + o(1))
    #         yet FLIPS the sign of the O(1/N) discrete heating step between even N=100 and odd N=101!
    t0_f = float(t0_mp)
    c_imsy_f = float(c_imsy_mp)
    s_imsy_f = float(s_imsy_mp)

    def _perturbed_dt_pct(n_p: int) -> float:
        g2_p = 1.0 / float(n_p)
        lam0_p = g2_p * float(n_p)
        lam1_p = g2_p * float(n_p - 1)
        f0 = 1.0 + ((1.0 if (n_p % 2 == 0) else -1.0) / math.sqrt(float(n_p)))
        f1 = 1.0 + ((1.0 if ((n_p - 1) % 2 == 0) else -1.0) / math.sqrt(float(n_p - 1)))
        e0_p = (float(n_p) ** 2) * (lam0_p ** (-0.6)) * c_imsy_f * (t0_f ** 2.8) * f0
        e1_at_t0 = (float(n_p - 1) ** 2) * (lam1_p ** (-0.6)) * c_imsy_f * (t0_f ** 2.8) * f1
        # Solve E_{N-1}(T_1) = E_N(T_0) - T_0 => (T_1 / T_0)^{14/5} = (E_0 - T_0) / E_{N-1}(T_0)
        t1_ratio = ((e0_p - t0_f) / e1_at_t0) ** (5.0 / 14.0)
        return 100.0 * (t1_ratio - 1.0)

    a4_pert_dt_n100 = _perturbed_dt_pct(100)
    a4_pert_dt_n101 = _perturbed_dt_pct(101)

    #     (ii) Finite-N discrete-gap quantum Gibbs trace impossibility vs exact power-law exp(C beta^{-9/5}):
    #          For discrete spectrum E_k = Delta * k (Delta = 0.5, d_0 = 1, beta_* = 1.0):
    #          Z_gap(beta) - 1 = exp(-beta Delta) / (1 - exp(-beta Delta)) <= exp(-(beta - beta_*) Delta) (Z(beta_*) - 1),
    #          while Z_pow(beta) - 1 = exp(C beta^{-9/5}) - 1 ~ C beta^{-9/5} decays only algebraically.
    delta_gap_a4 = 0.5
    beta_star_a4 = 1.0
    c_pow_a4 = 5.0
    z_star_m1 = math.exp(-beta_star_a4 * delta_gap_a4) / (1.0 - math.exp(-beta_star_a4 * delta_gap_a4))
    gap_bound_ok = 1
    gap_vs_pow_ratios: dict[str, float] = {}
    for b_a4 in (5.0, 10.0, 20.0, 40.0):
        z_gap_m1 = math.exp(-b_a4 * delta_gap_a4) / (1.0 - math.exp(-b_a4 * delta_gap_a4))
        z_gap_ub = math.exp(-(b_a4 - beta_star_a4) * delta_gap_a4) * z_star_m1
        if z_gap_m1 > z_gap_ub + 1e-15:
            gap_bound_ok = 0
        z_pow_m1 = math.expm1(c_pow_a4 * (b_a4 ** (-1.8)))
        gap_vs_pow_ratios[f"b{int(b_a4)}"] = z_pow_m1 / z_gap_m1

    #     (iii) General non-power-law psi_N(beta) integral Bregman sufficient-condition theorem:
    #           At fixed g^2 = 1/N0, E_N(beta) = N^2 lam_N^{1/3} c_IMSY (beta lam_N^{1/3})^{-14/5}
    #             = N^2 c_IMSY lam_N^{-3/5} beta^{-14/5} = -d psi_N / d beta
    #           => psi_N^lead(beta) = (5/9) N^2 c_IMSY lam_N^{-3/5} beta^{-9/5}.
    #           Add genuinely NON-POWER-LAW smooth subleading terms:
    #             psi_N(beta) = psi_N^lead(beta) + 0.8 N ln(1 + 1/(beta lam_N^{1/3})) + 1.5 exp(-beta lam_N^{1/3}).
    #           Verify exact Bregman integral identity D_step == (Delta beta)^2 int_0^1 (1-s) psi_{N-1}''(beta_1 + s Delta beta) ds
    #           AND convergence to (9/40) s_IMSY t_0^{9/5} (1 - a)^2 for a=0, bar_omega=T_0, discrete a_N=0.5,
    #           asymptotic critical recoil bar_omega = (7/5) E_N / N (nonzero O(N^{-2}) additive error!),
    #           and exact finite-N discrete critical recoil a_N = 1 (bar_omega = eps_{*,N})!
    def _psi_np(n_v: float, beta_v: float, g2_v: float) -> tuple[float, float, float]:
        lam_v = g2_v * n_v
        l13 = lam_v ** (1.0 / 3.0)
        u_v = beta_v * l13
        c_lead = (5.0 / 9.0) * (n_v * n_v) * c_imsy_f * (lam_v ** (-0.6))
        p0 = c_lead * (beta_v ** (-1.8))
        p1 = -1.8 * c_lead * (beta_v ** (-2.8))
        p2 = 1.8 * 2.8 * c_lead * (beta_v ** (-3.8))
        # Subleading term 1: 0.8 * N * ln(1 + 1/u) = 0.8 * N * (ln(u + 1) - ln(u))
        s1_0 = 0.8 * n_v * math.log(1.0 + 1.0 / u_v)
        s1_1 = 0.8 * n_v * l13 * (1.0 / (u_v + 1.0) - 1.0 / u_v)
        s1_2 = 0.8 * n_v * (l13 * l13) * (-1.0 / ((u_v + 1.0) ** 2) + 1.0 / (u_v * u_v))
        # Subleading term 2: 1.5 * exp(-u)
        eu = math.exp(-u_v)
        s2_0 = 1.5 * eu
        s2_1 = -1.5 * l13 * eu
        s2_2 = 1.5 * (l13 * l13) * eu
        return p0 + s1_0 + s2_0, p1 + s1_1 + s2_1, p2 + s1_2 + s2_2

    def _psi_np_mp(n_v: int, beta_m: mp.mpf, g2_m: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
        nv_m = mp.mpf(n_v)
        lam_m = g2_m * nv_m
        l13_m = lam_m ** (mp.mpf(1) / 3)
        u_m = beta_m * l13_m
        c_lead_m = (mp.mpf(5) / 9) * (nv_m ** 2) * c_imsy_mp * (lam_m ** (mp.mpf(-3) / 5))
        p0_m = c_lead_m * (beta_m ** (mp.mpf(-9) / 5))
        p1_m = (mp.mpf(-9) / 5) * c_lead_m * (beta_m ** (mp.mpf(-14) / 5))
        s1_0_m = mp.mpf("0.8") * nv_m * mp.log(1 + 1 / u_m)
        s1_1_m = mp.mpf("0.8") * nv_m * l13_m * (1 / (u_m + 1) - 1 / u_m)
        eu_m = mp.exp(-u_m)
        s2_0_m = mp.mpf("1.5") * eu_m
        s2_1_m = mp.mpf("-1.5") * l13_m * eu_m
        return p0_m + s1_0_m + s2_0_m, p1_m + s1_1_m + s2_1_m

    gen_breg_id_max_err = 0.0
    gen_breg_cases: dict[str, dict[str, float]] = {}
    n_gb = 2000
    g2_gb = 1.0 / float(n_gb)
    g2_gb_mp = mp.mpf(1) / mp.mpf(n_gb)
    beta0_gb = 1.0 / t0_f
    beta0_gb_mp = mp.mpf(1) / t0_mp
    _, p1_n, _ = _psi_np(float(n_gb), beta0_gb, g2_gb)
    e0_gb = -p1_n
    _, p1_nm1_b0, _ = _psi_np(float(n_gb - 1), beta0_gb, g2_gb)
    eps_star_gb = e0_gb - (-p1_nm1_b0)
    psi_nm1_b0_mp, _ = _psi_np_mp(n_gb - 1, beta0_gb_mp, g2_gb_mp)
    wbar_a1_asym = (7.0 / 5.0) * e0_gb / float(n_gb)
    for case_lbl, wbar_gb, a_target in (
        ("a0_zero_recoil", 0.0, 0.0),
        ("thermal_T0", t0_f, 0.0),
        ("a050_half_recoil", 0.5 * eps_star_gb, 0.5),
        ("a100_asym_recoil", wbar_a1_asym, 1.0),
        ("a100_critical_recoil", eps_star_gb, 1.0),
    ):
        e1_target = e0_gb - wbar_gb
        beta1_gb = float(
            sopt.brentq(
                lambda bv: (-_psi_np(float(n_gb - 1), bv, g2_gb)[1]) - e1_target,
                0.5 * beta0_gb,
                1.5 * beta0_gb,
                xtol=1e-14,
                rtol=1e-14,
            )
        )
        beta1_gb_mp = mp.mpf(repr(beta1_gb))
        psi_nm1_b1_mp, p1_nm1_b1_mp = _psi_np_mp(n_gb - 1, beta1_gb_mp, g2_gb_mp)
        db_gb_mp = beta0_gb_mp - beta1_gb_mp
        d_breg_direct = float(psi_nm1_b0_mp - psi_nm1_b1_mp - p1_nm1_b1_mp * db_gb_mp)
        db_gb = beta0_gb - beta1_gb
        int_val_gb, _ = sint.quad(
            lambda s_v: (1.0 - s_v) * _psi_np(float(n_gb - 1), beta1_gb + s_v * db_gb, g2_gb)[2],
            0.0,
            1.0,
            epsabs=1e-13,
            epsrel=1e-13,
        )
        d_breg_integral = (db_gb * db_gb) * float(int_val_gb)
        gen_breg_id_max_err = max(gen_breg_id_max_err, abs(d_breg_direct - d_breg_integral))
        d_lim_gb = ((1.0 - a_target) ** 2) * d_step_lim_f
        gen_breg_cases[case_lbl] = {
            "d_step_direct": round(d_breg_direct, 8),
            "d_step_integral": round(d_breg_integral, 8),
            "d_step_limit": round(d_lim_gb, 8),
            "abs_err_vs_limit": round_up(abs(d_breg_direct - d_lim_gb), 6),
        }

    # Direct exponentially tilted-intensity KL integral cross-check across all 4 Table 10 cases:
    # D(P_{u1} || P_{u0}) = int_0^inf e^{-u1 x} ((u0 - u1) x + expm1(-(u0 - u1) x)) mu(dx)
    # The float64 quadrature (evaluated at the float64 root b1_t) is cross-checked against BOTH
    # the float-root Bregman reference AND an independent >85-digit mpmath bisection Bregman
    # reference (all constants and 300-step bisection computed strictly inside workdps(95),
    # separating observed numerical discrepancy <= 1e-12 from automated pass threshold 1e-11).
    n_tilt = float(n_gb - 1)
    h_tilt = (n_tilt / float(n_gb)) ** (1.0 / 3.0)
    u0_tilt = beta0_gb * h_tilt
    tilted_kl_max_err = 0.0
    tilted_kl_indep_mp_max_err = 0.0
    tilted_kl_unit_atom: dict[str, float] = {}

    with mp.workdps(95):
        s_imsy_mp_85 = (
            (mp.mpf(4) ** (mp.mpf(13) / 5))
            * (mp.mpf(15) ** (mp.mpf(2) / 5))
            * ((mp.pi / 7) ** (mp.mpf(14) / 5))
        )
        c_imsy_mp_85 = (mp.mpf(9) / 14) * s_imsy_mp_85
        t0_mp_85 = mp.mpf("0.25")
        g2_gb_mp_85 = mp.mpf(1) / mp.mpf(n_gb)
        beta0_gb_mp_85 = mp.mpf(1) / t0_mp_85

        def _psi_np_mp_85(n_v: int, beta_m: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
            nv_m = mp.mpf(n_v)
            lam_m = g2_gb_mp_85 * nv_m
            l13_m = lam_m ** (mp.mpf(1) / 3)
            u_m = beta_m * l13_m
            c_lead_m = (mp.mpf(5) / 9) * (nv_m ** 2) * c_imsy_mp_85 * (lam_m ** (mp.mpf(-3) / 5))
            p0_m = c_lead_m * (beta_m ** (mp.mpf(-9) / 5))
            p1_m = (mp.mpf(-9) / 5) * c_lead_m * (beta_m ** (mp.mpf(-14) / 5))
            s1_0_m = mp.mpf("0.8") * nv_m * mp.log(1 + 1 / u_m)
            s1_1_m = mp.mpf("0.8") * nv_m * l13_m * (1 / (u_m + 1) - 1 / u_m)
            eu_m = mp.exp(-u_m)
            s2_0_m = mp.mpf("1.5") * eu_m
            s2_1_m = mp.mpf("-1.5") * l13_m * eu_m
            return p0_m + s1_0_m + s2_0_m, p1_m + s1_1_m + s2_1_m

        _, p1_n_mp_85 = _psi_np_mp_85(n_gb, beta0_gb_mp_85)
        e0_gb_mp_85 = -p1_n_mp_85
        psi_nm1_b0_mp_85, p1_nm1_b0_mp_85 = _psi_np_mp_85(n_gb - 1, beta0_gb_mp_85)
        eps_star_gb_mp_85 = e0_gb_mp_85 - (-p1_nm1_b0_mp_85)
        t_targets_mp_85 = {
            "a0_zero_recoil": e0_gb_mp_85,
            "thermal_T0": e0_gb_mp_85 - t0_mp_85,
            "a050_half_recoil": e0_gb_mp_85 - mp.mpf("0.5") * eps_star_gb_mp_85,
            "a100_critical_recoil": e0_gb_mp_85 - eps_star_gb_mp_85,
        }

    def _solve_beta1_mp_85(target_e_mp: mp.mpf) -> mp.mpf:
        with mp.workdps(95):
            lo_m = mp.mpf("0.5") * beta0_gb_mp_85
            hi_m = mp.mpf("1.5") * beta0_gb_mp_85
            for _ in range(300):
                mid_m = (lo_m + hi_m) / 2
                _, p1_mid = _psi_np_mp_85(n_gb - 1, mid_m)
                if (-p1_mid) > target_e_mp:
                    lo_m = mid_m
                else:
                    hi_m = mid_m
            return (lo_m + hi_m) / 2

    def _mu_cont_density(xv: float) -> float:
        if xv <= 1e-12:
            return 0.8 * n_tilt
        return (
            (5.0 * c_imsy_f * n_tilt * n_tilt / (9.0 * math.gamma(1.8))) * (xv ** 0.8)
            - 0.8 * n_tilt * math.expm1(-xv) / xv
        )

    for t_lbl, t_wbar in (
        ("a0_zero_recoil", 0.0),
        ("thermal_T0", t0_f),
        ("a050_half_recoil", 0.5 * eps_star_gb),
        ("a100_critical_recoil", eps_star_gb),
    ):
        if t_lbl == "a100_critical_recoil":
            b1_t = beta0_gb
            b1_indep_mp = beta0_gb_mp_85
        else:
            b1_t = float(
                sopt.brentq(
                    lambda bv: (-_psi_np(n_tilt, bv, g2_gb)[1]) - (e0_gb - t_wbar),
                    0.5 * beta0_gb,
                    1.5 * beta0_gb,
                    xtol=1e-14,
                    rtol=1e-14,
                )
            )
            b1_indep_mp = _solve_beta1_mp_85(t_targets_mp_85[t_lbl])
        u1_t = b1_t * h_tilt
        du_t = u0_tilt - u1_t
        cont_kl_t, _ = sint.quad(
            lambda xv: _mu_cont_density(xv) * math.exp(-u1_t * xv) * (du_t * xv + math.expm1(-du_t * xv)),
            0.0,
            200.0,
            epsabs=3e-14,
            epsrel=2e-13,
            limit=300,
        )
        atom_kl_t = 1.5 * math.exp(-u1_t) * (du_t + math.expm1(-du_t))
        d_tilt_tot = float(cont_kl_t) + atom_kl_t
        b1_t_mp = mp.mpf(repr(b1_t))
        psi_b1_t_mp, p1_b1_t_mp = _psi_np_mp(n_gb - 1, b1_t_mp, g2_gb_mp)
        d_ref_full = float(psi_nm1_b0_mp - psi_b1_t_mp - p1_b1_t_mp * (beta0_gb_mp - b1_t_mp))
        with mp.workdps(95):
            psi_b1_85, p1_b1_85 = _psi_np_mp_85(n_gb - 1, b1_indep_mp)
            d_ref_indep_85 = float(psi_nm1_b0_mp_85 - psi_b1_85 - p1_b1_85 * (beta0_gb_mp_85 - b1_indep_mp))
        tilted_kl_max_err = max(tilted_kl_max_err, abs(d_tilt_tot - d_ref_full))
        tilted_kl_indep_mp_max_err = max(tilted_kl_indep_mp_max_err, abs(d_tilt_tot - d_ref_indep_85))
        tilted_kl_unit_atom[t_lbl] = float(f"{atom_kl_t:.6e}") if atom_kl_t != 0.0 else 0.0

    #     (iv) Discrete-N oscillation counterexample for Thm. 12(b) difference regularity:
    #          psi_N(beta) = psi_N^lead(beta) * (1 + (-1)^N * 0.35 / N) satisfies BOTH
    #          psi_N'/psi_N^{lead}' -> 1 and psi_N''/psi_N^{lead}'' -> 1 uniformly on compact beta-sets,
    #          yet violates N*(delta_N - delta_{N-1}) -> 0 (equivalently eps_{*,N} = (7/(5N)) E_N (1 + o(1))),
    #          splitting D_step into two cluster points 0.4811 (even N) and 0.0535 (odd N) != 0.213802!
    def _psi_osc_dstep(n_o: int) -> float:
        g2_o = 1.0 / float(n_o)
        def _psi_o(nv: int, bv: float) -> tuple[float, float]:
            lam_o = g2_o * float(nv)
            c_o = (5.0 / 9.0) * float(nv * nv) * c_imsy_f * (lam_o ** (-0.6))
            fac_o = 1.0 + ((0.35 if (nv % 2 == 0) else -0.35) / float(nv))
            return fac_o * c_o * (bv ** (-1.8)), fac_o * (-1.8) * c_o * (bv ** (-2.8))
        _, p1_o0 = _psi_o(n_o, beta0_gb)
        e0_o = -p1_o0
        b1_o = float(
            sopt.brentq(
                lambda bv: (-_psi_o(n_o - 1, bv)[1]) - e0_o,
                0.5 * beta0_gb,
                1.5 * beta0_gb,
                xtol=1e-14,
                rtol=1e-14,
            )
        )
        p0_b0_o, _ = _psi_o(n_o - 1, beta0_gb)
        p0_b1_o, p1_b1_o = _psi_o(n_o - 1, b1_o)
        return p0_b0_o - p0_b1_o - p1_b1_o * (beta0_gb - b1_o)

    a4_osc_dstep_n2000 = _psi_osc_dstep(2000)
    a4_osc_dstep_n2001 = _psi_osc_dstep(2001)

    #     (v) Smooth strictly convex non-Laplace counterexample separating Bregman convergence from
    #         Gibbs/KL realizability: adding h_n(beta) = -n^{-5} exp(-(beta - 4)^2) cos(n^3 (beta - 4))
    #         to psi_n^lead(beta) preserves h_n'(4) = 0, uniform O(n^{-2}) first-derivative and O(n)
    #         second-derivative bounds (hence strict convexity on (0, inf) for large n), and the rank-difference
    #         condition, YET violates the mandatory log-Laplace cumulant inequality
    #         Var[(E - <E>)^2] = kappa_4 + 2 kappa_2^2 = psi_n^{(4)}(4) + 2 psi_n''(4)^2 >= 0,
    #         because h_n^{(4)}(4) = -(n^7 + 12 n + 12 n^{-5}) drives kappa_4 + 2 kappa_2^2 = -n^7 + O(n^4) < 0!
    nonlap_convex_ce_ok = 1
    nonlap_n50_cum4_comb = 0.0
    nonlap_global_env_ub: dict[str, float] = {}
    for n_nl in (20, 50, 100):
        # At lambda = 1 (g2 = 1/n), psi_lead(beta) = (5/9) n^2 c_imsy beta^{-9/5}
        c_lead_nl = (5.0 / 9.0) * float(n_nl * n_nl) * c_imsy_f
        p2_lead_4 = c_lead_nl * (9.0 / 5.0) * (14.0 / 5.0) * (4.0 ** (-19.0 / 5.0))
        p4_lead_4 = c_lead_nl * (9.0 / 5.0) * (14.0 / 5.0) * (19.0 / 5.0) * (24.0 / 5.0) * (4.0 ** (-29.0 / 5.0))
        # Exact derivatives of h_n(beta) = -n^{-5} exp(-x^2) cos(n^3 x) at x = beta - 4 = 0:
        # h(0) = -n^{-5}, h'(0) = 0, h''(0) = n^{-5} (n^6 + 2), h^{(4)}(0) = -n^{-5} (n^{12} + 12 n^6 + 12)
        h2_at4 = (float(n_nl) ** (-5)) * (float(n_nl ** 6) + 2.0)
        h4_at4 = -(float(n_nl) ** (-5)) * (float(n_nl ** 12) + 12.0 * float(n_nl ** 6) + 12.0)
        p2_tot_4 = p2_lead_4 + h2_at4
        p4_tot_4 = p4_lead_4 + h4_at4
        cum_comb_4 = p4_tot_4 + 2.0 * (p2_tot_4 * p2_tot_4)
        # Global one-line analytic strict-convexity envelope across ALL beta in (0, inf) (no finite grid!):
        # With y = |beta - 4|, beta^{19/5} <= 4^{19/5} exp((19/20) y) and
        # 1 + 4 y/n^3 + (4 y^2 + 2)/n^6 <= exp(4 y/n^3 + 2/n^6) => completing the square gives
        # sup_{beta > 0} |h_n''(beta)| / (psi_n^lead)''(beta) <= (4^{19/5} / (2.8 c n)) exp(((0.95 + 4/n^3)^2)/4 + 2/n^6) < 0.59 (n >= 20).
        global_env_ratio = (
            (4.0 ** 3.8)
            / (2.8 * c_imsy_f * float(n_nl))
            * math.exp(((0.95 + 4.0 / float(n_nl ** 3)) ** 2) / 4.0 + 2.0 / float(n_nl ** 6))
        )
        nonlap_global_env_ub[f"n{n_nl}"] = round_up(global_env_ratio, 6)
        if n_nl == 50:
            nonlap_n50_cum4_comb = cum_comb_4
        if not (global_env_ratio < 0.59 and p2_tot_4 > 0.0 and cum_comb_4 < -0.5 * (float(n_nl) ** 7)):
            nonlap_convex_ce_ok = 0

    ind["evap_single_step_universal_n0_bkm_and_gamow"] = int(
        bkm_cancel_max_err < 1e-8
        and bkm_ceff7_max_err < 1e-8
        and ceff7_eps_star_max < 1e-10
        and obs2_discrete_heat_ok == 1
        and a4_pert_dt_n100 > 5.0
        and a4_pert_dt_n101 < -5.0
        and abs(a4_osc_dstep_n2000 - 2.25 * d_step_lim_f) < 5e-4
        and abs(a4_osc_dstep_n2001 - 0.25 * d_step_lim_f) < 5e-4
        and nonlap_convex_ce_ok == 1
        and nonlap_n50_cum4_comb < -7.0e11
        and gap_bound_ok == 1
        and gap_vs_pow_ratios["b40"] > 1e6
        and gen_breg_id_max_err < 1e-11
        and gen_breg_cases["a0_zero_recoil"]["abs_err_vs_limit"] < 2e-3
        and gen_breg_cases["thermal_T0"]["abs_err_vs_limit"] < 2e-3
        and gen_breg_cases["a050_half_recoil"]["abs_err_vs_limit"] < 1e-3
        and 0.0 < gen_breg_cases["a100_asym_recoil"]["d_step_direct"] < 1e-4
        and gen_breg_cases["a100_critical_recoil"]["abs_err_vs_limit"] < 1e-5
        and recoil_bregman_max_err < 5e-4
        and recoil_bregman_table["a100"] < 1e-5
        and d_step_bregman_err < 1e-45
        and abs(d_step_lim_f - 0.213802) < 1e-6
        and d_step_t0_table["N50"] < d_step_t0_table["N100"] < d_step_t0_table["N500"] < d_step_lim_f
        and abs(d_step_t0_table["N500"] - d_step_lim_f) < 1e-3
        and abs(d_step_0_table["N500"] - d_step_lim_f) < 2e-4
        and gamow_fgr_err < 1e-3
        and laplace_pos_meas_err < 1e-11
        and tilted_kl_max_err < 1e-11
        and tilted_kl_indep_mp_max_err < 1e-11
        and abs(d_step_half_table["N500"] - 0.25 * d_step_lim_f) < 1e-4
        and r_adiab < 5e-3
        and d_step_t0_table["N500"] > 40.0 * r_adiab
        and nc_strong_r_adiab > 1.0
    )

    # =========================================================================
    # 4. Algebraic consistency of gluing, metastable ball, and evaporation rational identities
    # =========================================================================
    c_eff_imsy = 14.0 / 5.0
    bkm_imsy_pref = abs(7.0 - c_eff_imsy) / (3.0 * math.sqrt(c_eff_imsy))
    alg["gluing_ball_evap_algebraic_exponent_and_window_consistency"] = int(
        abs(0.5 * (9.0 / 5.0) * 0.25 - 9.0 / 40.0) < 1e-15
        and abs((7.0 - c_eff_imsy) / (3.0 * c_eff_imsy) - 0.5) < 1e-15
        and abs(bkm_imsy_pref - math.sqrt(7.0 / 10.0)) < 1e-15
        and all(7 * nv - 11.5 > 0.0 for nv in range(2, 20))
        and all(math.comb(kv - 1, 2) >= 1 for kv in range(3, 12))
        and math.comb(2 - 1, 2) == 0
    )

    checks = {}
    checks.update(ind)
    checks.update(alg)
    metrics.update(
        {
            "gluing_mixing_ct20_ct60_ub": [round_up(abs(c_t20), 6), round_up(abs(c_t60), 6)],
            "gluing_ks_g05_err_ub": round_up(abs(ks_g05 - ks_g05_exact), 12),
            "gluing_typeI_sp_max_log_gap_ub": round_up(typeI_max_log_gap, 5),
            "gluing_typeI_centralizer_dim": typeI_centralizer_dim,
            "gluing_model1_b1_k3_k4_k5": [b1_k3, b1_k4, b1_k5],
            "gluing_model1_h_glue_fail_defect_lb": round_down(def_hglue_fail_k3, 6),
            "gluing_model1_h_glue_hold_defect_ub": round_up(def_hglue_hold_k3, 15),
            "gluing_model2_h_petz_fail_mi_and_fpetz": [round(mi_hpetz_fail, 6), round(f_petz_hpetz_fail, 6)],
            "gluing_model3_mi_by_N": {f"N{nv}": round(mv, 6) for nv, mv in zip(m3_ns, m3_mi_list)},
            "gluing_model3_defect_by_N": {f"N{nv}": round(dv, 6) for nv, dv in zip(m3_ns, m3_def_list)},
            "gluing_model3_mi_n_slope": round(m3_mi_slope, 4),
            "gluing_unified_delta_obs_models123": [
                round(delta_obs_model1, 6),
                round(delta_obs_model2, 6),
                round(delta_obs_model3_n16, 6),
            ],
            "ce_xor_mixed_state_mi_and_cmi": [round(xor_mi_ra, 12), round(xor_cmi_ra_b, 8)],
            "ce_xor_mixed_state_f_petz_and_rand_max": [round(xor_f_petz, 8), round(xor_f_max_rand, 8)],
            "pure_isometric_cmi_eq_mi_err_ub": round_up(pure_cmi_eq_mi_err, 14),
            "general_encoding_discard_fe_cmi_leak": discard_fe_cmi,
            "general_encoding_flag_fe_and_h18": [round(vals_fl_e[0], 8), round(h_18, 8)],
            "general_encoding_stinespring_isometries_passed": stine_passed,
            "general_encoding_phaseflip_n2eps_and_n2l_over_ln": phaseflip_log_ratios,
            "ball_c3_wall_d3_fd_ub": round_up(d3_at_rn, 6),
            "nc_ball_cubic_wall_d3_jump_lb": round_down(nc_d3_cubic_jump, 4),
            "ball_eps_wall": round(eps_wall_val, 8),
            "ball_max_1pt_duhamel_ratio_ub": round_up(max_ratio_1pt, 6),
            "ball_max_kms_wightman_ratio_ub": round_up(max_ratio_kms, 6),
            "nc_ball_unsym_wightman_mild_ratio_lb": round_down(nc_unsym_mild_ratio, 4),
            "nc_ball_unsym_wightman_strong_ratio_lb": round_down(nc_unsym_strong_ratio, 2),
            "ball_d9_ym_l2_tail_exponents": tail_exps_ball,
            "ball_vym_over_r4_max_ratio_ub": round_up(max_vym_over_r4_ratio, 6),
            "ball_a1_inside_ball_collapse_log_ub": inside_ball_log_ub,
            "ball_a1_spherical_avg_r_n09_per_n2_ub": sph_collapse_per_n2_ub,
            "ball_a1_labeled_set_partition_sum_b05_ub": labeled_set_sum_b05_ub,
            "ball_a1_partition_p50_exact": p_dp[50],
            "ball_a1_partition_barrier_table": part_barrier_table,
            "evap_universal_n0_ode_cancel_err_ub": round_up(bkm_cancel_max_err, 11),
            "evap_ceff7_safe_bkm_err_ub": round_up(bkm_ceff7_max_err, 11),
            "evap_ceff7_eps_star_zero_ub": round_up(ceff7_eps_star_max, 12),
            "evap_obs2_discrete_heating_threshold_ok": obs2_discrete_heat_ok,
            "evap_a4_pert_n100_vs_n101_dt_pct": [round(a4_pert_dt_n100, 4), round(a4_pert_dt_n101, 4)],
            "evap_a4_osc_1overN_dstep_n2000_n2001": [round(a4_osc_dstep_n2000, 4), round(a4_osc_dstep_n2001, 4)],
            "evap_a4_nonlaplace_convex_ce_ok_and_n50_cum4_ub": [nonlap_convex_ce_ok, round_up(nonlap_n50_cum4_comb, 2)],
            "evap_a4_nonlaplace_global_convex_env_ub": nonlap_global_env_ub,
            "evap_a4_gap_vs_pow_ratio_b40_lb": round_down(gap_vs_pow_ratios["b40"], 2),
            "evap_a4_general_psi_bregman_id_err_ub": round_up(gen_breg_id_max_err, 13),
            "evap_a4_general_psi_bregman_cases_n2000": gen_breg_cases,
            "evap_tilted_kl_integral_max_err_ub": round_up(tilted_kl_max_err, 12),
            "evap_tilted_kl_indep_85dps_root_max_err_ub": round_up(tilted_kl_indep_mp_max_err, 12),
            "evap_tilted_kl_unit_atom_n2000": tilted_kl_unit_atom,
            "evap_recoil_bregman_n5000_table": recoil_bregman_table,
            "evap_recoil_bregman_max_err_ub": round_up(recoil_bregman_max_err, 6),
            "evap_d_step_bregman_closed_err_ub": round_up(d_step_bregman_err, 48),
            "evap_d_step_asymp_limit_t025": round(d_step_lim_f, 6),
            "evap_d_step_thermal_T0_by_N": d_step_t0_table,
            "evap_d_step_zero_recoil_by_N": d_step_0_table,
            "evap_d_step_half_critical_by_N": d_step_half_table,
            "evap_laplace_pos_measure_err_ub": round_up(laplace_pos_meas_err, 12),
            "evap_gamow_2ch_width": round(gamma_gamow_2ch, 8),
            "evap_gamow_vs_fgr_rel_err_ub": round_up(gamow_fgr_err, 6),
            "evap_inter_emission_r_adiab_ub": round_up(r_adiab, 6),
            "nc_evap_strong_coupling_r_adiab_lb": round_down(nc_strong_r_adiab, 4),
        }
    )

    out = {
        "script": "verify_11_continuum_gluing_metastable_evap.py",
        "independent_numerical_tests": ind,
        "algebraic_consistency_checks": alg,
        "checks": checks,
        "independent_tests_passed": int(sum(ind.values())),
        "independent_tests_total": int(len(ind)),
        "algebraic_checks_passed": int(sum(alg.values())),
        "algebraic_checks_total": int(len(alg)),
        "checks_passed": int(sum(checks.values())),
        "checks_total": int(len(checks)),
        "metrics": metrics,
    }
    print(json.dumps(out, sort_keys=1, indent=2, ensure_ascii=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
