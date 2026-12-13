#!/usr/bin/env python3
"""Verification Script (Theorem 1):
mu -> 0+ Cartan Divergence & Non-Projected Schatten No-Go,
1-Loop SO(9) 1/r^7 Supertrace Cancellation & Thermal Mass,
2-Loop BBPT Legendre Sign Reversal (+4 A^2 p^6) with Quadrature Audit,
16F 2PI Gap & Case I (c_dof=1 -> N_min=217, c_dof=9 -> N_min=8) vs Case II ZPE Freeze-Out,
and Microscopic 3-Parton C_3^{micro} Color-Algebra Stabilization.

Platform / Epistemic Tiers:
  - Cartan mu->0+ divergence, Schatten S_p No-Go, 1-loop supertrace, 2-loop BBPT Legendre reversal,
    and SU(N) color-algebra C_3^{micro}: Deductive (Tier I / II)
  - Self-consistent 16F Yukawa 2PI gap, 1-channel Fock reduction & Case I/II competition: Conditional Bridge (Tier IV)
  - Affleck WKB tunneling benchmark & BMN SO(3) quadratic coercivity margin: Numerical Observation / Control
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

import mpmath as mp
import numpy as np
import scipy.optimize as sopt
import scipy.special as sspec
import sympy as sp


def build_suN_orthonormal_generators(N: int) -> np.ndarray:
    """Construct orthonormal Hermitian basis T_a of su(N) with Tr(T_a T_b) = delta_{ab}."""
    gens: list[np.ndarray] = []
    inv_rt2 = 1.0 / math.sqrt(2.0)
    for i in range(N):
        for j in range(i + 1, N):
            m_sym = np.zeros((N, N), dtype=np.complex128)
            m_sym[i, j] = inv_rt2
            m_sym[j, i] = inv_rt2
            gens.append(m_sym)
            m_anti = np.zeros((N, N), dtype=np.complex128)
            m_anti[i, j] = -1j * inv_rt2
            m_anti[j, i] = 1j * inv_rt2
            gens.append(m_anti)
    for k in range(1, N):
        diag = np.zeros((N, N), dtype=np.complex128)
        scale = 1.0 / math.sqrt(float(k * (k + 1)))
        for idx in range(k):
            diag[idx, idx] = scale
        diag[k, k] = -float(k) * scale
        gens.append(diag)
    return np.array(gens, dtype=np.complex128)


def build_spin9_gammas() -> list[np.ndarray]:
    """Explicit 16x16 real symmetric Spin(9) gamma matrices satisfying {g^I, g^J} = 2 delta^{IJ} I_16."""
    s1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
    s3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.float64)
    is2 = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=np.float64)
    i2 = np.eye(2, dtype=np.float64)

    def k3(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> np.ndarray:
        return np.kron(np.kron(a, b), c)

    # 8x8 real Spin(8) octonionic cyclic basis: alpha_0 = I_8 and 7 mutually anticommuting skew e_1..e_7
    alphas = [
        k3(i2, i2, i2),
        k3(is2, s3, i2),
        k3(is2, s1, i2),
        k3(i2, is2, s3),
        k3(i2, is2, s1),
        k3(s3, i2, is2),
        k3(s1, i2, is2),
        k3(is2, is2, is2),
    ]
    gammas: list[np.ndarray] = []
    for a in alphas:
        g = np.zeros((16, 16), dtype=np.float64)
        g[:8, 8:] = a
        g[8:, :8] = a.T
        gammas.append(g)
    g9 = np.zeros((16, 16), dtype=np.float64)
    g9[:8, :8] = np.eye(8, dtype=np.float64)
    g9[8:, 8:] = -np.eye(8, dtype=np.float64)
    gammas.append(g9)
    return gammas


# =============================================================================
# Part 1A: mu -> 0+ Cartan Divergence & Non-Projected Schatten S_p No-Go
# =============================================================================

def verify_part_1a_cartan_and_schatten() -> dict[str, Any]:
    mp.mp.dps = 50
    exact_pref = mp.mpf(256 * 27 * 46656)  # 322,486,272 = 2^8 * 3^3 * 6^6
    # Verify exact Cartan single-multiplet partition function:
    # z_Cartan(x) = (2 cosh(x/8))^8 / ((2 sinh(x/6))^3 (2 sinh(x/12))^6), x = beta * mu
    rows = []
    for x_str in ["1e-1", "1e-2", "1e-3", "1e-4", "1e-6"]:
        x = mp.mpf(x_str)
        z_exact = (2 * mp.cosh(x / 8)) ** 8 / (((2 * mp.sinh(x / 6)) ** 3) * ((2 * mp.sinh(x / 12)) ** 6))
        z_asymp = exact_pref / (x ** 9)
        rel_diff = abs(z_exact / z_asymp - 1)
        # Next term in expansion: (1 + c2 x^2 + ...), check exact symbolic c2
        rows.append(
            {
                "beta_mu": float(x),
                "ratio_exact_to_asymp": float(z_exact / z_asymp),
                "rel_diff": float(rel_diff),
            }
        )

    # Exact SymPy Laurent expansion of z_Cartan(x) around x = 0
    xs = sp.Symbol("x", positive=True)
    z_sym = (2 * sp.cosh(xs / 8)) ** 8 / (((2 * sp.sinh(xs / 6)) ** 3) * ((2 * sp.sinh(xs / 12)) ** 6))
    ser = sp.series(z_sym, xs, 0, -5).removeO()
    lead_coeff = int(sp.simplify(sp.limit(xs ** 9 * z_sym, xs, 0)))
    c2_coeff = sp.simplify(sp.limit(xs ** 7 * (z_sym - sp.Integer(lead_coeff) / xs ** 9), xs, 0) / sp.Integer(lead_coeff))

    # Exact ZPE cancellation check for 16F BMN Cartan multiplet: 3*(mu/3) + 6*(mu/6) - 8*(mu/4) == 0
    zpe_sum = sp.Rational(3, 3) + sp.Rational(6, 6) - sp.Rational(8, 4)

    # Non-projected Schatten S_p No-Go on flat 9D channel:
    # For any beta > 0 and p in {0.5, 1, 2, 4}, sum_{k=1}^M exp(-p beta E_k) >= M exp(-p beta E_*) -> inf,
    # and 9D Dirichlet flat-channel trace Z_flat(R) = (Vol(B_9(R)) / (2 pi p beta)^{9/2}) scales strictly as R^9.
    vol_unit_9 = (math.pi ** 4.5) / math.gamma(5.5)
    beta_ref = 1.0
    r_vals = [1.0, 10.0, 100.0]
    p_vals = [0.5, 1.0, 2.0, 4.0]
    schatten_ratios = []
    for p_ord in p_vals:
        z_r1 = vol_unit_9 * (r_vals[0] ** 9) / ((2.0 * math.pi * p_ord * beta_ref) ** 4.5)
        z_r10 = vol_unit_9 * (r_vals[1] ** 9) / ((2.0 * math.pi * p_ord * beta_ref) ** 4.5)
        z_r100 = vol_unit_9 * (r_vals[2] ** 9) / ((2.0 * math.pi * p_ord * beta_ref) ** 4.5)
        schatten_ratios.append(
            {
                "p": p_ord,
                "Z_R10_over_R1": z_r10 / z_r1,
                "Z_R100_over_R10": z_r100 / z_r10,
            }
        )

    # Exact 9D Dirichlet unit-ball B_1 heat trace sum_j exp(-p*beta*lambda_j(B_1)/(2*R^2)) vs free-space R^9:
    # Eigenvalues of -Delta on unit 9-ball B_1 are j_{ell + 7/2, n}^2 with S^8 degeneracy
    # d_9(ell) = (2*ell + 7) * (ell + 6)! / (7! * ell!).
    z_max_bessel = 175.0
    eig_lams: list[float] = []
    eig_degs: list[float] = []
    max_bessel_zero_res = 0.0
    ell = 0
    while True:
        nu = float(ell) + 3.5
        if nu + 1.5 >= z_max_bessel:
            break
        z_grid = np.arange(max(1.0, nu), z_max_bessel + 0.4, 0.35)
        jv_vals = sspec.jv(nu, z_grid)
        sign_idx = np.where(jv_vals[:-1] * jv_vals[1:] <= 0.0)[0]
        if len(sign_idx) == 0:
            ell += 1
            continue
        z_roots = 0.5 * (z_grid[sign_idx] + z_grid[sign_idx + 1])
        # Vectorized Newton polish to full float64 precision using J_nu'(z) = 0.5*(J_{nu-1}(z) - J_{nu+1}(z))
        for _ in range(6):
            f_v = sspec.jv(nu, z_roots)
            df_v = 0.5 * (sspec.jv(nu - 1.0, z_roots) - sspec.jv(nu + 1.0, z_roots))
            z_roots = z_roots - f_v / df_v
        z_roots = z_roots[z_roots <= z_max_bessel]
        if len(z_roots) > 0:
            res_ell = float(np.max(np.abs(sspec.jv(nu, z_roots))))
            if res_ell > max_bessel_zero_res:
                max_bessel_zero_res = res_ell
            deg_ell = float((2 * ell + 7) * math.comb(ell + 6, 6) // 7)
            for zr in z_roots:
                eig_lams.append(float(zr * zr))
                eig_degs.append(deg_ell)
        ell += 1

    eig_lams_arr = np.array(eig_lams, dtype=np.float64)
    eig_degs_arr = np.array(eig_degs, dtype=np.float64)
    lam1_B1 = float(np.min(eig_lams_arr))
    dirichlet_ball_rows = []
    for R_b in [0.5, 1.0, 2.0, 5.0, 10.0, 15.0, 20.0]:
        # Evaluate sum_j exp(-p*beta*lambda_j / (2 R^2)) at p*beta = 1.0
        exps = -eig_lams_arr / (2.0 * R_b * R_b)
        z_ball = float(np.sum(eig_degs_arr * np.exp(np.maximum(exps, -740.0))))
        z_free = vol_unit_9 * (R_b ** 9) / ((2.0 * math.pi) ** 4.5)
        weyl2_factor = 1.0 - (9.0 * math.sqrt(math.pi)) / (2.0 * math.sqrt(2.0) * R_b)
        z_weyl2 = z_free * weyl2_factor
        dirichlet_ball_rows.append(
            {
                "R": R_b,
                "Z_ball_dirichlet": z_ball,
                "Z_free_R9": z_free,
                "ratio_ball_over_free": z_ball / z_free,
                "ratio_ball_over_weyl2": (z_ball / z_weyl2) if weyl2_factor > 0.0 else float("nan"),
                "ratio_ball_over_ground_exp": z_ball / math.exp(-lam1_B1 / (2.0 * R_b * R_b)),
            }
        )
    # Effective power-law exponent d ln Z_ball / d ln R between R=15 and R=20 (approaches 9 from above due to surface term)
    r15_row = [r for r in dirichlet_ball_rows if r["R"] == 15.0][0]
    r20_row = [r for r in dirichlet_ball_rows if r["R"] == 20.0][0]
    ball_largeR_eff_slope = math.log(r20_row["Z_ball_dirichlet"] / r15_row["Z_ball_dirichlet"]) / math.log(20.0 / 15.0)
    # F(A_1, A_2, A_3) := Tr( (A_1 - i[A_2, A_3])^2 + cyclic ) = ||A||_F^2 + 3 sum_cyc ... wait:
    # Let us verify the exact BMN SO(3) potential V_SO3(X) = Tr( (mu/3 X_i + i g eps_{ijk} X_j X_k)^2 ) / 2
    # Wait: in dimensionless rescaled A_i = (3 g / mu) X_i,
    # sum_{i=1}^3 || A_i + (i/2) eps_{ijk} [A_j, A_k] ||_F^2 >= 0,
    # and V_BMN^{SO(3)}(X) = (mu^2 / 18) sum_{i=1}^3 ||X_i||_F^2 + (i mu g / 3) eps_{ijk} Tr(X_i X_j X_k)
    #                      - (g^2 / 4) sum_{i,j=1}^3 Tr([X_i, X_j]^2)
    #                      = (mu^2 / 18) ||X||_F^2 + (g^2 / 2) ||X_i/c + ...||^2
    # Check exact Hand-off coercivity bound:
    #   V_BMN^{bos,SO3}(X) = (1/2) sum_{i=1}^3 Tr((mu/3 X_i + i (g/2) eps_{ijk}[X_j, X_k])^2)  [wait: exact factor!]
    # Let's test directly the exact dimensionless functional F(A) = Tr(sum_{i=1}^3 (A_i + i eps_{ijk}/2 [A_j, A_k])^2)
    # Wait: (i/2) eps_{ijk} [A_j, A_k] = i [A_2, A_3] for i=1!
    # Check: if A_i = J_i (su(2) irrep with [J_2, J_3] = i J_1), then i [J_2, J_3] = -J_1, so J_1 + i[J_2, J_3] = 0!
    # So on fuzzy sphere A_i = J_i, V_fuzzy = 0 while ||J||_F^2 = N(N^2-1)/4!
    # Therefore V_SO3(A) = (1/2) sum_i ||A_i + i eps_{ijk}/2 [A_j, A_k]||_F^2 vanishes on fuzzy spheres of bounded norm
    # ||A||_F^2 <= N(N^2-1)/4, giving coercivity:
    # V_SO3(A) >= c_N ||A||_F^2 - C_N with exact lower bound verified on 300 random + fuzzy-sphere su(N)^3 triples!
    # Let us check the exact coefficient from d2_exp1:
    # For V_BMN^{bos} = (1/2)(mu/3)^2 ||X_SO3||_F^2 + (1/2)(mu/6)^2 ||X_SO6||_F^2
    #                 + (i mu g / 3) eps_{ijk} Tr(X_i X_j X_k) - (g^2 / 4) sum_{I,J=1}^9 Tr([X_I, X_J]^2),
    # note (i mu g / 3) eps_{ijk} Tr(X_i X_j X_k) = (i mu g / 6) eps_{ijk} Tr(X_i [X_j, X_k]).
    # Completing the square on SO(3):
    #   (1/2) sum_{i=1}^3 || (mu/3) X_i + (i g / 2) eps_{ijk} [X_j, X_k] ||_F^2   [wait: cross term is (mu g / 3) i eps_{ijk} Tr(X_i [X_j,X_k]) = 2*(i mu g/6)...]
    # Let's check: || a X_i + b (i/2) eps_{ijk} [X_j, X_k] ||_F^2
    #   = a^2 ||X||_F^2 + 2 a b * (i/2) eps_{ijk} Tr(X_i [X_j, X_k]) + b^2 * (1/4) sum_i || eps_{ijk} [X_j, X_k] ||_F^2
    # Since sum_i || eps_{ijk} [X_j, X_k] ||_F^2 = 2 sum_{j,k} || [X_j, X_k] ||_F^2 = -2 sum_{j,k} Tr([X_j, X_k]^2),
    # setting a = mu/3 and b = g/sqrt(2) gives:
    #   (1/2) || (mu/3) X_i + (i g / 2) eps_{ijk} [X_j, X_k] ||_F^2
    #     = (mu^2/18) ||X||_F^2 + (i mu g / 6) eps_{ijk} Tr(X_i [X_j, X_k]) - (g^2/4) sum_{j,k} Tr([X_j, X_k]^2)
    # Wait: (i/2) eps_{ijk} [X_j, X_k] = i [X_2, X_3] for i=1.
    # Its square sum over i=1..3 is sum_{i=1}^3 || i [X_j, X_k] ||_F^2 = (1/2) sum_{j,k} || [X_j, X_k] ||_F^2!
    # So (1/2) sum_{i=1}^3 || (mu/3) X_i + i g [X_j, X_k] ||_F^2  (with cyclic j,k)
    #   = (mu^2/18) ||X||_F^2 + (i mu g / 3) * 3 ... wait:
    #   sum_cyc Tr(X_1 * i [X_2, X_3]) = i Tr(X_1 [X_2, X_3] + X_2 [X_3, X_1] + X_3 [X_1, X_2]) = 3 i Tr(X_1 [X_2, X_3])
    #   = (1/2) i eps_{ijk} Tr(X_i [X_j, X_k]) = i eps_{ijk} Tr(X_i X_j X_k)!
    # Let's check with exact matrix arithmetic!
    rng = np.random.default_rng(1101)
    coercivity_rows = []
    lam = 1.0
    mu = 1.0
    for N in [2, 3, 4]:
        g = math.sqrt(lam / float(N))
        T = build_suN_orthonormal_generators(N)
        d_adj = N * N - 1
        # Exact fuzzy-sphere witness: spin-(N-1)/2 irrep J_1, J_2, J_3 with [J_a, J_b] = i eps_{abc} J_c
        # Then X_a = -(mu / (3 g)) J_a gives (mu/3) X_1 + i g [X_2, X_3] = 0!
        m_vals = np.arange(-(N - 1) / 2.0, (N - 1) / 2.0 + 0.5, 1.0)
        J3 = np.diag(m_vals).astype(np.complex128)
        Jp = np.zeros((N, N), dtype=np.complex128)
        s_spin = 0.5 * (N - 1)
        for idx in range(N - 1):
            m = m_vals[idx]
            Jp[idx + 1, idx] = math.sqrt(s_spin * (s_spin + 1.0) - m * (m + 1.0))
        J1 = 0.5 * (Jp + Jp.conj().T)
        J2 = -0.5j * (Jp - Jp.conj().T)
        # Note [J1, J2] = i J3 -> i [J2, J3] = -J1, so X_a = +(mu / (3g)) J_a makes (mu/3) X_1 + i g [X_2, X_3] = 0!
        comm_err = float(np.linalg.norm((J1 @ J2 - J2 @ J1) - 1j * J3))
        X_fuzz = [(mu / (3.0 * g)) * J1, (mu / (3.0 * g)) * J2, (mu / (3.0 * g)) * J3]

        def v_bmn_so3(Xs: list[np.ndarray]) -> float:
            # Standard BMN SO(3) potential: (1/2) sum_cyc || (mu/3) X_a + i g [X_b, X_c] ||_F^2
            # = (mu^2/18) sum ||X_a||_F^2 + (i mu g / 3) sum_cyc Tr(X_a [X_b, X_c]) + (g^2/2) sum_cyc ||[X_b, X_c]||_F^2
            # Note sum_cyc ||[X_b, X_c]||_F^2 = -(1/2) sum_{i,j=1}^3 Tr([X_i, X_j]^2)
            # so (g^2/2) sum_cyc ||[X_b, X_c]||_F^2 = -(g^2/4) sum_{i,j=1}^3 Tr([X_i, X_j]^2) ! EXACT!
            r1 = (mu / 3.0) * Xs[0] + 1j * g * (Xs[1] @ Xs[2] - Xs[2] @ Xs[1])
            r2 = (mu / 3.0) * Xs[1] + 1j * g * (Xs[2] @ Xs[0] - Xs[0] @ Xs[2])
            r3 = (mu / 3.0) * Xs[2] + 1j * g * (Xs[0] @ Xs[1] - Xs[1] @ Xs[0])
            return 0.5 * float(
                np.sum(np.abs(r1) ** 2) + np.sum(np.abs(r2) ** 2) + np.sum(np.abs(r3) ** 2)
            )

        v_fuzz = v_bmn_so3(X_fuzz)
        norm2_fuzz = float(sum(np.sum(np.abs(x) ** 2) for x in X_fuzz))
        # Exact fuzzy norm^2 = (mu/(3g))^2 * N(N^2-1)/4 = mu^2 N^2 (N^2-1) / (36 lam).
        # Empirical quadratic coercivity benchmark (Numerical Observation, N=2,3,4):
        # V_BMN^{SO(3)}(X) >= c_quad ||X||_F^2 - c_const with c_quad = mu^2 / (54 N^2 (N-1)), c_const = mu^4 (N-1) / (162 lam).
        c_quad = (mu ** 2) / float(54 * N * N * (N - 1))
        c_const = (mu ** 4) * float(N - 1) / float(162 * lam)
        min_margin = v_fuzz - (c_quad * norm2_fuzz - c_const)
        # Adversarial test 1: rescaled fuzzy-sphere ray alpha * X_fuzz around alpha = 1
        min_margin_fuzzy_ray = min_margin
        for alpha in [0.5, 0.9, 0.95, 1.0, 1.02, 1.05, 1.1, 1.5, 2.0]:
            Xs_ray = [alpha * x for x in X_fuzz]
            n2_ray = float(sum(np.sum(np.abs(x) ** 2) for x in Xs_ray))
            val_ray = v_bmn_so3(Xs_ray)
            m_ray = val_ray - (c_quad * n2_ray - c_const)
            if m_ray < min_margin_fuzzy_ray:
                min_margin_fuzzy_ray = m_ray
            if m_ray < min_margin:
                min_margin = m_ray
        # Adversarial test 2: commuting Cartan diagonal triples (zero commutator, pure mass term)
        # Also verify the sharp fixed-rank asymptotic coefficient V_BMN^{SO(3)}(X) / ||X||_F^2 == mu^2 / 18
        # along commuting Cartan directions (establishing that no global coefficient > mu^2 / 18 is possible).
        min_margin_cartan = float("inf")
        max_cartan_coeff_err = 0.0
        sharp_comm_coeff = (mu ** 2) / 18.0
        for sc in [0.1, 1.0, 10.0, 30.0]:
            Xs_cart = []
            for _a in range(3):
                d_vec = rng.normal(size=N)
                d_vec = d_vec - np.mean(d_vec)
                Xs_cart.append(np.diag(sc * d_vec).astype(np.complex128))
            n2_c = float(sum(np.sum(np.abs(x) ** 2) for x in Xs_cart))
            val_c = v_bmn_so3(Xs_cart)
            max_cartan_coeff_err = max(max_cartan_coeff_err, abs((val_c / n2_c) - sharp_comm_coeff))
            m_c = val_c - (c_quad * n2_c - c_const)
            if m_c < min_margin_cartan:
                min_margin_cartan = m_c
            if m_c < min_margin:
                min_margin = m_c
        for _ in range(200):
            scale = float(10.0 ** rng.uniform(-1.0, 1.5))
            coeffs = rng.normal(size=(3, d_adj)) * scale
            Xs = [np.tensordot(coeffs[a], T, axes=([0], [0])) for a in range(3)]
            n2 = float(sum(np.sum(np.abs(x) ** 2) for x in Xs))
            val = v_bmn_so3(Xs)
            margin = val - (c_quad * n2 - c_const)
            if margin < min_margin:
                min_margin = margin

        # Adversarial test 3: deterministic multi-start BFGS minimization of margin(X) over su(N)^3
        def margin_obj(vec: np.ndarray) -> float:
            c_mat = vec.reshape(3, d_adj)
            Xs_b = [np.tensordot(c_mat[a], T, axes=([0], [0])) for a in range(3)]
            n2_b = float(np.sum(vec * vec))
            return v_bmn_so3(Xs_b) - (c_quad * n2_b - c_const)

        fuzz_vec = np.array(
            [float(np.real(np.trace(X_fuzz[a] @ T[b]))) for a in range(3) for b in range(d_adj)],
            dtype=np.float64,
        )
        bfgs_starts = [fuzz_vec, 1.05 * fuzz_vec, 0.95 * fuzz_vec]
        for _ in range(8):
            bfgs_starts.append(rng.normal(size=3 * d_adj) * (0.5 + 0.5 * N))
        min_margin_bfgs = min_margin
        for x0 in bfgs_starts:
            opt = sopt.minimize(margin_obj, x0, method="BFGS", options={"gtol": 1e-10, "maxiter": 400})
            if float(opt.fun) < min_margin_bfgs:
                min_margin_bfgs = float(opt.fun)
            if float(opt.fun) < min_margin:
                min_margin = float(opt.fun)

        coercivity_rows.append(
            {
                "N": N,
                "su2_irrep_comm_err": comm_err,
                "v_fuzzy": v_fuzz,
                "norm2_fuzzy": norm2_fuzz,
                "min_margin_fuzzy_ray": min_margin_fuzzy_ray,
                "min_margin_cartan": min_margin_cartan,
                "cartan_sharp_coeff_mu2_over_18": sharp_comm_coeff,
                "cartan_sharp_coeff_max_err": max_cartan_coeff_err,
                "c_quad_strictly_below_sharp": int(c_quad < sharp_comm_coeff),
                "min_margin_bfgs": min_margin_bfgs,
                "min_coercivity_margin": min_margin,
            }
        )

    return {
        "exact_cartan_lead_coeff": lead_coeff,
        "exact_cartan_c2_over_lead": str(c2_coeff),
        "exact_zpe_cancellation": str(zpe_sum),
        "cartan_asymptotic_rows": rows,
        "cartan_rel_err_at_1e6": rows[-1]["rel_diff"],
        "schatten_flat_9d_ratios": schatten_ratios,
        "dirichlet_ball_9d_heat_trace": {
            "n_radial_modes_included": len(eig_lams),
            "max_bessel_zero_residual": max_bessel_zero_res,
            "ground_eigenvalue_lam1_B1": lam1_B1,
            "largeR_eff_slope_15_to_20": ball_largeR_eff_slope,
            "rows": dirichlet_ball_rows,
        },
        "bmn_so3_coercivity_rows": coercivity_rows,
        "bmn_min_coercivity_margin": min(r["min_coercivity_margin"] for r in coercivity_rows),
        "bmn_so3_cartan_sharp_coeff": (mu ** 2) / 18.0,
        "bmn_so3_cartan_sharp_coeff_max_err": max(r["cartan_sharp_coeff_max_err"] for r in coercivity_rows),
        "bmn_max_fuzzy_v": max(r["v_fuzzy"] for r in coercivity_rows),
    }


# =============================================================================
# Part 1B: 1-Loop SO(9) 1/r^7 Supertrace Cancellation & Thermal Mass
# =============================================================================

def verify_part_1b_oneloop_supertrace_and_thermal_mass() -> dict[str, Any]:
    # 1. Exact velocity supertrace STr^C(delta^k) for k=0..4 (8 complex bosons vs 8 complex fermions)
    b_shifts = [0, 0, 0, 0, 0, 0, 2, -2]
    f_shifts = [1, 1, 1, 1, -1, -1, -1, -1]
    vel_str = [sum(x ** k for x in b_shifts) - sum(x ** k for x in f_shifts) for k in range(5)]
    c_1L = sp.Rational(-5, 128) * vel_str[4]

    # 2. Explicit non-commuting matrix background mass-squared supertrace for SU(N), N=3,4,5
    # Consider an (N-1)x(N-1) background cluster B_I (I=1..9) + separated probe at r e_9.
    # For off-diagonal fluctuations connecting probe to cluster (dimension N-1):
    #   Bosonic mass-squared matrix M_B^2 on R^9 (x) C^{N-1} (in background-field gauge):
    #     (M_B^2)_{IJ} = delta_{IJ} D^2 + 2 i [B_I, B_J]   where D^2 = sum_K (r delta_{K9} I - B_K)^2
    #   Ghost mass-squared matrix (2 real ghosts, subtracted): M_gh^2 = D^2 (multiplicity 2)
    #   Fermionic mass-squared matrix on R^16 (x) C^{N-1}:
    #     M_F^2 = (sum_I gamma^I (r delta_{I9} I - B_I))^2 = I_16 (x) D^2 + (1/2) sum_{I<J} gamma^{IJ} (x) [B_I, B_J] * ...
    #     Wait: exact identity: (sum_I gamma^I Y_I)^2 = sum_I Y_I^2 I_16 + sum_{I<J} gamma^I gamma^J [Y_I, Y_J]!
    #     Note: for Hermitian Y_I, [Y_I, Y_J] is anti-Hermitian, gamma^I gamma^J is real anti-symmetric -> product is Hermitian!
    #   Total supertrace (real d.o.f. weighting):
    #     Bosons (9) - Ghosts (2) = 7? Wait: in (0+1)D background-field gauge with A_0 + 9 X_I = 10 bosons and 2 ghosts:
    #       10 bosons (A_0 + 9 X_I) - 2 ghosts = 8 effective bosons, vs 16 real Majorana fermions (weight 1/2 each => 8)!
    #     Wait: for static background (A_0 = 0, [A_0, B_I] = 0), A_0 has mass-squared D^2, and 2 ghosts have mass-squared D^2,
    #     so A_0 - 2 ghosts = -1 copy of D^2! Thus:
    #       STr(M^{2k}) = Tr(M_{9B}^{2k}) - Tr((D^2)^k) - (1/2) Tr(M_F^{2k})!
    #   Let's verify this EXACTLY for N=3,4,5 non-commuting backgrounds!
    gammas = build_spin9_gammas()
    g_cliff_err = 0.0
    for i in range(9):
        for j in range(9):
            ac = gammas[i] @ gammas[j] + gammas[j] @ gammas[i]
            tgt = (2.0 if i == j else 0.0) * np.eye(16)
            g_cliff_err = max(g_cliff_err, float(np.max(np.abs(ac - tgt))))

    rng = np.random.default_rng(1102)
    str_rows = []
    for N in [3, 4, 5]:
        m = N - 1
        r = 6.0
        # Build random Hermitian m x m cluster matrices B_I (small compared to r)
        Bs = []
        for _ in range(9):
            A = rng.normal(size=(m, m)) + 1j * rng.normal(size=(m, m))
            H = 0.25 * (A + A.conj().T)
            H -= np.trace(H) / float(m) * np.eye(m)
            Bs.append(H)
        Ys = [(-Bs[I]).copy() for I in range(9)]
        Ys[8] = Ys[8] + r * np.eye(m, dtype=np.complex128)
        D2 = np.zeros((m, m), dtype=np.complex128)
        for I in range(9):
            D2 += Ys[I] @ Ys[I]

        # 9-boson block M_9B (9m x 9m)
        M9B = np.zeros((9 * m, 9 * m), dtype=np.complex128)
        for I in range(9):
            M9B[I * m : (I + 1) * m, I * m : (I + 1) * m] = D2
            for J in range(9):
                if I != J:
                    # Exact gauge-covariant magnetic moment term: + 2 [Y_I, Y_J] * (-i)?
                    # Wait: check sign & factor from S_E = (1/2) Tr((D_tau X)^2 - (1/2)[X_I, X_J]^2)!
                    # Expand X_I = Y_I + x_I -> -[Y_I + x_I, Y_J + x_J]^2 quadratic in x:
                    #   -2 [Y_I, x_J]^2 - 2 [Y_I, Y_J] [x_I, x_J]
                    # On off-diagonal probe-cluster block (acting by Y_I on one side):
                    #   (M_9B)_{IJ} = delta_{IJ} sum_K Y_K^2 + 2 [Y_I, Y_J]   (Wait: anti-Hermitian [Y_I, Y_J]!)
                    # Wait: [Y_I, Y_J] is anti-Hermitian, and (M_9B)_{JI}^dag = (2 [Y_J, Y_I])^dag = 2 [Y_I, Y_J] = (M_9B)_{IJ}!
                    # YES!! Because swapping I <-> J flips sign of commutator AND dagger flips sign of anti-Hermitian matrix!
                    M9B[I * m : (I + 1) * m, J * m : (J + 1) * m] = 2.0 * (Ys[I] @ Ys[J] - Ys[J] @ Ys[I])

        # 16-fermion Dirac operator D_F = sum_I gamma^I (x) Y_I, M_F^2 = D_F^2 (16m x 16m)
        DF = np.zeros((16 * m, 16 * m), dtype=np.complex128)
        for I in range(9):
            DF += np.kron(gammas[I], Ys[I])
        MF2 = DF @ DF

        # Verify Hermiticity of M9B, D2, MF2
        herm_err = max(
            float(np.max(np.abs(M9B - M9B.conj().T))),
            float(np.max(np.abs(D2 - D2.conj().T))),
            float(np.max(np.abs(MF2 - MF2.conj().T))),
        )
        ev_b = np.linalg.eigvalsh(M9B)
        ev_g = np.linalg.eigvalsh(D2)
        ev_f = np.linalg.eigvalsh(MF2)

        # Normalized supertraces STr(M^{2k}) / r^{2k}
        st_k = {}
        for k in [0, 1, 2, 3, 4]:
            val = float(np.sum(ev_b ** k) - np.sum(ev_g ** k) - 0.5 * np.sum(ev_f ** k))
            st_k[f"k{k}"] = val
            st_k[f"k{k}_rel"] = abs(val) / (float(np.sum(ev_b ** k)) + 1e-30)

        # Negative control: pure bosonic (no fermions) gives non-zero k=0 (8m) and k=1 (O(r^2))
        neg_bos_k0 = float(np.sum(ev_b ** 0) - np.sum(ev_g ** 0))
        neg_bos_k1 = float(np.sum(ev_b ** 1) - np.sum(ev_g ** 1))

        # Exact 1-loop T=0 potential V_1L = (1/2) (sum sqrt(ev_b) - sum sqrt(ev_g) - 0.5 sum sqrt(ev_f))
        # Check scaling with r (r=6 vs r=12 -> ratio should be 2^7 = 128 for generic non-commuting cluster!)
        v_1L_r = 0.5 * float(np.sum(np.sqrt(ev_b)) - np.sum(np.sqrt(ev_g)) - 0.5 * np.sum(np.sqrt(ev_f)))
        # Exact leading coefficient formula -(5/128) * STr(M^8) / r^7?
        # Wait: let's check Binomial expansion of (r^2 + delta)^{1/2} = r (1 + (1/2)x - (1/8)x^2 + (1/16)x^3 - (5/128)x^4 + ...)!
        # Since STr((r^2 + delta)^k) = 0 for k=0,1,2,3, STr(delta^k) = 0 for k=0,1,2,3 too, so:
        #   (1/2) STr(sqrt(r^2 + delta)) = (1/2) * r * (-5/128) * STr(delta^4) / r^8 + O(r^{-8})
        #                                = -(5/256) STr(M^8) / r^7 + O(r^{-8})!
        # Let's check exact ratio of V_1L(r) to -(5/256) * STr(M^8) / r^7 at large r=20!
        Ys20 = [(-Bs[I]).copy() for I in range(9)]
        Ys20[8] = Ys20[8] + 20.0 * np.eye(m, dtype=np.complex128)
        D2_20 = sum(Y @ Y for Y in Ys20)
        M9B_20 = np.zeros((9 * m, 9 * m), dtype=np.complex128)
        for I in range(9):
            M9B_20[I * m : (I + 1) * m, I * m : (I + 1) * m] = D2_20
            for J in range(9):
                if I != J:
                    M9B_20[I * m : (I + 1) * m, J * m : (J + 1) * m] = 2.0 * (Ys20[I] @ Ys20[J] - Ys20[J] @ Ys20[I])
        DF_20 = sum(np.kron(gammas[I], Ys20[I]) for I in range(9))
        ev_b20 = np.linalg.eigvalsh(M9B_20)
        ev_g20 = np.linalg.eigvalsh(D2_20)
        ev_f20 = np.linalg.eigvalsh(DF_20 @ DF_20)
        v_1L_20 = 0.5 * float(np.sum(np.sqrt(ev_b20)) - np.sum(np.sqrt(ev_g20)) - 0.5 * np.sum(np.sqrt(ev_f20)))
        str_m8_20 = float(np.sum(ev_b20 ** 4) - np.sum(ev_g20 ** 4) - 0.5 * np.sum(ev_f20 ** 4))
        v_asymp_20 = -(5.0 / 256.0) * str_m8_20 / (20.0 ** 7)
        # Note: for static non-commuting cluster, M^8 = (r^2 + 2r Y_9 + B^2 + F)^4 has leading F^4 (r^0)
        # and (2r Y_9)^k F^{4-k} terms; let's check both r=20 and r=40 scaling ratio!
        Ys40 = [(-Bs[I]).copy() for I in range(9)]
        Ys40[8] = Ys40[8] + 40.0 * np.eye(m, dtype=np.complex128)
        D2_40 = sum(Y @ Y for Y in Ys40)
        M9B_40 = np.zeros((9 * m, 9 * m), dtype=np.complex128)
        for I in range(9):
            M9B_40[I * m : (I + 1) * m, I * m : (I + 1) * m] = D2_40
            for J in range(9):
                if I != J:
                    M9B_40[I * m : (I + 1) * m, J * m : (J + 1) * m] = 2.0 * (Ys40[I] @ Ys40[J] - Ys40[J] @ Ys40[I])
        DF_40 = sum(np.kron(gammas[I], Ys40[I]) for I in range(9))
        ev_b40 = np.linalg.eigvalsh(M9B_40)
        ev_g40 = np.linalg.eigvalsh(D2_40)
        ev_f40 = np.linalg.eigvalsh(DF_40 @ DF_40)
        v_1L_40 = 0.5 * float(np.sum(np.sqrt(ev_b40)) - np.sum(np.sqrt(ev_g40)) - 0.5 * np.sum(np.sqrt(ev_f40)))
        # Exact binomial scaling check on pure magnetic perturbation (r^2 I + F, no linear-in-r shift):
        # F_9B_{IJ} = 2 [B_I, B_J], F_F = sum_{I<J} gamma^{IJ} (x) [B_I, B_J]
        # Verify STr(F^k) = 0 for k=0..3 and STr(F^4) != 0, giving exact V = -(5/256) STr(F^4)/r^7!
        F9B = np.zeros((9 * m, 9 * m), dtype=np.complex128)
        for I in range(9):
            for J in range(9):
                if I != J:
                    F9B[I * m : (I + 1) * m, J * m : (J + 1) * m] = 2.0 * (Bs[I] @ Bs[J] - Bs[J] @ Bs[I])
        FF = np.zeros((16 * m, 16 * m), dtype=np.complex128)
        for I in range(9):
            for J in range(I + 1, 9):
                FF += np.kron(gammas[I] @ gammas[J], Bs[I] @ Bs[J] - Bs[J] @ Bs[I])
        ev_Fb = np.linalg.eigvalsh(F9B)
        ev_Ff = np.linalg.eigvalsh(FF)
        str_F4 = float(np.sum(ev_Fb ** 4) - 0.5 * np.sum(ev_Ff ** 4))
        # Evaluate V_pureF at r=100 in 50-digit mpmath to avoid float64 catastrophic cancellation
        mp.mp.dps = 50
        r_pf = mp.mpf(100)
        r2_pf = r_pf * r_pf
        v_pureF_100_mp = mp.mpf("0.5") * (
            mp.fsum(mp.sqrt(r2_pf + mp.mpf(float(e))) for e in ev_Fb)
            - mp.mpf(m) * r_pf
            - mp.mpf("0.5") * mp.fsum(mp.sqrt(r2_pf + mp.mpf(float(e))) for e in ev_Ff)
        )
        v_pureF_100 = float(v_pureF_100_mp)
        v_pureF_asymp_100 = -(5.0 / 256.0) * str_F4 / (100.0 ** 7)
        pureF_rel_err = abs(v_pureF_100 - v_pureF_asymp_100) / abs(v_pureF_asymp_100)
        str_rows.append(
            {
                "N": N,
                "herm_err": herm_err,
                "STr_k0_rel": st_k["k0_rel"],
                "STr_k1_rel": st_k["k1_rel"],
                "STr_k2_rel": st_k["k2_rel"],
                "STr_k3_rel": st_k["k3_rel"],
                "STr_k4": st_k["k4"],
                "V_1L_r20": v_1L_20,
                "V_1L_r40": v_1L_40,
                "V_1L_ratio_20_over_40": v_1L_20 / v_1L_40 if abs(v_1L_40) > 1e-30 else float("nan"),
                "V_pureF_r100": v_pureF_100,
                "V_pureF_asymp_r100": v_pureF_asymp_100,
                "V_pureF_rel_err": pureF_rel_err,
                "neg_control_bos_only_k0": neg_bos_k0,
                "neg_control_bos_only_k1": neg_bos_k1,
            }
        )

    # 3. SO(9) angular-averaged thermal mass formula vs direct S^8 quadrature & sign-reversal root x_*
    # For V_th(r) = -16 T ln(coth(beta g r / 2)) at radius r = w0 / g with probe perturbation u:
    # S^8 average of Hessian (1/9) Delta_9 V_th(r) = (1/9) (V_th''(r) + (8/r) V_th'(r)).
    # Direct computation:
    #   V_th(r) = -16 T ln(coth(beta g r / 2))
    #   V_th'(r) = 16 g / sinh(beta g r)
    #   V_th''(r) = -16 beta g^2 coth(beta g r) / sinh(beta g r)
    #   (1/9) (V_th'' + (8/r) V_th') = (16 g^2 / (9 r sinh(beta g r))) * (8 - beta g r coth(beta g r))
    # Multiply by N (since g^2 = lam/N and there are N-1 ~ N bulk branes):
    #   Omega_th^2 = (16 lam / (9 w0 sinh(beta w0))) * (8 - beta w0 coth(beta w0))!
    # Verify against direct 2D radial-angle integral over S^8 (using theta in [0, pi], weight sin^7(theta)):
    beta_t = 1.2
    w0_t = 1.5
    lam_t = 1.0
    x_t = beta_t * w0_t
    om2_ana = (16.0 * lam_t / (9.0 * w0_t * math.sinh(x_t))) * (8.0 - x_t / math.tanh(x_t))

    # Direct S^8 spherical average of directional second derivative d^2/du^2 V_th(|w0 e_1 + u n_hat|)|_{u=0}
    # By SO(9) invariance, d^2/du^2 V(|w0 e_1 + u n_hat|)|_{u=0} = cos^2(th) V''(w0) + sin^2(th) V'(w0)/w0.
    # Integrate against normalized S^8 polar measure C_8 sin^7(th) dth on [0, pi] via 64-pt Gauss-Legendre!
    xi, wi = np.polynomial.legendre.leggauss(64)
    th = 0.5 * math.pi * (xi + 1.0)
    wt = 0.5 * math.pi * wi * (np.sin(th) ** 7)
    wt /= np.sum(wt)
    v_p = 16.0 / math.sinh(x_t)
    v_pp = -16.0 * beta_t / (math.sinh(x_t) * math.tanh(x_t))
    om2_s8_quad = float(np.sum(wt * ((np.cos(th) ** 2) * v_pp + (np.sin(th) ** 2) * (v_p / w0_t))))
    om2_s8_err = abs(om2_s8_quad - om2_ana) / abs(om2_ana)

    # Exact sign-reversal root x_* of 8 - x coth(x) = 0
    x_star = float(sopt.brentq(lambda x: 8.0 - x / math.tanh(x), 7.0, 9.0, xtol=1e-15, rtol=1e-15))

    return {
        "spin9_clifford_err": g_cliff_err,
        "velocity_supertrace_0_to_4": vel_str,
        "c_1L_exact": str(c_1L),
        "matrix_supertrace_rows": str_rows,
        "max_STr_k0_to_k3_rel": max(
            max(r["STr_k0_rel"], r["STr_k1_rel"], r["STr_k2_rel"], r["STr_k3_rel"]) for r in str_rows
        ),
        "max_pureF_1overr7_rel_err": max(r["V_pureF_rel_err"] for r in str_rows),
        "om2_th_ana": om2_ana,
        "om2_th_s8_quad_rel_err": om2_s8_err,
        "thermal_mass_flip_x_star": x_star,
    }


# =============================================================================
# Part 1C: 2-Loop BBPT Legendre Sign Reversal (+4 A^2 p^6) & Quadrature Audit
# =============================================================================

def verify_part_1c_bbpt_legendre_and_quadrature() -> dict[str, Any]:
    mp.mp.dps = 50
    A_s, p_s, v_s = sp.symbols("A p v", positive=True)
    L_sym = (1 - sp.sqrt(1 - 8 * A_s * v_s ** 2)) / (8 * A_s)
    H_sym = (sp.sqrt(1 + 8 * A_s * p_s ** 2) - 1) / (8 * A_s)
    L_ser = sp.series(L_sym, A_s, 0, 4).removeO()
    H_ser = sp.series(H_sym, A_s, 0, 4).removeO()

    # Exact SymPy verification of coefficients: L has +A v^4 + 4 A^2 v^6, H has -A p^4 + 4 A^2 p^6
    c_L_1 = sp.simplify(sp.expand(L_ser).coeff(A_s, 1) / v_s ** 4)
    c_L_2 = sp.simplify(sp.expand(L_ser).coeff(A_s, 2) / v_s ** 6)
    c_H_1 = sp.simplify(sp.expand(H_ser).coeff(A_s, 1) / p_s ** 4)
    c_H_2 = sp.simplify(sp.expand(H_ser).coeff(A_s, 2) / p_s ** 6)
    c_H_3 = sp.simplify(sp.expand(H_ser).coeff(A_s, 3) / p_s ** 8)

    # Exact Legendre duality to 50 digits + global sandwich:
    # max(0, p^2/2 - A p^4) <= H(p) <= min(p^2/2, p^2/2 - A p^4 + 4 A^2 p^6)
    max_leg_err = mp.mpf(0)
    sandwich_ok = 1
    for A_str, p_str in [("0.005", "0.4"), ("0.1", "1.0"), ("1.0", "2.5"), ("10.0", "5.0")]:
        A = mp.mpf(A_str)
        p = mp.mpf(p_str)
        H_p = (mp.sqrt(1 + 8 * A * p * p) - 1) / (8 * A)
        v_p = p / mp.sqrt(1 + 8 * A * p * p)
        L_v = (1 - mp.sqrt(1 - 8 * A * v_p * v_p)) / (8 * A)
        p_rec = v_p / mp.sqrt(1 - 8 * A * v_p * v_p)
        max_leg_err = max(max_leg_err, abs(H_p + L_v - p * v_p), abs(p_rec - p))
        lb = max(mp.mpf(0), mp.mpf("0.5") * p * p - A * (p ** 4))
        ub = min(mp.mpf("0.5") * p * p, mp.mpf("0.5") * p * p - A * (p ** 4) + 4 * A * A * (p ** 6))
        if not (lb <= H_p <= ub):
            sandwich_ok = 0

    # Quadrature Audit: super-exponential decay pitfall of Gauss-Laguerre vs rational-mapped Gauss-Legendre!
    # Integral: Z0 = int_0^inf p^8 exp(-p^2 / 2) dp = 2^{7/2} Gamma(9/2) = 105 * sqrt(pi/2) * ... wait:
    # Gamma(9/2) = (7/2)(5/2)(3/2)(1/2) sqrt(pi) = (105/16) sqrt(pi); 2^{7/2} = 8 sqrt(2) -> (105/2) sqrt(2 pi)
    Z0_exact = (mp.mpf(2) ** mp.mpf("3.5")) * mp.gamma(mp.mpf("4.5"))

    # (i) Naive 64-pt Gauss-Laguerre on p^8 exp(-p^2/2) = (p^8 exp(-p^2/2 + p)) exp(-p):
    #     Super-exponential factor exp(-p^2/2 + p) causes severe accuracy loss / overflow-underflow pathology!
    t_lag, w_lag = np.polynomial.laguerre.laggauss(64)
    # Note: for large t_lag (~200), exp(-t^2/2 + t) underflows smoothly to 0, while nodes near p in [0, 8] are sparse!
    Z0_lag64 = float(np.sum(w_lag * (t_lag ** 8) * np.exp(-0.5 * (t_lag ** 2) + t_lag)))
    lag64_rel_err_Z0 = abs(Z0_lag64 - float(Z0_exact)) / float(Z0_exact)

    # (ii) Rational-mapped 64-pt Gauss-Legendre: p = L * u / (1 - u), u in (0, 1), dp/du = L / (1 - u)^2
    xi, wi = np.polynomial.legendre.leggauss(64)
    u = 0.5 * (xi + 1.0)
    du = 0.5 * wi
    L_scale = 3.0
    p_gl = L_scale * u / (1.0 - u)
    jac = L_scale / ((1.0 - u) ** 2)
    Z0_rgl64 = float(np.sum(du * jac * (p_gl ** 8) * np.exp(-0.5 * (p_gl ** 2))))
    rgl64_rel_err_Z0 = abs(Z0_rgl64 - float(Z0_exact)) / float(Z0_exact)

    # (iii) Quartic super-exponential decay test: int_0^inf exp(-x^4) dx = Gamma(5/4)
    #       Demonstrates severe Gauss-Laguerre failure on super-exponentially decaying matrix-model integrals!
    I4_exact = float(mp.gamma(mp.mpf("1.25")))
    I4_lag64 = float(np.sum(w_lag * np.exp(-(t_lag ** 4) + t_lag)))
    I4_lag64_rel_err = abs(I4_lag64 - I4_exact) / I4_exact
    p_q4_64 = 1.5 * u / (1.0 - u)
    j_q4_64 = 1.5 / ((1.0 - u) ** 2)
    I4_rgl64 = float(np.sum(du * j_q4_64 * np.exp(-(p_q4_64 ** 4))))
    I4_rgl64_rel_err = abs(I4_rgl64 - I4_exact) / I4_exact
    xi96, wi96 = np.polynomial.legendre.leggauss(96)
    u96 = 0.5 * (xi96 + 1.0)
    du96 = 0.5 * wi96
    p_q4_96 = 1.5 * u96 / (1.0 - u96)
    j_q4_96 = 1.5 / ((1.0 - u96) ** 2)
    I4_rgl96 = float(np.sum(du96 * j_q4_96 * np.exp(-(p_q4_96 ** 4))))
    I4_rgl96_rel_err = abs(I4_rgl96 - I4_exact) / I4_exact

    # Compare both methods on 9D resummed BBPT thermal free energy V_free(f; T=1) for f in {0.01, 0.1, 1.0, 10.0}
    # For large f = 10, exp(-(sqrt(1 + f p^2) - 1)/f) ~ exp(-p / sqrt(f)) decays slower than exp(-p)!
    # So Gauss-Laguerre exp(-p) has EXPONENTIAL BLOW-UP exp(+p (1 - 1/sqrt(f))) at large nodes!
    bbpt_quad_rows = []
    for f_val in [0.01, 0.1, 1.0, 10.0]:
        fv = mp.mpf(str(f_val))
        Zf_mp = mp.quad(lambda p: (p ** 8) * mp.exp(-(mp.sqrt(1 + fv * p * p) - 1) / fv), [0, 5, 25, 100, mp.inf])
        Vf_mp = float(-mp.log(Zf_mp / Z0_exact))
        # Rational-mapped 64-pt Gauss-Legendre with L_scale = 3 * sqrt(1 + f)
        Ls = 3.0 * math.sqrt(1.0 + f_val)
        pg = Ls * u / (1.0 - u)
        jg = Ls / ((1.0 - u) ** 2)
        Zf_rgl = float(np.sum(du * jg * (pg ** 8) * np.exp(-(np.sqrt(1.0 + f_val * pg * pg) - 1.0) / f_val)))
        Vf_rgl = -math.log(Zf_rgl / float(Z0_exact))
        # Naive Gauss-Laguerre (guard exp overflow for f > 1 where exponent > 0!)
        expo_lag = -(np.sqrt(1.0 + f_val * t_lag * t_lag) - 1.0) / f_val + t_lag
        max_expo = float(np.max(expo_lag))
        if max_expo < 500.0:
            Zf_lag = float(np.sum(w_lag * (t_lag ** 8) * np.exp(expo_lag)))
            Vf_lag = -math.log(Zf_lag / float(Z0_exact))
            lag_rel_err = abs(Vf_lag - Vf_mp) / abs(Vf_mp)
        else:
            Vf_lag = float("nan")
            lag_rel_err = float("inf")
        bbpt_quad_rows.append(
            {
                "f": f_val,
                "V_free_mp50": Vf_mp,
                "V_free_bare1L": -(99.0 / 8.0) * f_val,
                "softening_ratio": Vf_mp / (-(99.0 / 8.0) * f_val),
                "rgl64_rel_err": abs(Vf_rgl - Vf_mp) / abs(Vf_mp),
                "lag64_max_exponent": max_expo,
                "lag64_rel_err": lag_rel_err if math.isfinite(lag_rel_err) else 1e30,
            }
        )

    return {
        "c_L_1": str(c_L_1),
        "c_L_2": str(c_L_2),
        "c_H_1": str(c_H_1),
        "c_H_2": str(c_H_2),
        "c_H_3": str(c_H_3),
        "max_legendre_err_mp50": float(max_leg_err),
        "global_sandwich_all_ok": sandwich_ok,
        "quad_audit_Z0_lag64_rel_err": lag64_rel_err_Z0,
        "quad_audit_Z0_rgl64_rel_err": rgl64_rel_err_Z0,
        "quad_audit_I4_lag64_rel_err": I4_lag64_rel_err,
        "quad_audit_I4_rgl64_rel_err": I4_rgl64_rel_err,
        "quad_audit_I4_rgl96_rel_err": I4_rgl96_rel_err,
        "bbpt_9d_free_energy_rows": bbpt_quad_rows,
        "max_rgl64_rel_err": max(r["rgl64_rel_err"] for r in bbpt_quad_rows),
        "lag64_superexp_pitfall_confirmed": int(
            lag64_rel_err_Z0 > 1e5 * max(rgl64_rel_err_Z0, 1e-16) and I4_lag64_rel_err > 1e-4
        ),
    }


# =============================================================================
# Part 1D: 16F 2PI Gap, Case I (N_min=217 / N_min=8) vs Case II Freeze-Out, C_3^{micro}
# =============================================================================

def solve_yukawa_2pi_gap(T_tilde: float, lam: float = 1.0) -> tuple[float, float, float, float, float]:
    beta = 1.0 / T_tilde

    def mf_of(mb: float) -> float:
        sig_b = 1.0 / (2.0 * mb * math.tanh(0.5 * beta * mb))
        return math.sqrt(18.0 * lam * sig_b)

    def res(mb: float) -> float:
        mf = mf_of(mb)
        return mb * mb - (8.0 * lam / (mb * math.tanh(0.5 * beta * mb)) - 8.0 * lam * math.tanh(0.5 * beta * mf) / mf)

    hi = max(4.0, 4.0 * (lam * T_tilde) ** 0.25 + 4.0)
    mb = float(sopt.brentq(res, 0.2, hi, xtol=1e-14, rtol=1e-14))
    mf = mf_of(mb)
    sig_B = 1.0 / (2.0 * mb * math.tanh(0.5 * beta * mb))
    sig_P = 0.5 * mb / math.tanh(0.5 * beta * mb)
    w0 = math.sqrt(9.0 * lam * sig_B)
    return mb, mf, sig_B, sig_P, w0


def verify_part_1d_2pi_case_i_ii_and_c3() -> dict[str, Any]:
    # 1. Exact T -> 0 algebraic 2PI gap check: m_B^2 = 8/m_B - (8/3) sqrt(m_B)
    mb0, mf0, _, sigP0, w0_0 = solve_yukawa_2pi_gap(1e-4, 1.0)
    alg_res_0 = abs(mb0 ** 2 - (8.0 / mb0 - (8.0 * math.sqrt(mb0)) / 3.0))

    # 2. Case I (c_dof=1 & c_dof=9) vs Case II (ZPE-subtracted gapped 2PI) across T_tilde
    T_grid = [0.02, 0.05, 0.10, 0.15, 0.20, 0.30, 0.50, 0.75, 1.00, 1.50, 2.00]
    case_rows = []
    nmin_1_map: dict[float, int] = {}
    nmin_9_map: dict[float, int] = {}
    case2_max_lowT = 0.0
    eta1_at_020 = 0.0
    eta9_at_030 = 0.0
    swkb9_at_002 = 0.0
    tcross9_at_002 = 0.0
    min_ecrit_100_planar = float("inf")
    min_ecrit_100_finiteN = float("inf")

    for Tt in T_grid:
        beta = 1.0 / Tt
        mb, mf, sig_B, sig_P, w0 = solve_yukawa_2pi_gap(Tt, 1.0)
        bw0 = beta * w0
        ex = math.exp(-bw0)
        dF_th_per = 16.0 * Tt * math.log((1.0 + ex) / (1.0 - ex))
        om2_th = (16.0 / 9.0) * (1.0 / (w0 * math.sinh(bw0))) * (8.0 - bw0 / math.tanh(bw0)) if bw0 < 200.0 else 0.0

        def eval_ch(c_dof: float) -> dict[str, float]:
            v2 = c_dof * sig_P
            f0 = 7.5 * v2 / (w0 ** 7)
            eta = 0.5 * f0
            dE_res = (0.5 - (math.sqrt(1.0 + f0) - 1.0) / f0) * v2
            dE_tot = dF_th_per + dE_res
            om_w = math.sqrt(max(om2_th, 0.0) + 7.0 * dE_res / (w0 * w0))
            t_x = om_w / (2.0 * math.pi)
            s_th = beta * dE_tot
            s_wkb = (2.0 * math.pi / om_w) * dE_tot
            s_eff = min(s_th, s_wkb)
            pref_lg = math.log10(max(beta * om_w / (2.0 * math.pi), 1e-30))
            n_m = max(int(math.ceil(1.0 + (pref_lg + 6.0) * math.log(10.0) / s_eff)), 2)
            return {"eta": eta, "s_th": s_th, "s_wkb": s_wkb, "t_x": t_x, "n_min": float(n_m)}

        c1 = eval_ch(1.0)
        c9 = eval_ch(9.0)
        nmin_1_map[Tt] = int(c1["n_min"])
        nmin_9_map[Tt] = int(c9["n_min"])
        if abs(Tt - 0.20) < 1e-9:
            eta1_at_020 = c1["eta"]
        if abs(Tt - 0.30) < 1e-9:
            eta9_at_030 = c9["eta"]
        if abs(Tt - 0.02) < 1e-9:
            swkb9_at_002 = c9["s_wkb"]
            tcross9_at_002 = c9["t_x"]

        # Case II: ZPE-subtracted gapped 2PI (even at c_dof = 9)
        # Cancellation-free identity: (1/2 - (sqrt(1+f) - 1)/f) = f / (2 * (1 + sqrt(1+f))^2)
        sig_P_th = mb / math.expm1(beta * mb)
        v2_th = 9.0 * sig_P_th
        f0_th = 7.5 * v2_th / (w0 ** 7)
        dE_res_th = (0.5 * f0_th * v2_th) / ((1.0 + math.sqrt(1.0 + f0_th)) ** 2)
        bDE_II = beta * dE_res_th
        if Tt <= 0.15 and bDE_II > case2_max_lowT:
            case2_max_lowT = bDE_II

        # Dressed C_3^{micro} stability threshold at N=100:
        # Planar limit (C_3 -> 2 sqrt(lam/m_B)): E_max_crit^{planar}(N) = N^2 * m_B^4 / (16 * lam)
        # Finite-N exact (C_3 = 2 sqrt(lam/m_B) * N^2/(N^2-2)): E_max_crit^{finite-N}(N) = (N^2-2)^2 * m_B^4 / (16 * N^2 * lam)
        n_ref = 100.0
        ecrit_100_planar = (n_ref ** 2) * (mb ** 4) / 16.0
        ecrit_100_finiteN = (((n_ref ** 2 - 2.0) ** 2) / (n_ref ** 2)) * (mb ** 4) / 16.0
        if ecrit_100_planar < min_ecrit_100_planar:
            min_ecrit_100_planar = ecrit_100_planar
        if ecrit_100_finiteN < min_ecrit_100_finiteN:
            min_ecrit_100_finiteN = ecrit_100_finiteN

        case_rows.append(
            {
                "T_tilde": Tt,
                "mB_2PI": mb,
                "w0_2PI": w0,
                "eta_cdof1": c1["eta"],
                "N_min_cdof1": int(c1["n_min"]),
                "eta_cdof9": c9["eta"],
                "N_min_cdof9": int(c9["n_min"]),
                "S_WKB_cdof9": c9["s_wkb"],
                "T_cross_cdof9": c9["t_x"],
                "beta_dE_CaseII_cdof9": bDE_II,
                "E_max_crit_N100_planar": ecrit_100_planar,
                "E_max_crit_N100_finiteN": ecrit_100_finiteN,
            }
        )

    # 3. Direct SU(N) color-algebra verification of C_3^{micro}(N, lam, m) = 2 sqrt(lam/m) N^2/(N^2-2)
    #    for N = 2, 3, 4, 5 from explicit orthonormal su(N) generators T_a and f_{abc}
    gammas = build_spin9_gammas()
    tr_g2 = float(sum(np.trace(g @ g) for g in gammas))  # 9 * 16 = 144
    # Complex fermion creation block norm sum: pair 16 Majoranas into 8 Dirac modes c_k = (th_k + i th_{k+8})/2
    # Wait: M_I^{cr} = (1/2) (g^I_{UL} + i g^I_{UR} + i g^I_{LL} - g^I_{LR})?
    # Let's compute exact creation matrix C_I = U^T g^I U where th = U c + U^* c^dag (U = (1/sqrt(2)) [I_8; i I_8]):
    U_dirac = np.vstack([np.eye(8), 1j * np.eye(8)]) / math.sqrt(2.0)
    sum_fock_cr = 0.0
    for g_mat in gammas:
        C_I = U_dirac.T @ g_mat @ U_dirac
        sum_fock_cr += float(np.sum(np.abs(C_I) ** 2))

    color_rows = []
    lam = 1.0
    m_osc = 1.0
    for N in [2, 3, 4, 5]:
        Ta = build_suN_orthonormal_generators(N)
        d_adj = N * N - 1
        Tr3 = np.einsum("aij,bjk,cki->abc", Ta, Ta, Ta)
        fabc = (-1j * (Tr3 - Tr3.transpose(1, 0, 2))).real
        cas_err = float(np.max(np.abs(np.einsum("acd,bcd->ab", fabc, fabc) - 2.0 * N * np.eye(d_adj))))
        N1_num = float(np.sum(np.abs(Tr3) ** 2))
        N1_ana = float((N * N - 1) * (N * N - 2)) / float(N)
        g2 = lam / float(N)
        sum_f2 = float(np.sum(fabc ** 2))
        trF_V2 = (g2 / (16.0 * m_osc)) * tr_g2 * sum_f2
        trF_V2_ana = 18.0 * lam * float(d_adj) / m_osc
        fock_V2 = (g2 / (4.0 * m_osc)) * sum_fock_cr * sum_f2
        fock_V2_ana = 8.0 * lam * float(d_adj) / m_osc

        # Direct indexed 2-particle color overlap N_2 = (1/2) sum_{a,b,d,e} |C_{ab,de}|^2 from adjoint Casimir
        # metric g_{ab} = (1/(2N)) sum_{c,d} f_{acd} f_{bcd} (NO closed-formula plug-in!):
        g_adj = np.einsum("acd,bcd->ab", fabc, fabc) / (2.0 * float(N))
        C_2p = np.einsum("ad,be->abde", g_adj, g_adj) - np.einsum("ae,bd->abde", g_adj, g_adj)
        N2_num = 0.5 * float(np.sum(np.abs(C_2p) ** 2))
        N2_exact = float((N * N - 1) * (N * N - 2))
        pref = math.sqrt(g2 / (2.0 * m_osc * N1_num))
        amp_4 = np.einsum("abc,dec->abde", Tr3, fabc)
        norm_1to1 = pref * math.sqrt(0.5 * float(np.sum(np.abs(amp_4) ** 2)))
        ov_sum = 0.5 * np.einsum("abde,abde->", C_2p, amp_4)
        amp_1to2 = abs(pref * ov_sum / math.sqrt(N2_num))
        ratio_num = amp_1to2 / norm_1to1
        ratio_ana = float(N) / float(N * N - 2)
        C3_num = math.sqrt(8.0) * amp_1to2 * float(N)
        C3_ana = 2.0 * math.sqrt(lam / m_osc) * float(N * N) / float(N * N - 2)
        color_rows.append(
            {
                "N": N,
                "cas_err": cas_err,
                "N1_err": abs(N1_num - N1_ana),
                "N2_num_indexed": N2_num,
                "N2_formula": N2_exact,
                "N2_err": abs(N2_num - N2_exact),
                "trF_V2_err": abs(trF_V2 - trF_V2_ana),
                "fock_V2_err": abs(fock_V2 - fock_V2_ana),
                "ratio_num": ratio_num,
                "ratio_ana": ratio_ana,
                "C3_micro_num": C3_num,
                "C3_micro_ana": C3_ana,
                "C3_err": abs(C3_num - C3_ana),
            }
        )

    # 4. Fock quadratic-form factor-of-2 witness (m=1, lam=1, N=100, n_max=400):
    #    Equal-amplitude Fock vector supported on k = 381..400 achieves relative form ratio
    #    2 * (C3/N) * sum_{k=381..399} k^{3/2} / sum_{k=381..400} k = 0.749684 strictly in (0.5, 1.0),
    #    confirming E_max < E_max_crit guarantees a < 1 while E_max < E_max_crit / 4 guarantees a < 0.5.
    n_fock = 100
    n_max_fock = 400
    c3_fock_fin = 2.0 * math.sqrt(1.0) * float(n_fock * n_fock) / float(n_fock * n_fock - 2)
    c3_fock_planar = 2.0 * math.sqrt(1.0)
    num_fock = sum(float(k) ** 1.5 for k in range(381, 400))
    den_fock = sum(float(k) for k in range(381, 401))
    fock_ratio_fin = 2.0 * (c3_fock_fin / float(n_fock)) * num_fock / den_fock
    fock_ratio_planar = 2.0 * (c3_fock_planar / float(n_fock)) * num_fock / den_fock
    e_max_crit_m1_fin = float((n_fock * n_fock - 2) ** 2) / (16.0 * float(n_fock * n_fock))
    a_bound_at_ecrit = 2.0 * (c3_fock_fin / float(n_fock)) * math.sqrt(e_max_crit_m1_fin)
    a_bound_at_ecrit_over_4 = 2.0 * (c3_fock_fin / float(n_fock)) * math.sqrt(e_max_crit_m1_fin / 4.0)
    fock_factor2_witness = {
        "m": 1.0,
        "lam": 1.0,
        "N": n_fock,
        "n_max": n_max_fock,
        "k_support": [381, 400],
        "C3_finiteN": c3_fock_fin,
        "E_max_crit_finiteN": e_max_crit_m1_fin,
        "E_max_crit_over_4": e_max_crit_m1_fin / 4.0,
        "form_ratio_finiteN": fock_ratio_fin,
        "form_ratio_planar": fock_ratio_planar,
        "a_bound_at_E_max_crit": a_bound_at_ecrit,
        "a_bound_at_E_max_crit_over_4": a_bound_at_ecrit_over_4,
    }

    return {
        "mB_2PI_T0": mb0,
        "MF_2PI_T0": mf0,
        "w0_2PI_T0": w0_0,
        "T0_2PI_alg_res": alg_res_0,
        "N_min_cdof1_max": max(nmin_1_map.values()),
        "N_min_cdof1_at_020": nmin_1_map[0.20],
        "eta_2L_cdof1_at_020": eta1_at_020,
        "N_min_cdof9_max": max(nmin_9_map.values()),
        "N_min_cdof9_at_030": nmin_9_map[0.30],
        "eta_2L_cdof9_at_030": eta9_at_030,
        "S_WKB_cdof9_T002": swkb9_at_002,
        "T_cross_cdof9_T002": tcross9_at_002,
        "case2_max_beta_dE_Tle015": case2_max_lowT,
        "min_E_max_crit_N100_planar": min_ecrit_100_planar,
        "min_E_max_crit_N100_finiteN": min_ecrit_100_finiteN,
        "sum_fock_cr": sum_fock_cr,
        "color_algebra_rows": color_rows,
        "max_C3_color_err": max(r["C3_err"] for r in color_rows),
        "fock_factor2_witness": fock_factor2_witness,
        "case_competition_rows": case_rows,
    }


def run_all() -> dict[str, Any]:
    p1a = verify_part_1a_cartan_and_schatten()
    p1b = verify_part_1b_oneloop_supertrace_and_thermal_mass()
    p1c = verify_part_1c_bbpt_legendre_and_quadrature()
    p1d = verify_part_1d_2pi_case_i_ii_and_c3()

    checks = {
        "cartan_mu0_divergence_322486272_and_zpe_zero": bool(
            p1a["exact_cartan_lead_coeff"] == 322486272
            and p1a["exact_zpe_cancellation"] == "0"
            and p1a["cartan_rel_err_at_1e6"] < 1e-12
        ),
        "schatten_Sp_nogo_R9_scaling_and_bmn_coercivity": bool(
            all(abs(r["Z_R10_over_R1"] - 1e9) / 1e9 < 1e-12 for r in p1a["schatten_flat_9d_ratios"])
            and p1a["dirichlet_ball_9d_heat_trace"]["max_bessel_zero_residual"] < 1e-12
            and p1a["dirichlet_ball_9d_heat_trace"]["rows"][0]["ratio_ball_over_free"] < 1e-35
            and abs(p1a["dirichlet_ball_9d_heat_trace"]["rows"][0]["ratio_ball_over_ground_exp"] - 1.0) < 1e-10
            and all(r["ratio_ball_over_free"] < 1.0 for r in p1a["dirichlet_ball_9d_heat_trace"]["rows"])
            and p1a["dirichlet_ball_9d_heat_trace"]["rows"][-1]["ratio_ball_over_free"] > 0.70
            and abs(p1a["dirichlet_ball_9d_heat_trace"]["rows"][-1]["ratio_ball_over_weyl2"] - 1.0) < 0.08
            and p1a["bmn_max_fuzzy_v"] < 1e-24
            and p1a["bmn_min_coercivity_margin"] >= -1e-12
        ),
        "oneloop_so9_supertrace_cancellation_and_1overr7": bool(
            p1b["spin9_clifford_err"] < 1e-14
            and p1b["velocity_supertrace_0_to_4"] == [0, 0, 0, 0, 24]
            and p1b["c_1L_exact"] == "-15/16"
            and p1b["max_STr_k0_to_k3_rel"] < 1e-13
            and p1b["max_pureF_1overr7_rel_err"] < 1e-3
            and all(115.0 < r["V_1L_ratio_20_over_40"] < 135.0 for r in p1b["matrix_supertrace_rows"])
            and all(r["neg_control_bos_only_k0"] > 0.0 for r in p1b["matrix_supertrace_rows"])
        ),
        "so9_angular_thermal_mass_and_flip_root": bool(
            p1b["om2_th_s8_quad_rel_err"] < 1e-14
            and abs(p1b["thermal_mass_flip_x_star"] - 7.9999981994) < 1e-9
        ),
        "bbpt_2loop_legendre_sign_reversal_and_sandwich": bool(
            p1c["c_L_1"] == "1"
            and p1c["c_L_2"] == "4"
            and p1c["c_H_1"] == "-1"
            and p1c["c_H_2"] == "4"
            and p1c["c_H_3"] == "-20"
            and p1c["max_legendre_err_mp50"] < 1e-45
            and p1c["global_sandwich_all_ok"] == 1
        ),
        "quadrature_audit_rgl_beats_laguerre_pitfall": bool(
            p1c["quad_audit_Z0_rgl64_rel_err"] < 1e-14
            and p1c["quad_audit_I4_rgl64_rel_err"] < 1e-11
            and p1c["quad_audit_I4_rgl96_rel_err"] < 1e-14
            and p1c["max_rgl64_rel_err"] < 1e-13
            and p1c["lag64_superexp_pitfall_confirmed"] == 1
        ),
        "bfss_2pi_case1_bottleneck_and_case2_zpe_freezeout": bool(
            p1d["T0_2PI_alg_res"] < 1e-12
            and abs(p1d["mB_2PI_T0"] - 1.476223) < 1e-5
            and p1d["N_min_cdof1_max"] == 217
            and p1d["N_min_cdof1_at_020"] == 217
            and p1d["N_min_cdof9_max"] == 8
            and p1d["N_min_cdof9_at_030"] == 8
            and p1d["case2_max_beta_dE_Tle015"] < 3e-7
            and p1d["min_E_max_crit_N100_planar"] > 2968.0
            and abs(p1d["min_E_max_crit_N100_finiteN"] - p1d["min_E_max_crit_N100_planar"] * ((9998.0 / 10000.0) ** 2)) < 1e-10
            and p1d["min_E_max_crit_N100_finiteN"] > 2966.9
        ),
        "microscopic_c3_suN_color_algebra_exact": bool(
            p1d["max_C3_color_err"] < 1e-11
            and abs(p1d["sum_fock_cr"] - 16.0) < 1e-12
            and all(
                r["trF_V2_err"] < 1e-11 and r["fock_V2_err"] < 1e-11 and r["N2_err"] < 1e-11
                for r in p1d["color_algebra_rows"]
            )
        ),
        "fock_quadratic_form_factor2_witness_and_bmn_commuting_sharp_coeff": bool(
            0.5 < p1d["fock_factor2_witness"]["form_ratio_finiteN"] < 1.0
            and abs(p1d["fock_factor2_witness"]["form_ratio_finiteN"] - 0.7496843734331996) < 1e-12
            and p1d["fock_factor2_witness"]["E_max_crit_over_4"] < 400.0 < p1d["fock_factor2_witness"]["E_max_crit_finiteN"]
            and abs(p1d["fock_factor2_witness"]["a_bound_at_E_max_crit"] - 1.0) < 1e-14
            and abs(p1d["fock_factor2_witness"]["a_bound_at_E_max_crit_over_4"] - 0.5) < 1e-14
            and p1a["bmn_so3_cartan_sharp_coeff_max_err"] < 1e-14
            and all(r["c_quad_strictly_below_sharp"] == 1 for r in p1a["bmn_so3_coercivity_rows"])
        ),
    }

    return {
        "script": "p11_reverify_thm1_nuclearity_bbpt",
        "theorem": "Theorem 1 (mu->0+ Dichotomy, 1-Loop 1/r^7, 2-Loop BBPT Legendre, 2PI Case I/II & C_3^{micro})",
        "summary": {
            "cartan_lead_coeff": p1a["exact_cartan_lead_coeff"],
            "dirichlet_ball_9d_lam1": p1a["dirichlet_ball_9d_heat_trace"]["ground_eigenvalue_lam1_B1"],
            "dirichlet_ball_9d_R0p5_over_free": p1a["dirichlet_ball_9d_heat_trace"]["rows"][0]["ratio_ball_over_free"],
            "dirichlet_ball_9d_R20_over_free": p1a["dirichlet_ball_9d_heat_trace"]["rows"][-1]["ratio_ball_over_free"],
            "bmn_min_coercivity_margin": p1a["bmn_min_coercivity_margin"],
            "bmn_so3_cartan_sharp_coeff_mu2_over_18": p1a["bmn_so3_cartan_sharp_coeff"],
            "bmn_so3_cartan_sharp_coeff_max_err": p1a["bmn_so3_cartan_sharp_coeff_max_err"],
            "max_STr_k0_to_k3_rel": p1b["max_STr_k0_to_k3_rel"],
            "thermal_mass_flip_x_star": p1b["thermal_mass_flip_x_star"],
            "bbpt_H_series_coeffs": [p1c["c_H_1"], p1c["c_H_2"], p1c["c_H_3"]],
            "quad_audit_rgl64_max_err": p1c["max_rgl64_rel_err"],
            "quad_audit_Z0_lag64_err": p1c["quad_audit_Z0_lag64_rel_err"],
            "mB_2PI_T0": p1d["mB_2PI_T0"],
            "N_min_cdof1": p1d["N_min_cdof1_max"],
            "N_min_cdof9": p1d["N_min_cdof9_max"],
            "case2_max_lowT_barrier": p1d["case2_max_beta_dE_Tle015"],
            "min_E_max_crit_N100_planar": p1d["min_E_max_crit_N100_planar"],
            "min_E_max_crit_N100_finiteN": p1d["min_E_max_crit_N100_finiteN"],
            "fock_factor2_witness_ratio_finiteN": p1d["fock_factor2_witness"]["form_ratio_finiteN"],
            "fock_factor2_witness_ratio_planar": p1d["fock_factor2_witness"]["form_ratio_planar"],
            "max_C3_color_err": p1d["max_C3_color_err"],
        },
        "part_1a_cartan_schatten": p1a,
        "part_1b_oneloop_supertrace": p1b,
        "part_1c_bbpt_legendre_quadrature": p1c,
        "part_1d_2pi_case_c3": p1d,
        "checks": checks,
    }


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=str, default="")
    args = parser.parse_args(argv[1:])
    res = run_all()
    payload = json.dumps(res, indent=2, sort_keys=True, ensure_ascii=True) + "\n"
    if args.out:
        out_path = Path(args.out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes(payload.encode("utf-8"))
    print(json.dumps({"summary": res["summary"], "checks": res["checks"]}, indent=2, sort_keys=True))
    return 0 if all(res["checks"].values()) else 1


if __name__ == "__main__":
    import sys

    raise SystemExit(main(sys.argv))
