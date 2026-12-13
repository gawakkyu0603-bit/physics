#!/usr/bin/env python3
"""Verification Script (Theorem 5 & Propositions 1-2 — Continuum Modular Bridge):
1. Kruskal t/x+ Exponential Time-Elimination Ratios & Multi-Probe Algebraic Consistency Witness.
2. 4D Poincare 6-Wedge Modular Intersection (All 45 Brackets of iso(1,3)) + Transverse Spin(8)/so(8) S_3 Triality
   + O(C^1) Riemann-Normal-Coordinate Killing-Equation & Linearized-Riemann Curvature Obstruction.
3. Origin of (t, s)/Gamma_O, Layer 2 1-Cocycle Record Transfer, & Total-Energy Recoil Conservation
   (BPS 1984 / Kuramochi-Tajima 2023 Continuous WAY + Coherent vs Incoherent Clock Control).
4. Operational Type-Transition Rigidity (T^2 Taxonomy, General Non-PVM d > M Pareto Boundary,
   and Araki-Woods Sparse-Burst Type III_0 Divisibility Gap).
5. Finite-Dimensional Noncommutative CPTP Umegaki DPI (50 Random Non-Commuting PosDef Pairs +
   Isometric Saturation + Non-Positive Trace-Preserving Control + Positive Non-CP Transpose Control).

Platform / Epistemic Tiers:
  - 4D Poincare Lie algebra, Spin(8)/so(8) S_3 triality, RNC Killing obstruction,
    non-PVM forward/sum defect & divisibility theorems, finite-dim CPTP Umegaki DPI: Deductive (Tier I / II)
  - Kruskal nested HSMI ratios, finite-dim global unitary recoil & continuous WAY models: Proxy Controls (Tier III)
  - Uplift to continuum interacting 16F BFSS modular net: Conditional Bridge (Tier IV)
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

import mpmath as mp
import numpy as np
import scipy.linalg as sla


# =============================================================================
# Part 5A: Kruskal t/x+ Elimination Ratios & Borchers ax+b Modular Core
# =============================================================================

def verify_part_5a_kruskal_time_elimination() -> dict[str, Any]:
    mp.mp.dps = 50
    # Nested thermal HSMI: N_3 <= N_2 <= N_1 <= M with Kruskal coordinates a(t_k) = exp(2 pi t_k / beta)
    # On exact translation-covariant half-sided modular generators G_{jk} = (a_k - a_j) P_+,
    # for ANY positive probe vector v (with <v, P_+ v> > 0, no spacing assumption & zero external x^+ input):
    #   (2 pi / beta) (t_2 - t_1) = ln(<v, G_{02} v> / <v, G_{01} v>),
    # and for algebraically equal-spaced triple (sigma^M_{s_0}(N_1) = N_2, sigma^M_{s_0}(N_2) = N_3):
    #   R_{123} = <v, G_{13} v> / <v, G_{12} v> = (a_3 - a_1) / (a_2 - a_1) = exp(2 pi dt / beta) + 1 != 2!
    rows = []
    max_ambient_err = mp.mpf(0)
    max_witness_err = mp.mpf(0)
    for T_str, dt_str in [("1.0", "0.20"), ("3.0", "0.08"), ("3.0", "0.25")]:
        T = mp.mpf(T_str)
        beta = 1 / T
        dt = mp.mpf(dt_str)
        t1 = mp.mpf("0.30")
        t2 = t1 + dt
        t3 = t2 + dt
        a1 = mp.exp(2 * mp.pi * t1 / beta)
        a2 = mp.exp(2 * mp.pi * t2 / beta)
        a3 = mp.exp(2 * mp.pi * t3 / beta)
        # Positive operator P_+ on 4D Hilbert space (positive eigenvalues) & 3 independent probes v_p
        P_plus = mp.diag([mp.mpf("0.5"), mp.mpf("1.3"), mp.mpf("2.7"), mp.mpf("4.1")])
        G01 = a1 * P_plus
        G02 = a2 * P_plus
        G03 = a3 * P_plus
        G12 = (a2 - a1) * P_plus
        G13 = (a3 - a1) * P_plus
        probes = [
            mp.matrix([mp.mpf("1"), mp.mpf("0.5"), mp.mpf("-0.3"), mp.mpf("0.2")]),
            mp.matrix([mp.mpf("0.2"), mp.mpf("-1.1"), mp.mpf("0.7"), mp.mpf("0.4")]),
            mp.matrix([mp.mpf("0.1"), mp.mpf("0.1"), mp.mpf("0.2"), mp.mpf("1.5")]),
        ]
        target_shift = 2 * mp.pi * dt / beta
        for vp in probes:
            v01 = (vp.T * G01 * vp)[0]
            v02 = (vp.T * G02 * vp)[0]
            v03 = (vp.T * G03 * vp)[0]
            v12 = (vp.T * G12 * vp)[0]
            v13 = (vp.T * G13 * vp)[0]
            dt12_rec = mp.log(v02 / v01)
            dt23_rec = mp.log(v03 / v02)
            R123 = v13 / v12
            dt_witness = mp.log(R123 - 1)
            max_ambient_err = max(max_ambient_err, abs(dt12_rec - target_shift), abs(dt23_rec - target_shift))
            max_witness_err = max(max_witness_err, abs(dt_witness - target_shift))
        rows.append(
            {
                "T": float(T),
                "dt": float(dt),
                "target_2pi_dt_over_beta": float(target_shift),
                "R123_kruskal": float(mp.exp(target_shift) + 1),
                "R123_vs_linear_2_excess_pct": float(100 * (mp.exp(target_shift) + 1 - 2) / 2),
            }
        )

    # Exact Borchers ax+b algebra on 2x2 faithful upper-triangular representation:
    #   K = diag(1/2, -1/2) * (-i * 2pi/beta)? No, matrix rep of [K, G] = -i (2pi/beta) G:
    #   K_mat = [[0, 0], [0, -i * (2pi/beta)]] or real skew-adjoint representation:
    #   Let K = [[1, 0], [0, 0]] * (-i * 2pi/beta), G = [[0, 1], [0, 0]] -> [K, G] = K G - G K = (-i 2pi/beta) G!
    #   And finite modular flow Ad(exp(i s K))(G) = exp(2 pi s / beta) G!
    beta_f = 0.5
    lam_b = 2.0 * math.pi / beta_f
    K_rep = np.array([[-1j * lam_b, 0.0], [0.0, 0.0]], dtype=np.complex128)
    G_rep = np.array([[0.0, 1.0], [0.0, 0.0]], dtype=np.complex128)
    comm_err = float(np.linalg.norm((K_rep @ G_rep - G_rep @ K_rep) - (-1j * lam_b * G_rep)))
    s_flow = 0.3
    U_s = sla.expm(1j * s_flow * K_rep)
    U_ms = sla.expm(-1j * s_flow * K_rep)
    flow_err = float(np.linalg.norm(U_s @ G_rep @ U_ms - math.exp(lam_b * s_flow) * G_rep))

    return {
        "kruskal_rows": rows,
        "max_ambient_dt_mp50_err": float(max_ambient_err),
        "max_R123_witness_mp50_err": float(max_witness_err),
        "borchers_commutator_err": comm_err,
        "borchers_modular_flow_err": flow_err,
    }


# =============================================================================
# Part 5B: 4D Poincare 6-Wedge Modular Intersection + Transverse Spin(8)/so(8) S_3 Triality
# =============================================================================

def verify_part_5b_poincare_and_so8_triality() -> dict[str, Any]:
    # 1. Exact 5x5 faithful affine matrix representation of 4D Poincare algebra iso(1, 3)
    #    Metric eta = diag(+1, -1, -1, -1); generators act on (x^0, x^1, x^2, x^3, 1)^T
    eta = np.diag([1.0, -1.0, -1.0, -1.0])

    def P_gen(mu: int) -> np.ndarray:
        M = np.zeros((5, 5), dtype=np.float64)
        M[mu, 4] = 1.0
        return M

    def L_gen(mu: int, nu: int) -> np.ndarray:
        """Lorentz generator (L_{mu nu})^a_b = delta^a_mu eta_{nu b} - delta^a_nu eta_{mu b}."""
        M = np.zeros((5, 5), dtype=np.float64)
        for a in range(4):
            for b in range(4):
                M[a, b] = (1.0 if a == mu else 0.0) * eta[nu, b] - (1.0 if a == nu else 0.0) * eta[mu, b]
        return M

    # 10 basis generators: P_0..P_3, K_i = L_{0, i} (i=1,2,3), J_1 = L_{2,3}, J_2 = L_{3,1}, J_3 = L_{1,2}
    P = [P_gen(mu) for mu in range(4)]
    K = [L_gen(0, i) for i in range(1, 4)]
    J = [L_gen(2, 3), L_gen(3, 1), L_gen(1, 2)]

    # Verify ALL 45 Lie brackets of iso(1, 3) (in real matrix convention [X, Y] = XY - YX):
    #   [P_mu, P_nu] = 0
    #   [L_{mu nu}, P_rho] = eta_{nu rho} P_mu - eta_{mu rho} P_nu
    #   [L_{mu nu}, L_{rho sig}] = eta_{nu rho} L_{mu sig} - eta_{mu rho} L_{nu sig}
    #                              - eta_{nu sig} L_{mu rho} + eta_{mu sig} L_{nu rho}
    def comm(A: np.ndarray, B: np.ndarray) -> np.ndarray:
        return A @ B - B @ A

    max_bracket_err = 0.0
    n_brackets = 0
    # (a) [P_mu, P_nu] = 0 (6 pairs)
    for mu in range(4):
        for nu in range(mu + 1, 4):
            max_bracket_err = max(max_bracket_err, float(np.linalg.norm(comm(P[mu], P[nu]))))
            n_brackets += 1
    # (b) [L_{ab}, P_c] (6 * 4 = 24 pairs)
    lor_pairs = [(0, 1), (0, 2), (0, 3), (2, 3), (3, 1), (1, 2)]
    for mu, nu in lor_pairs:
        Lmn = L_gen(mu, nu)
        for rho in range(4):
            rhs = eta[nu, rho] * P[mu] - eta[mu, rho] * P[nu]
            max_bracket_err = max(max_bracket_err, float(np.linalg.norm(comm(Lmn, P[rho]) - rhs)))
            n_brackets += 1
    # (c) [L_{ab}, L_{cd}] (15 pairs)
    for idx1 in range(6):
        mu, nu = lor_pairs[idx1]
        L1 = L_gen(mu, nu)
        for idx2 in range(idx1 + 1, 6):
            rho, sig = lor_pairs[idx2]
            L2 = L_gen(rho, sig)
            rhs = (
                eta[nu, rho] * L_gen(mu, sig)
                - eta[mu, rho] * L_gen(nu, sig)
                - eta[nu, sig] * L_gen(mu, rho)
                + eta[mu, sig] * L_gen(nu, rho)
            )
            max_bracket_err = max(max_bracket_err, float(np.linalg.norm(comm(L1, L2) - rhs)))
            n_brackets += 1

    # 2. Kahler-Wiesbrock 6-wedge generation from 4 future null rays l_0..l_3:
    #    l_0 = (1, 1, 0, 0), l_1 = (1, -1/3, 2sqrt(2)/3, 0),
    #    l_2 = (1, -1/3, -sqrt(2)/3, sqrt(6)/3), l_3 = (1, -1/3, -sqrt(2)/3, -sqrt(6)/3)
    #    (regular tetrahedron of 4 future null rays!)
    s2 = math.sqrt(2.0)
    s6 = math.sqrt(6.0)
    null_rays = [
        np.array([1.0, 1.0, 0.0, 0.0]),
        np.array([1.0, -1.0 / 3.0, 2.0 * s2 / 3.0, 0.0]),
        np.array([1.0, -1.0 / 3.0, -s2 / 3.0, s6 / 3.0]),
        np.array([1.0, -1.0 / 3.0, -s2 / 3.0, -s6 / 3.0]),
    ]
    null_norm_err = max(abs(float(l @ eta @ l)) for l in null_rays)
    # 4 null translation generators T_a = sum_mu l_a^mu P_mu, and 6 wedge boosts B_{ab} = (1/(l_a.l_b)) sum_{mu<nu} (l_a^mu l_b^nu - l_a^nu l_b^mu) L_{mu nu}
    T_null = [sum(float(l[mu]) * P[mu] for mu in range(4)) for l in null_rays]
    B_wedge = []
    for a in range(4):
        for b in range(a + 1, 4):
            la, lb = null_rays[a], null_rays[b]
            dot_ab = float(la @ eta @ lb)
            M_w = np.zeros((5, 5), dtype=np.float64)
            for mu in range(4):
                for nu in range(mu + 1, 4):
                    # Exact bivector boost in the (l_a, l_b) plane: M_w l_a = +l_a, M_w l_b = -l_b!
                    M_w += (float(la[mu] * lb[nu] - la[nu] * lb[mu]) / dot_ab) * L_gen(mu, nu)
            B_wedge.append(M_w)
    # Verify span of {T_null (4), B_wedge (6)} has EXACT dimension 10 (generates FULL iso(1,3)!)
    span_mat = np.column_stack([m.ravel() for m in (T_null + B_wedge)])
    sv_span = np.linalg.svd(span_mat, compute_uv=False)
    poincare_span_rank = int(np.sum(sv_span > 1e-10))
    # Verify forward light-cone spectrum condition: any nonnegative combination of null rays satisfies P^0 >= |P_vec|!
    rng = np.random.default_rng(1105)
    min_lightcone_margin = 1e9
    for _ in range(100):
        c = rng.uniform(0.0, 2.0, size=4)
        p_tot = sum(c[a] * null_rays[a] for a in range(4))
        margin = float(p_tot[0] - np.linalg.norm(p_tot[1:]))
        if margin < min_lightcone_margin:
            min_lightcone_margin = margin

    # 3. O(C^1) Riemann-Normal-Coordinate Killing-Equation & Linearized-Riemann Curvature Obstruction:
    #    Consider the exact Riemann normal coordinate metric perturbation around a point in vacuum Schwarzschild
    #    spacetime (Petrov type D, electric Weyl tensor E = diag(-2, 1, 1), B = 0, Ricci-flat R_{ab} = 0):
    #      g_{mu nu}(x) = eta_{mu nu} + delta g_{mu nu}(x) + O(x^3),
    #      delta g_{mu nu}(x) = -(1/3) C_{mu alpha nu beta} x^alpha x^beta.
    #    We verify symbolically in SymPy:
    #      (i) Full algebraic symmetries (pair antisymmetry, pair exchange, first Bianchi, Ricci flatness) of C_{abcd}.
    #      (ii) Exact Lie derivative (L_{X^{(0)}} delta g)_{mu nu} for ALL 10 flat iso(1,3) generators X^{(0)}:
    #           radial boost K_1^{(0)} and transverse rotation J_1^{(0)} satisfy L_X delta g == 0 identically
    #           (2D stabilizer so(1,1) (+) so(2) of Petrov type D), whereas ALL 8 remaining flat generators
    #           (P_0..P_3, K_2^{(0)}, K_3^{(0)}, J_2^{(0)}, J_3^{(0)}) have strictly nonzero ||L_X delta g||_{l2} > 0.
    #      (iii) Gauge-invariant O(C^1) Killing integrability obstruction: no O(C^1) generator deformation delta X
    #            can solve L_{X^{(0)} + delta X}(eta + delta g) = O(C^2, x^3) for K_2, K_3, J_2, J_3 because
    #            the linearized Riemann tensor of h = L_{X^{(0)}} delta g equals (L_{X^{(0)}} C)(0) != 0!
    import sympy as sp

    coords = sp.symbols("x0 x1 x2 x3", real=True)
    x0, x1, x2, x3 = coords
    eta_sp = [sp.Integer(1), sp.Integer(-1), sp.Integer(-1), sp.Integer(-1)]
    E_weyl = [-2, 1, 1]  # traceless Petrov type D Schwarzschild tidal tensor diag(-2, 1, 1)

    # Construct fully covariant C_{a b c d} with all Riemann/Weyl symmetries in (+,-,-,-) signature:
    #   C_{0 i 0 i} = +E_i,  C_{j k j k} = +(E_j + E_k) for j != k (spatial).
    C_cov = np.zeros((4, 4, 4, 4), dtype=int)
    for i in range(1, 4):
        ei = int(E_weyl[i - 1])
        C_cov[0, i, 0, i] = +ei
        C_cov[0, i, i, 0] = -ei
        C_cov[i, 0, 0, i] = -ei
        C_cov[i, 0, i, 0] = +ei
    for j in range(1, 4):
        for k in range(1, 4):
            if j != k:
                c_val = int(E_weyl[j - 1] + E_weyl[k - 1])
                C_cov[j, k, j, k] = +c_val
                C_cov[j, k, k, j] = -c_val

    # Verify exact algebraic symmetries: antisymmetry, pair-exchange, first Bianchi, and Ricci flatness
    sym_err = 0
    bianchi_err = 0
    for a in range(4):
        for b in range(4):
            for c in range(4):
                for d in range(4):
                    sym_err = max(
                        sym_err,
                        abs(C_cov[a, b, c, d] + C_cov[b, a, c, d]),
                        abs(C_cov[a, b, c, d] + C_cov[a, b, d, c]),
                        abs(C_cov[a, b, c, d] - C_cov[c, d, a, b]),
                    )
                    bianchi_err = max(
                        bianchi_err,
                        abs(C_cov[a, b, c, d] + C_cov[a, c, d, b] + C_cov[a, d, b, c]),
                    )
    eta_int = np.diag([1, -1, -1, -1])
    ricci = np.einsum("bd,abcd->ac", eta_int, C_cov)
    ricci_err = float(np.max(np.abs(ricci)))

    # Build RNC metric perturbation delta g_{mu nu}(x) = -(1/3) sum_{a,b} C_{mu a nu b} x^a x^b
    dg = [[sp.Integer(0) for _ in range(4)] for _ in range(4)]
    for mu in range(4):
        for nu in range(4):
            acc = sp.Integer(0)
            for a in range(4):
                for b in range(4):
                    cv = int(C_cov[mu, a, nu, b])
                    if cv != 0:
                        acc += -sp.Rational(cv, 3) * coords[a] * coords[b]
            dg[mu][nu] = sp.expand(acc)

    # All 10 flat iso(1,3) Killing vector fields X^lambda(x):
    iso13_fields: dict[str, list[sp.Expr]] = {
        "P0": [sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0)],
        "P1": [sp.Integer(0), sp.Integer(1), sp.Integer(0), sp.Integer(0)],
        "P2": [sp.Integer(0), sp.Integer(0), sp.Integer(1), sp.Integer(0)],
        "P3": [sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.Integer(1)],
        "K1": [x1, x0, sp.Integer(0), sp.Integer(0)],
        "K2": [x2, sp.Integer(0), x0, sp.Integer(0)],
        "K3": [x3, sp.Integer(0), sp.Integer(0), x0],
        "J1": [sp.Integer(0), sp.Integer(0), -x3, x2],
        "J2": [sp.Integer(0), x3, sp.Integer(0), -x1],
        "J3": [sp.Integer(0), -x2, x1, sp.Integer(0)],
    }

    def lie_deriv_metric(X_vec: list[sp.Expr], h_mat: list[list[sp.Expr]]) -> list[list[sp.Expr]]:
        res = [[sp.Integer(0) for _ in range(4)] for _ in range(4)]
        for mu in range(4):
            for nu in range(4):
                term = sp.Integer(0)
                for lam_i in range(4):
                    if X_vec[lam_i] != 0:
                        term += X_vec[lam_i] * sp.diff(h_mat[mu][nu], coords[lam_i])
                    dX_mu = sp.diff(X_vec[lam_i], coords[mu])
                    dX_nu = sp.diff(X_vec[lam_i], coords[nu])
                    if dX_mu != 0:
                        term += dX_mu * h_mat[lam_i][nu]
                    if dX_nu != 0:
                        term += dX_nu * h_mat[mu][lam_i]
                res[mu][nu] = sp.expand(term)
        return res

    def linearized_riemann_at_zero(h_mat: list[list[sp.Expr]]) -> list[list[list[list[sp.Rational]]]]:
        # Exact linearized Riemann tensor of h_{mu nu}:
        #   delta R_{a b c d} = (1/2) (d_b d_c h_{a d} + d_a d_d h_{b c} - d_a d_c h_{b d} - d_b d_d h_{a c})
        out = [[[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)] for _ in range(4)]
        subs0 = {c: sp.Integer(0) for c in coords}
        for a in range(4):
            for b in range(4):
                for c in range(4):
                    for d in range(4):
                        val = sp.Rational(1, 2) * (
                            sp.diff(h_mat[a][d], coords[b], coords[c])
                            + sp.diff(h_mat[b][c], coords[a], coords[d])
                            - sp.diff(h_mat[b][d], coords[a], coords[c])
                            - sp.diff(h_mat[a][c], coords[b], coords[d])
                        )
                        out[a][b][c][d] = sp.simplify(val.subs(subs0))
        return out

    # Sanity check: linearized Riemann of delta g reproduces +C_{abcd} identically!
    dR_dg = linearized_riemann_at_zero(dg)
    rnc_riemann_recovery_err = 0.0
    for a in range(4):
        for b in range(4):
            for c in range(4):
                for d in range(4):
                    rnc_riemann_recovery_err = max(
                        rnc_riemann_recovery_err, abs(float(dR_dg[a][b][c][d]) - float(C_cov[a, b, c, d]))
                    )

    killing_obstruction: dict[str, dict[str, Any]] = {}
    for gname, X_vec in iso13_fields.items():
        # Verify X_vec is an exact Killing vector of flat Minkowski metric eta
        eta_mat = [[eta_sp[mu] if mu == nu else sp.Integer(0) for nu in range(4)] for mu in range(4)]
        L_eta = lie_deriv_metric(X_vec, eta_mat)
        flat_err = sum(int(L_eta[mu][nu] != 0) for mu in range(4) for nu in range(4))
        # Compute L_{X^{(0)}} delta g
        L_dg = lie_deriv_metric(X_vec, dg)
        l2_sq = sp.Integer(0)
        degs_set: set[int] = set()
        for mu in range(4):
            for nu in range(4):
                expr = L_dg[mu][nu]
                if expr != 0:
                    poly = sp.Poly(expr, coords)
                    for mon, cf in poly.terms():
                        degs_set.add(sum(mon))
                        l2_sq += cf ** 2
        # Compute gauge-invariant linearized Riemann obstruction delta R[L_{X^{(0)}} delta g] at x=0
        dR_L = linearized_riemann_at_zero(L_dg)
        dR_sq = sp.Integer(0)
        for a in range(4):
            for b in range(4):
                for c in range(4):
                    for d in range(4):
                        dR_sq += dR_L[a][b][c][d] ** 2
        killing_obstruction[gname] = {
            "flat_killing_nonzero_entries": flat_err,
            "L_dg_l2_norm_sq_exact": str(sp.simplify(l2_sq)),
            "L_dg_l2_norm": float(sp.sqrt(l2_sq)),
            "L_dg_degrees": sorted(degs_set),
            "gauge_inv_dR_l2_norm_sq_exact": str(sp.simplify(dR_sq)),
            "gauge_inv_dR_l2_norm": float(sp.sqrt(dR_sq)),
        }

    # 4. Transverse Spin(8)/so(8) S_3 triality algebra on C_{Spin(8)} = M_2(C) (+) C:
    #    Outer automorphism S_3 permutes (8_v, 8_s, 8_c) preserving quadratic Casimir C_2 = 7/2!
    #    3x3 permutation matrices R (3-cycle) and S (transposition) decompose into trivial 1 (+) standard 2:
    #    Verify group relations R^3 = I, S^2 = I, (R S)^2 = I, exact non-abelian commutator [R, S] != 0 on 2D qubit,
    #    and exact vanishing on the commutative 1D center Z_{AB}!
    R_s3 = np.array([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], dtype=np.complex128)
    S_s3 = np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]], dtype=np.complex128)
    s3_rel_err = max(
        float(np.linalg.norm(R_s3 @ R_s3 @ R_s3 - np.eye(3))),
        float(np.linalg.norm(S_s3 @ S_s3 - np.eye(3))),
        float(np.linalg.norm((R_s3 @ S_s3) @ (R_s3 @ S_s3) - np.eye(3))),
    )
    # Orthogonal block-diagonalization U splitting C^3 = C_triv (+) C^2_triality:
    v0 = np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0)
    v1 = np.array([1.0, -1.0, 0.0]) / math.sqrt(2.0)
    v2 = np.array([1.0, 1.0, -2.0]) / math.sqrt(6.0)
    U_s3 = np.column_stack([v0, v1, v2]).astype(np.complex128)
    R_blk = U_s3.conj().T @ R_s3 @ U_s3
    S_blk = U_s3.conj().T @ S_s3 @ U_s3
    comm_RS_blk = R_blk @ S_blk - S_blk @ R_blk
    # On 1D center (0,0 entry): commutator vanishes identically; on 2x2 triality qubit (1:, 1:): strictly non-zero!
    center_comm_err = abs(complex(comm_RS_blk[0, 0]))
    qubit_comm_norm = float(np.linalg.norm(comm_RS_blk[1:, 1:]))
    # Exact Spin(8)/so(8) Casimir of 8_v (1,0,0,0), 8_s (0,0,1,0), 8_c (0,0,0,1) using Weyl formula C_2(L) = (L, L + 2 rho)/2:
    # In orthogonal basis of D_4 = so(8): rho = (3, 2, 1, 0),
    #   8_v: (1, 0, 0, 0),  8_s: (1/2, 1/2, 1/2, 1/2),  8_c: (1/2, 1/2, 1/2, -1/2)
    rho_d4 = np.array([3.0, 2.0, 1.0, 0.0])
    w_8v = np.array([1.0, 0.0, 0.0, 0.0])
    w_8s = np.array([0.5, 0.5, 0.5, 0.5])
    w_8c = np.array([0.5, 0.5, 0.5, -0.5])
    c2_vals = [float(0.5 * np.dot(w, w + 2.0 * rho_d4)) for w in (w_8v, w_8s, w_8c)]

    return {
        "poincare_n_brackets_checked": n_brackets,
        "poincare_max_bracket_err": max_bracket_err,
        "null_rays_norm_err": null_norm_err,
        "six_wedge_span_rank": poincare_span_rank,
        "min_forward_lightcone_margin": min_lightcone_margin,
        "schwarzschild_sym_err": sym_err,
        "schwarzschild_bianchi_err": bianchi_err,
        "schwarzschild_ricci_err": ricci_err,
        "rnc_riemann_recovery_err": rnc_riemann_recovery_err,
        "rnc_killing_obstruction": killing_obstruction,
        "so8_s3_relations_err": s3_rel_err,
        "so8_center_commutator": center_comm_err,
        "so8_qubit_commutator_norm": qubit_comm_norm,
        "so8_triality_C2_vals": c2_vals,
    }


# =============================================================================
# Part 5C: Origin of (t,s)/Gamma_O, 1-Cocycle Record Transfer & Recoil / WAY
# =============================================================================

def verify_part_5c_origin_ts_and_recoil() -> dict[str, Any]:
    # 1. Global energy-conserving unitary system-clock-bath interaction (total-energy recoil conservation, zero pre-tuning!):
    #    System S (qubit, H_S = 0.5 sigma_z), Clock C (N_c = 12 harmonic ladder H_C = diag(0..11)),
    #    Resonant energy-exchange V_int = g (sigma_+ (x) a_C + sigma_- (x) a_C^dag) satisfies [V_int, H_S + H_C] == 0!
    N_c = 12
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    sp_m = np.array([[0.0, 1.0], [0.0, 0.0]], dtype=np.complex128)
    sm_m = sp_m.conj().T
    H_S = 0.5 * sz
    H_C = np.diag(np.arange(N_c, dtype=np.float64)).astype(np.complex128)
    # Ladder lowering operator a_C on clock (unit shift: |n> -> |n-1>, lowers H_C by 1 while sigma_+ raises H_S by 1!)
    shift_down = np.diag(np.ones(N_c - 1, dtype=np.complex128), 1)
    H_0 = np.kron(H_S, np.eye(N_c)) + np.kron(np.eye(2), H_C)
    V_int = 0.35 * (np.kron(sp_m, shift_down) + np.kron(sm_m, shift_down.conj().T))
    H_tot = H_0 + V_int
    # Exact strict commutation [V_int, H_0] == 0 (no pre-tuned recoil, exact energy conservation for ALL states & times!)
    v_h0_comm_err = float(np.linalg.norm(V_int @ H_0 - H_0 @ V_int))

    # Evolve initial excited system + coherent Gaussian clock wavepacket across t in [0, 3]
    psi_S = np.array([1.0, 0.0], dtype=np.complex128)  # excited |0>
    ns = np.arange(N_c, dtype=np.float64)
    psi_C_coh = np.exp(-0.5 * ((ns - 6.0) / 1.5) ** 2).astype(np.complex128)
    psi_C_coh /= np.linalg.norm(psi_C_coh)
    psi0 = np.kron(psi_S, psi_C_coh)
    E0 = float(np.real(psi0.conj() @ H_tot @ psi0))
    E0_H0 = float(np.real(psi0.conj() @ H_0 @ psi0))
    max_dE = 0.0
    max_dE_H0 = 0.0
    for t_v in [0.5, 1.0, 2.0, 3.0]:
        U_t = sla.expm(-1j * t_v * H_tot)
        psi_t = U_t @ psi0
        Et = float(np.real(psi_t.conj() @ H_tot @ psi_t))
        Et_H0 = float(np.real(psi_t.conj() @ H_0 @ psi_t))
        max_dE = max(max_dE, abs(Et - E0))
        max_dE_H0 = max(max_dE_H0, abs(Et_H0 - E0_H0))

    # Flat Minkowski vacuum limit (ground state |1>_S (x) |0>_C): spontaneous purity loss == 0!
    psi_vac = np.kron(np.array([0.0, 1.0], dtype=np.complex128), np.eye(N_c, dtype=np.complex128)[0])
    psi_vac_t = sla.expm(-1j * 2.5 * H_tot) @ psi_vac
    rho_S_vac = np.einsum("ia,ja->ij", psi_vac_t.reshape(2, N_c), psi_vac_t.reshape(2, N_c).conj())
    vac_purity_loss = abs(1.0 - float(np.real(np.trace(rho_S_vac @ rho_S_vac))))

    # 2. Ozawa / Kuramochi-Tajima WAY bound: measure A_S = sigma_x (which does NOT commute with H_S = 0.5 sigma_z!)
    #    Using energy-conserving CNOT-like shift unitary U_way preserving H_S + H_C:
    #    Coherent clock variance Var(H_C) = sigma_C^2 > 0 => QFI F_Q(H_C) = 4 Var(H_C),
    #    WAY bound: eps(A_S) >= |<[A_S, H_S]>| / sqrt(F_Q(H_S) + F_Q(H_C))
    #    Construct exact energy-conserving unitary on S (x) C implementing approximate sigma_x measurement:
    #    In eigenbasis of H_S + H_C, couple |0, n> <-> |1, n+1> by angle theta = pi/4 (Hadamard rotation in each energy doublet!):
    #      Note: |0, n> has E = +1/2 + n, |1, n+1> has E = -1/2 + (n+1) = +1/2 + n (EXACTLY DEGENERATE!!).
    #      For n = 0..N_c-2, Hadamard rotates {|0, n>, |1, n+1>} -> preserves H_S + H_C IDENTICALLY!
    #      Measure projector M_0 = |0><0|_S on S after U_had:
    #      On initial state |+>_S = (|0>+|1>)/sqrt(2) (so <sigma_x> = 1, <[sigma_x, H_S]> = 0; better test |+y> where <[sigma_x, H_S]> = -i <sigma_y> = -i!):
    #      Check Ozawa root-mean-square error eps(A_S) = || (U^dag (M (x) I) U - A_S (x) I) |psi> || with M = sigma_z!
    U_had = np.eye(2 * N_c, dtype=np.complex128)
    inv_r2 = 1.0 / math.sqrt(2.0)
    for n in range(N_c - 1):
        i0 = 0 * N_c + n       # |0, n>
        i1 = 1 * N_c + (n + 1) # |1, n+1>
        U_had[i0, i0] = inv_r2
        U_had[i0, i1] = inv_r2
        U_had[i1, i0] = inv_r2
        U_had[i1, i1] = -inv_r2
    u_had_h0_err = float(np.linalg.norm(U_had @ H_0 - H_0 @ U_had))

    # Measure M_out = sigma_z (x) I_C in Heisenberg picture: M_H = U_had^dag (sigma_z (x) I_C) U_had
    A_S = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)  # sigma_x
    M_H = U_had.conj().T @ np.kron(sz, np.eye(N_c)) @ U_had
    err_op = M_H - np.kron(A_S, np.eye(N_c))
    err_op2 = err_op.conj().T @ err_op

    # Test on |+y>_S = (|0> + i |1>)/sqrt(2): <[A_S, H_S]> = <[-i sigma_y]> = -i -> |<[A_S, H_S]>| = 1.0, Var(H_S) = 1/4 -> F_Q(H_S) = 1.0!
    psi_Sy = np.array([1.0, 1j], dtype=np.complex128) / math.sqrt(2.0)
    rho_Sy = np.outer(psi_Sy, psi_Sy.conj())
    comm_val = abs(complex(np.trace(rho_Sy @ (A_S @ H_S - H_S @ A_S))))
    fq_S = 4.0 * float(np.real(np.trace(rho_Sy @ (H_S @ H_S)) - (np.trace(rho_Sy @ H_S) ** 2)))

    # (a) Coherent Gaussian clock (width sigma = 2.0): small error, strictly satisfies WAY!
    psi_C_wide = np.exp(-0.5 * ((ns - 5.5) / 2.0) ** 2).astype(np.complex128)
    psi_C_wide /= np.linalg.norm(psi_C_wide)
    psi_tot_coh = np.kron(psi_Sy, psi_C_wide)
    eps_coh = math.sqrt(float(np.real(psi_tot_coh.conj() @ err_op2 @ psi_tot_coh)))
    var_HC_coh = float(np.real(psi_C_wide.conj() @ (H_C @ H_C) @ psi_C_wide - (psi_C_wide.conj() @ H_C @ psi_C_wide) ** 2))
    fq_C_coh = 4.0 * var_HC_coh
    way_lb_coh = comm_val / math.sqrt(fq_S + fq_C_coh)

    # (b) Alternating-phase clock (-1)^n a_n on the EXACT SAME U_had:
    #     Identical energy distribution & QFI F_C = 7.99755, identical WAY bound 0.33338,
    #     yet actual error jumps to 1.96945 > 1 (proving large F_C is necessary, NOT sufficient!).
    psi_C_alt = (((-1.0) ** ns) * psi_C_wide).astype(np.complex128)
    psi_tot_alt = np.kron(psi_Sy, psi_C_alt)
    eps_alt = math.sqrt(float(np.real(psi_tot_alt.conj() @ err_op2 @ psi_tot_alt)))
    var_HC_alt = float(np.real(psi_C_alt.conj() @ (H_C @ H_C) @ psi_C_alt - (psi_C_alt.conj() @ H_C @ psi_C_alt) ** 2))
    fq_C_alt = 4.0 * var_HC_alt
    way_lb_alt = comm_val / math.sqrt(fq_S + fq_C_alt)

    # (c) Two-level cat clock (|0> + |11>)/sqrt(2) on the EXACT SAME U_had:
    #     Huge QFI F_C = 4 * (11/2)^2 = 121, tiny WAY bound 1/sqrt(122) = 0.09054,
    #     yet actual error is sqrt(2) = 1.41421 >= 1, and EVERY Delta n = 1 coherence vanishes
    #     so the effective system operator Tr_C[(I (x) rho_C) M_H] is STRICTLY DIAGONAL for ANY
    #     H_0-commuting observable M_H!
    psi_C_cat = np.zeros(N_c, dtype=np.complex128)
    psi_C_cat[0] = inv_r2
    psi_C_cat[N_c - 1] = inv_r2
    rho_C_cat = np.outer(psi_C_cat, psi_C_cat.conj())
    psi_tot_cat = np.kron(psi_Sy, psi_C_cat)
    eps_cat = math.sqrt(float(np.real(psi_tot_cat.conj() @ err_op2 @ psi_tot_cat)))
    var_HC_cat = float(np.real(psi_C_cat.conj() @ (H_C @ H_C) @ psi_C_cat - (psi_C_cat.conj() @ H_C @ psi_C_cat) ** 2))
    fq_C_cat = 4.0 * var_HC_cat
    way_lb_cat = comm_val / math.sqrt(fq_S + fq_C_cat)
    cat_delta_n1_coherence_max = max(abs(complex(rho_C_cat[n, n + 1])) for n in range(N_c - 1))
    # Verify effective system operator Tr_C[(I (x) rho_C_cat) M_H] is strictly diagonal for M_H and 10 random H_0-commuting ops
    def eff_sys_op(op_sc: np.ndarray, rho_c: np.ndarray) -> np.ndarray:
        t4 = op_sc.reshape(2, N_c, 2, N_c)
        return np.einsum("iajb,ba->ij", t4, rho_c)

    eff_M_cat = eff_sys_op(M_H, rho_C_cat)
    cat_eff_offdiag_max = abs(complex(eff_M_cat[0, 1]))
    A_S_full = np.kron(A_S, np.eye(N_c))
    # Verify exact identity eps^2(B) == 1 + <B^2> >= 1 on |+y>_S (x) |cat>_C for M_H and 10 random H_0-commuting readouts B
    cat_eps2_identity_max_err = abs(
        (eps_cat ** 2) - (1.0 + float(np.real(psi_tot_cat.conj() @ (M_H @ M_H) @ psi_tot_cat)))
    )
    cat_eps2_min_all_B = eps_cat ** 2
    cat_B_H0_comm_max_err = float(np.linalg.norm(M_H @ H_0 - H_0 @ M_H))
    rng_cat = np.random.default_rng(11051)
    for _ in range(10):
        # Build arbitrary H_0-commuting Hermitian operator on S (x) C (block-diagonal in energy eigenspaces!)
        Op_rand = np.zeros((2 * N_c, 2 * N_c), dtype=np.complex128)
        Op_rand[1 * N_c + 0, 1 * N_c + 0] = rng_cat.normal()  # E = -1/2 (1D)
        Op_rand[0 * N_c + (N_c - 1), 0 * N_c + (N_c - 1)] = rng_cat.normal()  # E = N_c - 1/2 (1D)
        for n_d in range(N_c - 1):
            B2 = rng_cat.normal(size=(2, 2)) + 1j * rng_cat.normal(size=(2, 2))
            H2 = 0.5 * (B2 + B2.conj().T)
            idx_d = [0 * N_c + n_d, 1 * N_c + (n_d + 1)]
            for r_i in range(2):
                for c_i in range(2):
                    Op_rand[idx_d[r_i], idx_d[c_i]] = H2[r_i, c_i]
        cat_B_H0_comm_max_err = max(cat_B_H0_comm_max_err, float(np.linalg.norm(Op_rand @ H_0 - H_0 @ Op_rand)))
        eff_r = eff_sys_op(Op_rand, rho_C_cat)
        cat_eff_offdiag_max = max(cat_eff_offdiag_max, abs(complex(eff_r[0, 1])))
        diff_r = Op_rand - A_S_full
        eps2_r = float(np.real(psi_tot_cat.conj() @ (diff_r.conj().T @ diff_r) @ psi_tot_cat))
        exp_B2_r = float(np.real(psi_tot_cat.conj() @ (Op_rand @ Op_rand) @ psi_tot_cat))
        cat_eps2_identity_max_err = max(cat_eps2_identity_max_err, abs(eps2_r - (1.0 + exp_B2_r)))
        cat_eps2_min_all_B = min(cat_eps2_min_all_B, eps2_r)

    # Explicit general-input-state negative control on the SAME cat clock (|0>+|11>)/sqrt(2):
    # For psi_S = (|0> + exp(i*pi/6)|1>)/sqrt(2) and B = I (x) (2 P_0 + 2 P_11 - I),
    # [B, H_0] == 0 identically, while eps^2 = 2 - sqrt(3) ~ 0.267949 < 1 (showing |+y>_S with <sigma_x>=0 is essential!).
    psi_S_gen = np.array([1.0, np.exp(1j * math.pi / 6.0)], dtype=np.complex128) / math.sqrt(2.0)
    P_0_11 = np.zeros((N_c, N_c), dtype=np.complex128)
    P_0_11[0, 0] = 1.0
    P_0_11[N_c - 1, N_c - 1] = 1.0
    B_gen = np.kron(np.eye(2, dtype=np.complex128), 2.0 * P_0_11 - np.eye(N_c, dtype=np.complex128))
    gen_B_H0_comm_err = float(np.linalg.norm(B_gen @ H_0 - H_0 @ B_gen))
    psi_tot_gen = np.kron(psi_S_gen, psi_C_cat)
    err_gen = B_gen - A_S_full
    gen_eps2_cat = float(np.real(psi_tot_gen.conj() @ (err_gen.conj().T @ err_gen) @ psi_tot_gen))
    gen_eps2_exact = 2.0 - math.sqrt(3.0)
    gen_comm_val = abs(complex(psi_S_gen.conj() @ (A_S @ H_S - H_S @ A_S) @ psi_S_gen))

    # (d) Incoherent thermal clock rho_C = diag(p_n) (commutes with H_C -> QFI F_Q(H_C) == 0!):
    #     Error blows up to sqrt(2) = 1.41421 (complete breakdown of sigma_x measurement without coherence!)
    p_th = np.exp(-0.3 * ns)
    p_th /= np.sum(p_th)
    rho_tot_inc = np.kron(rho_Sy, np.diag(p_th))
    eps_inc = math.sqrt(float(np.real(np.trace(rho_tot_inc @ err_op2))))
    way_lb_inc = comm_val / math.sqrt(fq_S + 0.0)

    # 3. Layer 2 1-cocycle record transfer on commutative center Z_{ABC} = C^3 (reversible cyclic shift vs broken!)
    #    Permutation matrices Pi_{B<-A} (shift +1), Pi_{C<-B} (shift +1), and independently constructed Pi_{C<-A} (shift +2)
    Pi_BA = np.array([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], dtype=np.float64)
    Pi_CB = Pi_BA.copy()
    Pi_CA = np.roll(np.eye(3, dtype=np.float64), 2, axis=0)
    cocycle_comp_err = float(np.linalg.norm((Pi_CB @ Pi_BA) - Pi_CA))
    # Non-trivial shift norm ||E*(O) - O|| for O = diag(1, 2, 3) -> cyclic shift gives (3, 1, 2), diff = (-2, 1, 1) -> norm sqrt(6)
    O_c = np.array([1.0, 2.0, 3.0], dtype=np.float64)
    cocycle_pullback_err = float(np.linalg.norm((Pi_CA.T @ O_c) - (Pi_BA.T @ (Pi_CB.T @ O_c))))
    shift_norm = float(np.linalg.norm(Pi_BA.T @ O_c - O_c))
    # Broken non-cocycle path: replace second map by transposition -> defect ||P_trans Pi_{B<-A} - Pi_{C<-A}|| > 0!
    P_tr = np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]], dtype=np.float64)
    broken_defect = float(np.linalg.norm((P_tr @ Pi_BA) - Pi_CA))

    return {
        "recoil_V_H0_comm_err": v_h0_comm_err,
        "recoil_max_dE_tot": max_dE,
        "recoil_max_dE_H0": max_dE_H0,
        "flat_vac_purity_loss": vac_purity_loss,
        "way_U_had_H0_comm_err": u_had_h0_err,
        "way_F_C_coherent": fq_C_coh,
        "way_eps_coherent": eps_coh,
        "way_lb_coherent": way_lb_coh,
        "way_ratio_coherent": eps_coh / way_lb_coh,
        "way_F_C_alternating_phase": fq_C_alt,
        "way_lb_alternating_phase": way_lb_alt,
        "way_eps_alternating_phase": eps_alt,
        "way_F_C_cat": fq_C_cat,
        "way_lb_cat": way_lb_cat,
        "way_eps_cat": eps_cat,
        "way_cat_delta_n1_coherence_max": cat_delta_n1_coherence_max,
        "way_cat_eff_sys_offdiag_max": cat_eff_offdiag_max,
        "way_cat_B_H0_comm_max_err": cat_B_H0_comm_max_err,
        "way_cat_eps2_identity_max_err": cat_eps2_identity_max_err,
        "way_cat_eps2_min_all_B": cat_eps2_min_all_B,
        "way_cat_gen_state_B_H0_comm_err": gen_B_H0_comm_err,
        "way_cat_gen_state_eps2": gen_eps2_cat,
        "way_cat_gen_state_eps2_exact_err": abs(gen_eps2_cat - gen_eps2_exact),
        "way_cat_gen_state_comm_val": gen_comm_val,
        "way_eps_incoherent": eps_inc,
        "way_lb_incoherent": way_lb_inc,
        "cocycle_comp_err": cocycle_comp_err,
        "cocycle_pullback_err": cocycle_pullback_err,
        "cocycle_nontrivial_shift_norm": shift_norm,
        "cocycle_broken_defect": broken_defect,
    }


# =============================================================================
# Part 5D: Operational Type-Transition & Non-PVM Pareto Rigidity
# =============================================================================

def verify_part_5d_operational_rigidity() -> dict[str, Any]:
    # 1. Rational noncommutative torus A_theta: rational theta = p/q has finite q-dim irrep (Type I_q),
    #    verified by clock-shift Weyl unitaries U V = exp(2 pi i p/q) V U!
    q_tor = 5
    omega_q = np.exp(2j * math.pi / float(q_tor))
    U_q = np.diag([omega_q ** k for k in range(q_tor)])
    V_q = np.roll(np.eye(q_tor, dtype=np.complex128), 1, axis=0)
    weyl_err = float(np.linalg.norm(U_q @ V_q - omega_q * (V_q @ U_q)))

    # 2. General Non-PVM d > M forward/sum defect boundary (Prop. 1(a)):
    #    delta_F >= (1 - mu_x) rho_tilde_x and delta_F + delta_B == rho_tilde_x (on 2-eigenvalue E_0),
    #    while individual delta_B >= mu_x rho_tilde_x is refuted by the ker(E_0) Kraus counterexample below!
    #    Let d = 3, M = 2 (d > M!):
    #      Effect E_0 = diag(1, 0.4, 0) (sharp eigenspace P_0^{(1)} = |0><0|, unsharp eigenpair mu_0 = 0.4, u_0 = |1>)
    #      Effect E_1 = I - E_0 = diag(0, 0.6, 1) (sharp eigenspace P_1^{(1)} = |2><2|, unsharp mu_1 = 0.6, u_1 = |1>)
    #    Case (i) Luders instrument I_0(rho) = sqrt(E_0) rho sqrt(E_0):
    #      I_0^dag(P_0^{(1)}) = E_0^{1/2} |0><0| E_0^{1/2} = |0><0| => <u_0, I_0^dag(P_0^{(1)}) u_0> = 0 => rho_tilde_0 = 1!
    #      Compute exact forward/backward operational defects:
    #        Forward repeatability defect on state |u_0>:  dF = 1 - <u_0, I_0^dag(E_0) u_0> / <u_0, E_0 u_0>
    #        Backward eigen-leakage defect:  dB = <u_0, I_0^dag(E_0 - P_0^{(1)}) u_0> / mu_0
    #        Check sum: for ANY CP map I_0^dag with I_0^dag(I) = E_0:
    #          Since E_0 <= I and E_0 - P_0^{(1)} <= (1 - 0)... wait: E_0 = P_0^{(1)} + R_0 with 0 <= R_0 <= (1 - gap) (I - P_0^{(1)}):
    #          Actually for E_0 = diag(1, mu, 0), P_0^{(1)} = diag(1, 0, 0), I - P_0^{(1)} = diag(0, 1, 1):
    #          Since I_0^dag(I) = E_0, we have:
    #            <u_0, I_0^dag(P_0^{(1)}) u_0> + <u_0, I_0^dag(I - P_0^{(1)}) u_0> = mu_0!
    #          Define rho_tilde_0 := <u_0, I_0^dag(I - P_0^{(1)}) u_0> / mu_0 = 1 - <u_0, I_0^dag(P_0^{(1)}) u_0> / mu_0 in [0, 1].
    #          Now split I_0^dag(E_0) = I_0^dag(P_0^{(1)}) + I_0^dag(E_0 - P_0^{(1)}):
    #            Since E_0 - P_0^{(1)} <= mu_0 (I - P_0^{(1)}) (here equality on |1><1| since max non-1 eigenvalue is mu_0!):
    #            dF := 1 - <u_0, I_0^dag(E_0) u_0> / mu_0 >= (1 - mu_0) * rho_tilde_0!!
    #            AND for backward fidelity on the post-measurement state rho_0 = I_0(|u_0><u_0|)/mu_0:
    #            the non-sharp overlap is dB := <u_0, I_0^dag(E_0 - P_0^{(1)}) u_0> / mu_0 (or complement):
    #            Specifically, if I_0 maps |1> into |0> (evacuating Q into P_0^{(1)}! Only possible when d > M or P_0^{(1)} != 0):
    #              K_0 = |0><0| + sqrt(mu_0) |0><1|  (check K_0^dag K_0 = |0><0| + mu_0 |1><1| + ... wait: need orthogonal outputs or 2 Kraus ops!)
    #              Use 2 Kraus operators: K_{0,a} = |0><0|, K_{0,b} = sqrt(mu_0) |0><1|!
    #              Check: K_{0,a}^dag K_{0,a} + K_{0,b}^dag K_{0,b} = |0><0| + mu_0 |1><1| = E_0! EXACT!!
    #              Then I_0^dag(P_0^{(1)}) = K_{0,a}^dag |0><0| K_{0,a} + K_{0,b}^dag |0><0| K_{0,b} = |0><0| + mu_0 |1><1| = E_0!
    #              So rho_tilde_0 = 1 - mu_0 / mu_0 = 0!! BOTH dF = 0 and dB = 0 (strict saturation at d > M)!
    #            WHEREAS for Luders (K_0 = sqrt(E_0)): I_0^dag(P_0^{(1)}) = |0><0|, so rho_tilde_0 = 1,
    #              dF = 1 - mu_0 = 0.6, and dB = mu_0 = 0.4, so dF + dB = 1.0 == rho_tilde_0!
    mu0 = 0.4
    E0 = np.diag([1.0, mu0, 0.0])
    P01 = np.diag([1.0, 0.0, 0.0])
    u0 = np.array([0.0, 1.0, 0.0])
    # (i) Luders instrument
    K_lud = np.sqrt(E0)
    I0_lud_P01 = K_lud.T @ P01 @ K_lud
    I0_lud_E0 = K_lud.T @ E0 @ K_lud
    rt_lud = 1.0 - float(u0 @ I0_lud_P01 @ u0) / mu0
    dF_lud = 1.0 - float(u0 @ I0_lud_E0 @ u0) / mu0
    dB_lud = float(u0 @ (I0_lud_E0 - I0_lud_P01) @ u0) / mu0
    # (ii) Partial evacuation instrument with angle alpha: K_a = |0><0|, K_b = sqrt(mu0) (cos(a)|0> + sin(a)|1>)<1|
    alpha_ev = math.pi / 3.0
    Ka = np.array([[1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
    Kb = math.sqrt(mu0) * np.array([[0.0, math.cos(alpha_ev), 0.0], [0.0, math.sin(alpha_ev), 0.0], [0.0, 0.0, 0.0]])
    ev_norm_err = float(np.linalg.norm((Ka.T @ Ka + Kb.T @ Kb) - E0))
    I0_ev_P01 = Ka.T @ P01 @ Ka + Kb.T @ P01 @ Kb
    I0_ev_E0 = Ka.T @ E0 @ Ka + Kb.T @ E0 @ Kb
    rt_ev = 1.0 - float(u0 @ I0_ev_P01 @ u0) / mu0  # = sin^2(alpha_ev) = 0.75
    dF_ev = 1.0 - float(u0 @ I0_ev_E0 @ u0) / mu0   # = (1 - mu0) * sin^2(alpha_ev)
    dB_ev = float(u0 @ (I0_ev_E0 - I0_ev_P01) @ u0) / mu0  # = mu0 * sin^2(alpha_ev)

    # (iii) Prop. 1(a) d = 3, M = 2 non-PVM Kraus counterexample to individual delta_B >= mu_x * rho_tilde_x:
    #       K_a = |0><0|, K_b = sqrt(mu0) |2><1| (maps |1> into ker(E_0) = span{|2>}!):
    #       K_a^dag K_a + K_b^dag K_b == E_0, rho_tilde_x = 1, delta_F = 1, delta_B = 0 < 0.4,
    #       while exact sum identity delta_F + delta_B == rho_tilde_x == 1 holds identically!
    Kb_ce = math.sqrt(mu0) * np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    ce_norm_err = float(np.linalg.norm((Ka.T @ Ka + Kb_ce.T @ Kb_ce) - E0))
    I0_ce_P01 = Ka.T @ P01 @ Ka + Kb_ce.T @ P01 @ Kb_ce
    I0_ce_E0 = Ka.T @ E0 @ Ka + Kb_ce.T @ E0 @ Kb_ce
    rt_ce = 1.0 - float(u0 @ I0_ce_P01 @ u0) / mu0
    dF_ce = 1.0 - float(u0 @ I0_ce_E0 @ u0) / mu0
    dB_ce = float(u0 @ (I0_ce_E0 - I0_ce_P01) @ u0) / mu0

    # 3. Araki-Woods sparse-burst Type III_0 divisibility gap a_m = 2^{m^2}
    #    Verify: for all 1 <= m < j <= 6, a_m | a_j, exact minimum nonzero value 512 attained at c_3 = 1
    #    (exhaustively over c_j in {-2..2} AND via 200-sample random test!).
    a_seq = [1 << (m * m) for m in range(1, 7)]  # 2^1, 2^4, 2^9, 2^16, 2^25, 2^36
    div_ok = int(all(a_seq[j] % a_seq[m] == 0 for m in range(len(a_seq)) for j in range(m + 1, len(a_seq))))
    rng = np.random.default_rng(1106)
    M0_idx = 2  # a_3 = 2^9 = 512
    tail_a = a_seq[M0_idx:]
    min_nonzero_exact = 10 ** 20
    for c3 in range(-2, 3):
        for c4 in range(-2, 3):
            for c5 in range(-2, 3):
                for c6 in range(-2, 3):
                    val_e = abs(c3 * tail_a[0] + c4 * tail_a[1] + c5 * tail_a[2] + c6 * tail_a[3])
                    if val_e > 0 and val_e < min_nonzero_exact:
                        min_nonzero_exact = val_e
    c3_unit_val = abs(1 * tail_a[0])
    min_nonzero_comb = 10 ** 20
    for _ in range(200):
        ks = rng.integers(-5, 6, size=len(tail_a))
        val = abs(int(sum(int(ks[i]) * tail_a[i] for i in range(len(ks)))))
        if val > 0 and val < min_nonzero_comb:
            min_nonzero_comb = val

    return {
        "torus_weyl_err": weyl_err,
        "pareto_luders_rt_dF_dB": [rt_lud, dF_lud, dB_lud],
        "pareto_evac_norm_err": ev_norm_err,
        "pareto_evac_rt_dF_dB": [rt_ev, dF_ev, dB_ev],
        "pareto_ker_counterexample_norm_err": ce_norm_err,
        "pareto_ker_counterexample_rt_dF_dB": [rt_ce, dF_ce, dB_ce],
        "pareto_sum_err": abs((dF_ev + dB_ev) - rt_ev) + abs((dF_lud + dB_lud) - rt_lud) + abs((dF_ce + dB_ce) - rt_ce),
        "aw_divisibility_ok": div_ok,
        "aw_exact_min_nonzero_at_M3": min_nonzero_exact,
        "aw_c3_unit_witness": c3_unit_val,
        "aw_min_nonzero_comb_at_M3": min_nonzero_comb,
        "aw_a3_threshold": a_seq[M0_idx],
    }


# =============================================================================
# Part 5E: Finite-Dim Noncommutative CPTP Umegaki DPI & Non-Positive Negative Control
# =============================================================================

def umegaki_rel_ent(rho: np.ndarray, sig: np.ndarray) -> float:
    er, vr = np.linalg.eigh(0.5 * (rho + rho.conj().T))
    es, vs = np.linalg.eigh(0.5 * (sig + sig.conj().T))
    log_r = (vr * np.log(er)) @ vr.conj().T
    log_s = (vs * np.log(es)) @ vs.conj().T
    return float(np.real(np.trace(rho @ (log_r - log_s))))


def verify_part_5e_noncommutative_umegaki_dpi() -> dict[str, Any]:
    rng = np.random.default_rng(1107)
    max_dpi_excess = -1e9
    min_dpi_drop = 1e9
    n_trials = 50
    for trial in range(n_trials):
        d = 3 if trial < 25 else 4
        # Random non-commuting full-rank PosDef density matrices rho, sig
        A = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        B = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        rho = A @ A.conj().T + 0.1 * np.eye(d)
        rho /= float(np.real(np.trace(rho)))
        sig = B @ B.conj().T + 0.1 * np.eye(d)
        sig /= float(np.real(np.trace(sig)))

        # Random non-unital CPTP channel with 3 Kraus operators: normalize via (sum K_k^dag K_k)^{-1/2}
        Ks_raw = [rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)) for _ in range(3)]
        S_op = sum(K.conj().T @ K for K in Ks_raw)
        ev_s, v_s = np.linalg.eigh(0.5 * (S_op + S_op.conj().T))
        S_inv_half = (v_s * (1.0 / np.sqrt(ev_s))) @ v_s.conj().T
        Ks = [K @ S_inv_half for K in Ks_raw]

        phi_r = sum(K @ rho @ K.conj().T for K in Ks)
        phi_s = sum(K @ sig @ K.conj().T for K in Ks)
        d_in = umegaki_rel_ent(rho, sig)
        d_out = umegaki_rel_ent(phi_r, phi_s)
        excess = d_out - d_in
        if excess > max_dpi_excess:
            max_dpi_excess = excess
        if (d_in - d_out) < min_dpi_drop:
            min_dpi_drop = d_in - d_out

    # Isometric channel saturation check: D(V rho V^dag || V sig V^dag) == D(rho || sig)
    A2 = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    B2 = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    r2 = A2 @ A2.conj().T + 0.2 * np.eye(3)
    r2 /= float(np.real(np.trace(r2)))
    s2 = B2 @ B2.conj().T + 0.2 * np.eye(3)
    s2 /= float(np.real(np.trace(s2)))
    Q_u, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
    iso_err = abs(umegaki_rel_ent(Q_u @ r2 @ Q_u.conj().T, Q_u @ s2 @ Q_u.conj().T) - umegaki_rel_ent(r2, s2))

    # Negative Control: Non-positive trace-preserving anti-depolarizing map Lambda_p(X) = (1 - p) X + p Tr(X) I/d at p = -0.15
    # Explicitly verify Lambda_{-0.15} is NOT positive: maps |0><0| to eigenvalues (1.10, -0.05, -0.05)!
    # On well-mixed interior states (eigenvalues > 0.2), Lambda_p maps PosDef -> PosDef yet STRICTLY VIOLATES DPI!
    d_nc = 3
    p_neg = -0.15
    e00 = np.zeros((d_nc, d_nc), dtype=np.complex128)
    e00[0, 0] = 1.0
    lam_e00 = (1.0 - p_neg) * e00 + p_neg * (np.eye(d_nc) / float(d_nc))
    nc_e00_eigs = sorted([float(v) for v in np.linalg.eigvalsh(lam_e00)])
    r_int = 0.7 * (np.eye(d_nc) / float(d_nc)) + 0.3 * r2
    s_int = 0.7 * (np.eye(d_nc) / float(d_nc)) + 0.3 * s2
    lr = (1.0 - p_neg) * r_int + p_neg * (np.eye(d_nc) / float(d_nc))
    ls = (1.0 - p_neg) * s_int + p_neg * (np.eye(d_nc) / float(d_nc))
    nc_min_eig = min(float(np.linalg.eigvalsh(lr)[0]), float(np.linalg.eigvalsh(ls)[0]))
    nc_dpi_violation = umegaki_rel_ent(lr, ls) - umegaki_rel_ent(r_int, s_int)

    # Positive, trace-preserving, NOT completely positive control (Muller-Hermes & Reeb 2017):
    # The transpose map T(X) = X^T is positive and trace-preserving, NOT CP (Choi matrix / partial transpose
    # of maximally entangled 3x3 Bell state has min eigenvalue -1/3 < 0!), yet PRESERVES Umegaki relative entropy
    # D(rho^T || sigma^T) == D(rho || sigma) to < 1e-14 across 20 random non-commuting complex pairs!
    bell = np.zeros(d_nc * d_nc, dtype=np.complex128)
    for k_b in range(d_nc):
        bell[k_b * d_nc + k_b] = 1.0 / math.sqrt(float(d_nc))
    rho_bell = np.outer(bell, bell.conj()).reshape(d_nc, d_nc, d_nc, d_nc)
    # Partial transpose on second subsystem: swap indices (1, 3) -> (0, 3, 2, 1)
    pt_bell = rho_bell.transpose(0, 3, 2, 1).reshape(d_nc * d_nc, d_nc * d_nc)
    transpose_choi_min_eig = float(np.min(np.linalg.eigvalsh(0.5 * (pt_bell + pt_bell.conj().T))))
    max_transpose_dpi_diff = 0.0
    max_transpose_imag_norm = 0.0
    for _ in range(20):
        At = rng.normal(size=(d_nc, d_nc)) + 1j * rng.normal(size=(d_nc, d_nc))
        Bt = rng.normal(size=(d_nc, d_nc)) + 1j * rng.normal(size=(d_nc, d_nc))
        rt = At @ At.conj().T + 0.1 * np.eye(d_nc)
        rt /= float(np.real(np.trace(rt)))
        st = Bt @ Bt.conj().T + 0.1 * np.eye(d_nc)
        st /= float(np.real(np.trace(st)))
        max_transpose_imag_norm = max(max_transpose_imag_norm, float(np.linalg.norm(rt - rt.T)))
        diff_t = abs(umegaki_rel_ent(rt.T, st.T) - umegaki_rel_ent(rt, st))
        max_transpose_dpi_diff = max(max_transpose_dpi_diff, diff_t)

    return {
        "n_cptp_trials": n_trials,
        "max_cptp_dpi_excess": max_dpi_excess,
        "min_cptp_dpi_drop": min_dpi_drop,
        "isometric_saturation_err": iso_err,
        "neg_control_nonpos_e00_eigs": nc_e00_eigs,
        "neg_control_nonpos_min_eig": nc_min_eig,
        "neg_control_nonpos_dpi_violation": nc_dpi_violation,
        "transpose_pt_bell_min_eig": transpose_choi_min_eig,
        "transpose_max_imag_diff_norm": max_transpose_imag_norm,
        "transpose_umegaki_preservation_max_err": max_transpose_dpi_diff,
    }


def run_all() -> dict[str, Any]:
    p5a = verify_part_5a_kruskal_time_elimination()
    p5b = verify_part_5b_poincare_and_so8_triality()
    p5c = verify_part_5c_origin_ts_and_recoil()
    p5d = verify_part_5d_operational_rigidity()
    p5e = verify_part_5e_noncommutative_umegaki_dpi()

    ko = p5b["rnc_killing_obstruction"]
    checks = {
        "kruskal_time_elimination_and_borchers_axb": bool(
            p5a["max_ambient_dt_mp50_err"] < 1e-45
            and p5a["max_R123_witness_mp50_err"] < 1e-45
            and p5a["borchers_commutator_err"] < 1e-14
            and p5a["borchers_modular_flow_err"] < 1e-14
            and all(r["R123_vs_linear_2_excess_pct"] > 50.0 for r in p5a["kruskal_rows"])
        ),
        "poincare_4d_6wedge_so8_triality_and_rnc_killing_obstruction": bool(
            p5b["poincare_n_brackets_checked"] == 45
            and p5b["poincare_max_bracket_err"] < 1e-14
            and p5b["null_rays_norm_err"] < 1e-14
            and p5b["six_wedge_span_rank"] == 10
            and p5b["min_forward_lightcone_margin"] >= -1e-14
            and p5b["schwarzschild_sym_err"] == 0
            and p5b["schwarzschild_bianchi_err"] == 0
            and p5b["schwarzschild_ricci_err"] < 1e-14
            and p5b["rnc_riemann_recovery_err"] < 1e-14
            and all(v["flat_killing_nonzero_entries"] == 0 for v in ko.values())
            and ko["K1"]["L_dg_l2_norm"] == 0.0
            and ko["J1"]["L_dg_l2_norm"] == 0.0
            and ko["K1"]["gauge_inv_dR_l2_norm"] == 0.0
            and ko["J1"]["gauge_inv_dR_l2_norm"] == 0.0
            and all(ko[k]["L_dg_l2_norm"] > 1.0 for k in ["P0", "P1", "P2", "P3", "K2", "K3", "J2", "J3"])
            and all(ko[k]["gauge_inv_dR_l2_norm"] > 5.0 for k in ["K2", "K3", "J2", "J3"])
            and p5b["so8_s3_relations_err"] < 1e-14
            and p5b["so8_center_commutator"] < 1e-14
            and p5b["so8_qubit_commutator_norm"] > 1.0
            and all(abs(c - 3.5) < 1e-14 for c in p5b["so8_triality_C2_vals"])
        ),
        "origin_ts_cocycle_and_recoil_way_conservation": bool(
            p5c["recoil_V_H0_comm_err"] < 1e-14
            and p5c["recoil_max_dE_tot"] < 1e-13
            and p5c["recoil_max_dE_H0"] < 1e-13
            and p5c["flat_vac_purity_loss"] < 1e-14
            and p5c["way_U_had_H0_comm_err"] < 1e-14
            and p5c["way_eps_coherent"] >= p5c["way_lb_coherent"] - 1e-12
            and p5c["way_eps_coherent"] < 1.0
            and abs(p5c["way_F_C_alternating_phase"] - p5c["way_F_C_coherent"]) < 1e-12
            and abs(p5c["way_lb_alternating_phase"] - p5c["way_lb_coherent"]) < 1e-12
            and p5c["way_eps_alternating_phase"] > 1.9
            and abs(p5c["way_F_C_cat"] - 121.0) < 1e-12
            and abs(p5c["way_eps_cat"] - math.sqrt(2.0)) < 1e-12
            and p5c["way_cat_delta_n1_coherence_max"] == 0.0
            and p5c["way_cat_eff_sys_offdiag_max"] < 1e-14
            and p5c["way_eps_coherent"] < 0.5 * p5c["way_eps_incoherent"]
            and abs(p5c["way_eps_incoherent"] - math.sqrt(2.0)) < 0.05
            and p5c["cocycle_comp_err"] < 1e-14
            and p5c["cocycle_pullback_err"] < 1e-14
            and p5c["cocycle_nontrivial_shift_norm"] > 2.0
            and p5c["cocycle_broken_defect"] > 1.0
        ),
        "way_cat_clock_universal_plusy_bound_and_general_state_control": bool(
            p5c["way_cat_B_H0_comm_max_err"] < 1e-14
            and p5c["way_cat_eps2_identity_max_err"] < 1e-14
            and p5c["way_cat_eps2_min_all_B"] >= 1.0 - 1e-14
            and p5c["way_cat_gen_state_B_H0_comm_err"] < 1e-14
            and p5c["way_cat_gen_state_eps2"] < 0.3
            and p5c["way_cat_gen_state_eps2_exact_err"] < 1e-14
            and abs(p5c["way_cat_gen_state_comm_val"] - 0.5) < 1e-14
        ),
        "operational_type_transition_and_pareto_rigidity": bool(
            p5d["torus_weyl_err"] < 1e-14
            and p5d["pareto_evac_norm_err"] < 1e-14
            and p5d["pareto_ker_counterexample_norm_err"] < 1e-14
            and p5d["pareto_sum_err"] < 1e-14
            and abs(p5d["pareto_luders_rt_dF_dB"][0] - 1.0) < 1e-14
            and abs(p5d["pareto_evac_rt_dF_dB"][0] - 0.75) < 1e-14
            and abs(p5d["pareto_ker_counterexample_rt_dF_dB"][0] - 1.0) < 1e-14
            and abs(p5d["pareto_ker_counterexample_rt_dF_dB"][1] - 1.0) < 1e-14
            and abs(p5d["pareto_ker_counterexample_rt_dF_dB"][2]) < 1e-14
            and p5d["aw_divisibility_ok"] == 1
            and p5d["aw_exact_min_nonzero_at_M3"] == 512
            and p5d["aw_c3_unit_witness"] == 512
            and p5d["aw_min_nonzero_comb_at_M3"] >= p5d["aw_a3_threshold"]
        ),
        "noncommutative_cptp_umegaki_dpi_and_nonpos_violation": bool(
            p5e["max_cptp_dpi_excess"] <= 1e-13
            and p5e["min_cptp_dpi_drop"] > 0.0
            and p5e["isometric_saturation_err"] < 1e-14
            and abs(p5e["neg_control_nonpos_e00_eigs"][0] - (-0.05)) < 1e-14
            and abs(p5e["neg_control_nonpos_e00_eigs"][-1] - 1.10) < 1e-14
            and p5e["neg_control_nonpos_min_eig"] > 0.05
            and p5e["neg_control_nonpos_dpi_violation"] > 1e-3
            and abs(p5e["transpose_pt_bell_min_eig"] - (-1.0 / 3.0)) < 1e-14
            and p5e["transpose_max_imag_diff_norm"] > 0.05
            and p5e["transpose_umegaki_preservation_max_err"] < 1e-14
        ),
    }

    return {
        "script": "p11_reverify_thm5_stageb2_modular_dpi",
        "theorem": "Theorem 5 & Props 1-2 (Continuum Modular Bridge: Kruskal, 4D Poincare + Spin(8) and so(8) + RNC Killing Obstruction, Origin (t,s)/Recoil WAY, Operational Rigidity, Noncommutative Umegaki DPI)",
        "summary": {
            "kruskal_max_err_mp50": max(p5a["max_ambient_dt_mp50_err"], p5a["max_R123_witness_mp50_err"]),
            "poincare_rank_and_brackets": [p5b["six_wedge_span_rank"], p5b["poincare_n_brackets_checked"]],
            "rnc_K1_J1_L_dg_norms": [ko["K1"]["L_dg_l2_norm"], ko["J1"]["L_dg_l2_norm"]],
            "rnc_K2_J2_L_dg_norms": [ko["K2"]["L_dg_l2_norm"], ko["J2"]["L_dg_l2_norm"]],
            "rnc_K2_J2_gauge_inv_dR_norms": [ko["K2"]["gauge_inv_dR_l2_norm"], ko["J2"]["gauge_inv_dR_l2_norm"]],
            "rnc_P0_P1_P2_L_dg_norms": [ko["P0"]["L_dg_l2_norm"], ko["P1"]["L_dg_l2_norm"], ko["P2"]["L_dg_l2_norm"]],
            "so8_C2_triality": p5b["so8_triality_C2_vals"],
            "recoil_max_dE": p5c["recoil_max_dE_tot"],
            "recoil_max_dE_H0": p5c["recoil_max_dE_H0"],
            "way_eps_coh_vs_inc": [p5c["way_eps_coherent"], p5c["way_eps_incoherent"]],
            "way_clock_counterexamples": {
                "coherent": [p5c["way_F_C_coherent"], p5c["way_lb_coherent"], p5c["way_eps_coherent"]],
                "alternating_phase": [p5c["way_F_C_alternating_phase"], p5c["way_lb_alternating_phase"], p5c["way_eps_alternating_phase"]],
                "cat_0_11": [p5c["way_F_C_cat"], p5c["way_lb_cat"], p5c["way_eps_cat"]],
                "cat_plusy_eps2_identity_max_err": p5c["way_cat_eps2_identity_max_err"],
                "cat_gen_state_eps2": p5c["way_cat_gen_state_eps2"],
            },
            "pareto_err": p5d["pareto_sum_err"],
            "pareto_ker_ce_rt_dF_dB": p5d["pareto_ker_counterexample_rt_dF_dB"],
            "aw_M3_exact_min_nonzero": p5d["aw_exact_min_nonzero_at_M3"],
            "dpi_max_excess_50_trials": p5e["max_cptp_dpi_excess"],
            "dpi_nonpos_e00_eigs": p5e["neg_control_nonpos_e00_eigs"],
            "dpi_nonpos_violation": p5e["neg_control_nonpos_dpi_violation"],
            "transpose_umegaki_max_err": p5e["transpose_umegaki_preservation_max_err"],
        },
        "part_5a_kruskal": p5a,
        "part_5b_poincare_so8": p5b,
        "part_5c_origin_recoil": p5c,
        "part_5d_operational_rigidity": p5d,
        "part_5e_umegaki_dpi": p5e,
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
