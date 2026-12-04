"""
Standalone Deterministic Verification Suite for Paper 7:
  Infinite-Dimensional Type II/III Relative-CPL Rigidity, Multi-Step Process-Tensor
  Combs, Covariant Operator-Valued Riesz Decompositions, and Large-N_BH Planar
  Yang-Mills-Yukawa Effective Thermal Baths

Modules:
  N1: Theorem 1 — Predual rigidity, optimal GNS bound sqrt(eps*(4-3*eps)) and exact max via
      min(alpha, 2/3), eigenvector-free spectral-gap obstructions, properly infinite single-Kraus
      shift (exact tight values (2^k+1)^{-1}) & Type II_1 diffuse abelian subalgebra counterexamples,
      finite spectral truncation snap-back, floor type dichotomy.
  N2: Theorem 2 — Type III_1 tripartite modular-CPL dichotomy (trivial-centralizer
      Weyl group trade-off Delta_mod + delta_F >= 1 - 1/M across 350 trials, exact
      saturation, predual vs operator-norm Connes-Stormer contrast, exact centralizer).
  N3: Theorem 3 — Shift-invariant initial-bath K-step delay-line hierarchy (K=3,4; pure backflow,
      pure U_dep delayed suppression + phase-preservation check, full-rank thermal Gibbs Heisenberg
      exchange, basis-dependent thermal-eigenbasis (sigma_z) coherence witness on K=3 XXZ transverse-
      sigma_x delay line vs D_z, D_x, D_y dephasing controls with Frobenius & operator norms, plus
      XXZ D_z all-sigma_z-readout diagonal-memory counter-check), exact telescoping k-step memory-
      conditioned obstruction, continuous-time QND vs retained-trajectory bivariate-Gaussian, reset
      OU, and variance-matched white-noise control (plus quasi-static tau_c/T -> infty audit).
  N4: Theorem 4 — U(N)-covariant operator-valued Riesz P_BH(X): N=2 R^2 obstruction,
      N in {3,4,5,6,8} covariance / Sylvester anti-commutator / forced W_par /
      gauge-covariant BFG deviation / full 2(N-1) real coset Faddeev-Popov Jacobian,
      closed-form Born-Huang numerator N_k(X) identity, five explicit scaling families
      (fuzzy-sphere j=1,N=4 O(Delta^{-2}) & exact asymptote, N=3,D=2 intermediate O(Delta^{-3/2})
      family, N=3,D=2 localized antipodal O(Delta^{-1}) divergence, N=4,D=2 multi-level
      different-rate O(Delta^{-1}) collision, and N=3,D=2 antipodal O(1) -> 5/4 finite limit,
      all cross-checked by all-direction Hermitian central FD), and real-time 4th-order Yoshida
      U(5) bosonic YM backreaction (per-step extrema on dt=0.005 & dt=0.0025 + independent
      continuous-time DOP853 dense-output cross-check across all 5 chaotic seeds 2026..2030).
  N5: Theorem 5 — Explicit 16x16 Spin(8) Clifford audit (gamma^9, 4-form Gamma=gamma^{1234},
      inter-band i*gamma^{123}), deterministic unprojected grand-canonical D=8 transverse SO(8)
      planar 2PI Yang-Mills-Yukawa effective thermal bath (ZERO random matrices; grid-convergence
      and solver-convention sensitivity audited; exact KMS; sharp gamma_B=0 strictly converged <1e-9
      with extended-time [0,200] band-edge diagnostic on n=65536 vs broadened gamma_B=0.15 m_BH),
      exact Eq. (17) BFSS off-diagonal Dirac-mass coupled 2-band 2PI comparison (+ matched-Yukawa
      control; exact non-flat cell-averaged poles; intra-band exponential vs inter-band undressed-
      bubble algebraic O(U^{-2}) + extended U/U_BH=12,16 w_max=100 crossover & n=32768 check),
      U_floor sensitivity matrix across gamma_B, dt, g_c, T, exact closed-form
      k=2 GFF comb theorem & closed-form constrained floor ratio R(h), 16-path cancellation root-cause
      audit, independent single thermal oscillator direct time-evolution verification, exact root-found
      U_floor/U_BH thresholds, fixed-g_c k=2 vs k=3 sign-reversal vs van Hove Markovian decorrelation
      scan, Markovian white-noise & low-T controls, quantile discrete scaling, and Rayleigh-Ritz
      exact-L_a finite-N quantum gauged D=2 bosonic SU(2) Yang-Mills singlet ED (n_fock = 4, 6).

Reproducibility:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONHASHSEED=0
  Deterministic seeds used ONLY for theorem-testing random trials (N2) and initial
  data (N4); ZERO random-matrix physical baths. Strict RFC-8259 JSON (allow_nan=False).
"""

import argparse
import hashlib
import json
import math
import os
import platform
import sys
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh, expm
from scipy.optimize import brentq, minimize_scalar


# =============================================================================
# Shared Exact Linear Algebra & Primal-Dual Floor-Regularized Loewner Utilities
# =============================================================================
def herm(M):
    return 0.5 * (M + M.conj().T)


def loewner_ratio(A, E, tol=1e-12):
    """Scale-safe Loewner ratio inf {delta >= 0 : A <= delta * E} for PSD A, E."""
    A = herm(A)
    E = herm(E)
    evals, evecs = eigh(E)
    emax = max(float(np.max(evals)), 0.0)
    if emax == 0.0:
        return 0.0 if float(np.linalg.norm(A, ord=2)) <= tol else math.inf
    ker_mask = evals <= tol * emax
    if np.any(ker_mask):
        Vk = evecs[:, ker_mask]
        leak = float(np.max(np.real(eigh(herm(Vk.conj().T @ A @ Vk), eigvals_only=True))))
        if leak > tol * max(1.0, float(np.linalg.norm(A, ord=2))):
            return math.inf
    pos_mask = ~ker_mask
    Vp = evecs[:, pos_mask]
    inv_sqrt = 1.0 / np.sqrt(evals[pos_mask])
    W = herm((inv_sqrt[:, None]) * (Vp.conj().T @ A @ Vp) * (inv_sqrt[None, :]))
    return max(0.0, float(np.max(eigh(W, eigvals_only=True))))


def exact_2x2_floor_loewner_primal_dual(A, E, p_min):
    """
    Certified primal-dual S-lemma solver for 2x2 Hermitian PSD (A, E) under floor <v, E v> >= p_min:
      primal = sup_{||v||=1, <v, E v> >= p_min} <v, A v> / <v, E v>
      dual   = inf_{t, mu >= 0 : t E - A >= mu (E - p_min I)} t
    Returns (primal, dual, rel_gap).
    """
    A = herm(A)
    E = herm(E)
    evE, vecE = eigh(E)
    e0, e1 = float(evE[0]), float(evE[1])
    if e1 < p_min - 1e-14:
        return math.nan, math.nan, math.nan
    A_e = herm(vecE.conj().T @ A @ vecE)
    a00 = float(np.real(A_e[0, 0]))
    a11 = float(np.real(A_e[1, 1]))
    a01 = float(np.abs(A_e[0, 1]))

    # Primal: exact 1D optimization over u = sin^2(theta) in [u_min, 1]
    if e1 - e0 <= 1e-15:
        u_min = 0.0
    else:
        u_min = min(1.0, max(0.0, (p_min - e0) / (e1 - e0)))

    us = np.linspace(u_min, 1.0, 4001)
    den = e0 * (1.0 - us) + e1 * us
    num = a00 * (1.0 - us) + a11 * us + 2.0 * a01 * np.sqrt(np.maximum(0.0, us * (1.0 - us)))
    vals = num / np.maximum(den, 1e-300)
    idx = int(np.argmax(vals))
    lo_u = us[max(0, idx - 2)]
    hi_u = us[min(len(us) - 1, idx + 2)]
    us_f = np.linspace(lo_u, hi_u, 4001)
    den_f = e0 * (1.0 - us_f) + e1 * us_f
    num_f = a00 * (1.0 - us_f) + a11 * us_f + 2.0 * a01 * np.sqrt(np.maximum(0.0, us_f * (1.0 - us_f)))
    primal = float(np.max(num_f / np.maximum(den_f, 1e-300)))

    # Dual certificate via S-lemma: for candidate t, check if exists mu >= 0 s.t.
    # M(t, mu) = (t - mu) E + mu p_min I - A >= 0!
    # If p_min <= e0: mu = 0 already feasible, exact unconstrained ratio!
    if p_min <= e0 + 1e-15:
        dual = loewner_ratio(A, E)
        if not math.isfinite(dual):
            dual = primal
    else:
        # S-lemma: <v, E v> >= p_min => <v, A v> <= t <v, E v>
        # iff exists mu >= 0 such that t E - A >= mu (E - p_min I), i.e.,
        # (t - mu) E + mu p_min I - A >= 0!
        # Let alpha = p_min - e0 > 0, beta = e1 - p_min >= 0:
        #   c0(mu) = (t*e0 - a00) + alpha * mu >= 0  => mu >= (a00 - t*e0) / alpha
        #   c1(mu) = (t*e1 - a11) - beta  * mu >= 0  => mu <= (t*e1 - a11) / beta (if beta > 0)
        #   c0(mu) * c1(mu) >= a01^2 (concave quadratic in mu!).
        def dual_feasible(t_val):
            c0_0 = t_val * e0 - a00
            c1_0 = t_val * e1 - a11
            if c0_0 >= -1e-15 and c1_0 >= -1e-15 and max(0.0, c0_0) * max(0.0, c1_0) >= a01 ** 2 - 1e-15:
                return True
            alpha = p_min - e0
            beta = e1 - p_min
            if alpha <= 0.0:
                return False
            mu_lo = max(0.0, -c0_0 / alpha)
            if beta <= 1e-15:
                if c1_0 < -1e-15:
                    return False
                # c1(mu) = c1_0 >= 0 constant, c0(mu) grows linearly -> always feasible for large mu if c1_0 > 0
                if c1_0 > 1e-15:
                    return True
                return a01 <= 1e-15
            mu_hi = c1_0 / beta
            if mu_lo > mu_hi + 1e-15:
                return False
            cands = [mu_lo, mu_hi]
            # f(mu) = (c0_0 + alpha*mu)*(c1_0 - beta*mu); f'(mu) = alpha*c1_0 - beta*c0_0 - 2*alpha*beta*mu = 0
            mu_star = (alpha * c1_0 - beta * c0_0) / (2.0 * alpha * beta)
            if mu_lo <= mu_star <= mu_hi:
                cands.append(mu_star)
            for mu in cands:
                v0 = c0_0 + alpha * mu
                v1 = c1_0 - beta * mu
                if v0 >= -1e-14 and v1 >= -1e-14 and max(0.0, v0) * max(0.0, v1) >= a01 ** 2 - 1e-14:
                    return True
            return False

        # Bisect t in [primal, hi]
        t_lo = primal
        t_hi = max(primal * 1.05 + 1e-9, float(np.linalg.norm(A, ord=2)) / max(p_min, 1e-15) + 1.0)
        while not dual_feasible(t_hi):
            t_hi *= 2.0
        for _ in range(70):
            mid = 0.5 * (t_lo + t_hi)
            if dual_feasible(mid):
                t_hi = mid
            else:
                t_lo = mid
        dual = t_hi

    rel_gap = abs(dual - primal) / max(1.0, abs(primal))
    return primal, dual, rel_gap


# =============================================================================
# MODULE N1: Theorem 1 — Infinite-Dim Predual Rigidity & Faithful Counterexamples
# =============================================================================
def run_N1():
    out = {
        "shift_counterexample": [],
        "masa_diffeo": [],
        "finite_truncation": [],
        "gns_sharpening": [],
        "optimal_gns_max_envelope": [],
    }

    # 1. Properly infinite single-Kraus injective-shift counterexample (k = 1..12)
    # Use cancellation-free identity: 1 - lam_n = 1 / (1 + 2^n) = lam_{-n}!
    # Exact tight suprema attained at n = 0: delta_F = delta_B = (2^k + 1)^{-1}, sum = 2 / (2^k + 1).
    ns = np.arange(-100, 101)
    lam = 1.0 / (1.0 + 2.0 ** (-ns.astype(float)))
    one_minus_lam = 1.0 / (1.0 + 2.0 ** (ns.astype(float)))
    for k in [1, 2, 3, 4, 6, 8, 10, 12]:
        phi0 = np.where(ns >= 0, 2 * ns + k, 2 * np.abs(ns) - 1 + k)
        phi1 = -np.where(-ns >= 0, 2 * (-ns) + k, 2 * np.abs(-ns) - 1 + k)
        assert len(np.unique(phi0)) == len(ns)
        assert len(np.unique(phi1)) == len(ns)
        one_minus_lam_phi0 = 1.0 / (1.0 + 2.0 ** (phi0.astype(float)))
        lam_phi1 = 1.0 / (1.0 + 2.0 ** (-phi1.astype(float)))
        dF = float(max(np.max(one_minus_lam_phi0), np.max(lam_phi1)))
        dB = float(max(np.max(lam * one_minus_lam_phi0 / one_minus_lam),
                       np.max(one_minus_lam * lam_phi1 / lam)))
        bF = 2.0 ** (-k)
        bB = 2.0 ** (1 - k)
        ex_val = 1.0 / (2.0 ** k + 1.0)
        assert dF <= bF + 1e-15 and dB <= bB + 1e-15
        assert abs(dF - ex_val) < 1e-15 and abs(dB - ex_val) < 1e-15
        out["shift_counterexample"].append({
            "k": k, "delta_F": dF, "delta_B": dB, "sum": dF + dB,
            "exact_value_F": ex_val, "exact_value_B": ex_val, "exact_value_sum": 2.0 * ex_val,
            "analytic_bound_F": bF, "analytic_bound_B": bB, "analytic_bound_sum": bF + bB,
        })

    # 2. Type II_1 diffuse abelian subalgebra linear diffeomorphism on L^infty([0,1])
    s = np.linspace(1e-9, 1.0 - 1e-9, 200001)
    for eps in [0.2, 0.1, 0.05, 0.01, 1e-3, 1e-4]:
        dF = float(np.max(eps * (1.0 - s)))
        dB = float(np.max(eps * s))
        assert abs(dF - eps) < 1e-8 and abs(dB - eps) < 1e-8
        out["masa_diffeo"].append({"eps": eps, "delta_F": dF, "delta_B": dB, "sum": dF + dB})

    # 3. Finite spectral truncation snap-back on [a, 1 - a]
    for a in [0.2, 0.1, 0.05, 0.01, 1e-3, 1e-4]:
        sg = np.linspace(a, 1.0 - a, 401)
        dF_c = a
        dB_c = float(np.max(sg * a / (1.0 - sg)))
        assert abs((dF_c + dB_c) - 1.0) < 1e-12
        out["finite_truncation"].append({"a": a, "delta_F": dF_c, "delta_B": dB_c, "sum": dF_c + dB_c})

    # 4. Optimal GNS projection gentle-measurement constant sqrt(eps*(4 - 3*eps)) vs sqrt(eps)*(1+sqrt(1-eps)) vs 2*sqrt(eps)
    #    Global minimum of ratio sqrt(4 - 3*eps) / (1 + sqrt(1 - eps)) on (0, 1) is sqrt(3)/2 ~ 0.8660254 (13.4% reduction) at eps = 8/9.
    for eps in [1e-4, 1e-2, 0.1, 0.25, 0.5, 2.0 / 3.0, 0.75, 8.0 / 9.0, 0.99, 1.0]:
        opt = math.sqrt(eps * (4.0 - 3.0 * eps))
        sharp = math.sqrt(eps) * (1.0 + math.sqrt(1.0 - eps))
        classic = 2.0 * math.sqrt(eps)
        # Direct 2x2 pure-state attainment check: || |xi><xi| - |Q xi><Q xi| ||_1 = sqrt(eps*(4 - 3*eps))
        xi = np.array([math.sqrt(1.0 - eps), math.sqrt(eps)], dtype=complex)
        Qxi = np.array([math.sqrt(1.0 - eps), 0.0], dtype=complex)
        T_mat = np.outer(xi, xi.conj()) - np.outer(Qxi, Qxi.conj())
        tr_norm = float(np.sum(np.abs(eigh(herm(T_mat), eigvals_only=True))))
        assert abs(tr_norm - opt) < 1e-14
        assert opt <= sharp + 1e-15 and sharp <= classic + 1e-15
        if 0.0 < eps < 1.0:
            assert opt < sharp
        if abs(eps - 8.0 / 9.0) < 1e-15:
            assert abs((opt / sharp) - 0.5 * math.sqrt(3.0)) < 1e-15
        out["gns_sharpening"].append({
            "eps": eps, "optimal_bound": opt, "rank2_trace_norm": tr_norm,
            "sharp_bound": sharp, "classic_bound": classic,
            "opt_over_sharp": opt / sharp, "ratio": sharp / classic,
        })

    # 5. Exact max envelope max_{0 <= u <= alpha} sqrt(u*(4-3*u)) = sqrt(alpha_tilde*(4 - 3*alpha_tilde))
    for alpha in [0.1, 0.25, 0.5, 2.0 / 3.0, 0.75, 0.9, 1.0]:
        a_tilde = min(alpha, 2.0 / 3.0)
        ex_max = math.sqrt(a_tilde * (4.0 - 3.0 * a_tilde))
        grid_u = np.linspace(0.0, alpha, 20001)
        num_max = float(np.max(np.sqrt(grid_u * (4.0 - 3.0 * grid_u))))
        assert abs(num_max - ex_max) < 1e-8
        out["optimal_gns_max_envelope"].append({
            "alpha": alpha, "alpha_tilde": a_tilde, "exact_max": ex_max, "grid_max": num_max,
        })

    return out


# =============================================================================
# MODULE N2: Theorem 2 — Type III_1 Tripartite Modular-CPL Dichotomy
# =============================================================================
def run_N2():
    out = {"weyl_tradeoff": [], "predual_vs_opnorm": [], "centralizer_commutation": []}

    # 1. Trivial-centralizer Z_d x Z_d Weyl group action across (d, M)
    for d, M in [(3, 2), (3, 3), (4, 2), (4, 3), (4, 4), (5, 4), (6, 5)]:
        omega = np.exp(2j * np.pi / d)
        X = np.roll(np.eye(d, dtype=complex), 1, axis=0)
        Z = np.diag(omega ** np.arange(d))
        weyl = [np.linalg.matrix_power(X, a) @ np.linalg.matrix_power(Z, b)
                for a in range(d) for b in range(d)]

        rng = np.random.default_rng(202600 + 10 * d + M)
        target = 1.0 - 1.0 / M
        min_sum = math.inf
        max_sum = 0.0
        n_trials = 50
        for trial in range(n_trials):
            if trial == 0:
                Ks = [[np.eye(d, dtype=complex) / math.sqrt(M)] for _ in range(M)]
            elif trial == 1 and M <= d:
                Ks = []
                for x in range(M):
                    P = np.zeros((d, d), dtype=complex)
                    if x < M - 1:
                        P[x, x] = 1.0
                    else:
                        for j in range(M - 1, d):
                            P[j, j] = 1.0
                    Ks.append([P])
            else:
                raw = [rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d)) for _ in range(M)]
                S = herm(sum(A.conj().T @ A for A in raw))
                ev, U = eigh(S)
                S_isq = U @ np.diag(1.0 / np.sqrt(ev)) @ U.conj().T
                Ks = [[A @ S_isq] for A in raw]

            Es = [herm(sum(K.conj().T @ K for K in Kl)) for Kl in Ks]
            dF = max(loewner_ratio(sum(K.conj().T @ (np.eye(d) - Es[x]) @ K for K in Ks[x]), Es[x])
                     for x in range(M))
            dMod = max(float(np.linalg.norm(U_g @ Es[x] @ U_g.conj().T - Es[x], ord=2))
                       for x in range(M) for U_g in weyl)
            tot = dMod + dF
            min_sum = min(min_sum, tot)
            max_sum = max(max_sum, tot)
            assert tot >= target - 1e-11
        assert abs(min_sum - target) < 1e-12
        out["weyl_tradeoff"].append({
            "d": d, "M": M, "n_trials": n_trials,
            "exact_bound": target, "min_sum": min_sum, "max_sum": max_sum, "violations": 0,
        })

    # 2. Predual state-stationarity collapse vs uniform operator-norm floor (Connes-Stormer contrast)
    Pp = 0.5 * np.array([[1.0, 1.0], [1.0, 1.0]], dtype=complex)
    Pm = np.eye(2, dtype=complex) - Pp
    for dE in [0.5, 0.2, 0.1, 0.03, 0.01, 1e-3, 1e-4, 1e-5]:
        w2 = np.exp(-np.array([0.0, dE]))
        w2 /= np.sum(w2)
        rho2 = np.diag(w2).astype(complex)
        Phi_rho = Pp @ rho2 @ Pp + Pm @ rho2 @ Pm
        dKMS = float(np.sum(np.abs(eigh(herm(Phi_rho - rho2), eigvals_only=True))))
        # [Pp, rho2] is anti-Hermitian, so i[Pp, rho2] is Hermitian with identical singular values / trace norm
        comm_1 = float(np.sum(np.abs(eigh(herm(1j * (Pp @ rho2 - rho2 @ Pp)), eigvals_only=True))))
        assert abs(comm_1 - math.tanh(dE / 2.0)) < 1e-12
        # Sup over t of ||e^{i t H} Pp e^{-i t H} - Pp||_op = 1 attained at t = pi / dE
        U_pi = np.diag([1.0, -1.0]).astype(complex)
        dMod_op = float(np.linalg.norm(U_pi @ Pp @ U_pi.conj().T - Pp, ord=2))
        assert abs(dMod_op - 1.0) < 1e-14
        out["predual_vs_opnorm"].append({
            "dE": dE, "delta_KMS_predual": dKMS, "commutator_predual": comm_1, "Delta_mod_opnorm": dMod_op
        })

    # 3. Exact centralizer theorem audit on d=4 non-degenerate Gibbs state
    H4 = np.diag([0.0, 1.0, math.sqrt(2.0), math.pi])
    w4 = np.exp(-H4.diagonal())
    w4 /= np.sum(w4)
    rho4 = np.diag(w4).astype(complex)
    # Centralizer PVM (commutes with H4) vs rotated non-centralizer PVM
    P_cent = [np.diag([1.0, 1.0, 0.0, 0.0]).astype(complex),
              np.diag([0.0, 0.0, 1.0, 1.0]).astype(complex)]
    U_tilt = expm(1j * 0.35 * np.array([[0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0]], dtype=complex))
    P_tilt = [U_tilt @ P @ U_tilt.conj().T for P in P_cent]
    for label, Ps in [("centralizer_PVM", P_cent), ("non_centralizer_PVM", P_tilt)]:
        Phi_r = sum(P @ rho4 @ P for P in Ps)
        dKMS = float(np.sum(np.abs(eigh(herm(Phi_r - rho4), eigvals_only=True))))
        comm_f = max(float(np.linalg.norm(P @ rho4 - rho4 @ P, ord="fro")) for P in Ps)
        out["centralizer_commutation"].append({"case": label, "delta_KMS": dKMS, "max_comm_fro": comm_f})
    assert out["centralizer_commutation"][0]["delta_KMS"] < 1e-15
    assert out["centralizer_commutation"][0]["max_comm_fro"] < 1e-15
    assert out["centralizer_commutation"][1]["delta_KMS"] > 0.1

    return out


# =============================================================================
# MODULE N3: Theorem 3 — K-Step Delay-Line Hierarchy & Continuous-Time Dichotomy
# =============================================================================
def eval_k_step_comb(U, rho_E, Ps, k):
    dS = Ps[0].shape[0]
    dE = rho_E.shape[0]
    M = len(Ps)
    I_E = np.eye(dE, dtype=complex)
    I_S = np.eye(dS, dtype=complex)

    def pt_rho(op_SE):
        op_4 = op_SE.reshape(dS, dE, dS, dE)
        return herm(np.einsum("il,albi->ab", rho_E, op_4))

    def I_dag(x, B):
        return pt_rho(U.conj().T @ np.kron(Ps[x] @ B @ Ps[x], I_E) @ U)

    comb_ops = {(): np.eye(dS * dE, dtype=complex)}
    for _ in range(k):
        nxt = {}
        for seq, K_prev in comb_ops.items():
            for x in range(M):
                nxt[seq + (x,)] = np.kron(Ps[x], I_E) @ U @ K_prev
        comb_ops = nxt
    A_comb = {seq: pt_rho(K.conj().T @ K) for seq, K in comb_ops.items()}

    fresh_prev = {(): I_S}
    for _ in range(k):
        nxt = {}
        for seq, B in fresh_prev.items():
            for x in range(M):
                nxt[(x,) + seq] = I_dag(x, B)
        fresh_prev = nxt
    A_fresh = fresh_prev
    Es = [I_dag(x, I_S) for x in range(M)]

    def metrics(A_dict):
        dF, dB = 0.0, 0.0
        for x in range(M):
            pref = (x,) * (k - 1)
            A_pref = sum(A_dict[pref + (y,)] for y in range(M))
            A_ferr = sum(A_dict[pref + (y,)] for y in range(M) if y != x)
            dF = max(dF, loewner_ratio(A_ferr, A_pref))
            A_berr = sum(op for seq, op in A_dict.items() if seq[-1] == x and seq[:-1] != pref)
            dB = max(dB, loewner_ratio(A_berr, Es[x]))
        return dF, dB

    dF_cb, dB_cb = metrics(A_comb)
    dF_fr, dB_fr = metrics(A_fresh)

    mu_rel_B = 0.0
    for x in range(M):
        pref = (x,) * (k - 1)
        M_diff = sum(op for seq, op in A_comb.items() if seq[-1] == x and seq[:-1] != pref)
        F_diff = sum(op for seq, op in A_fresh.items() if seq[-1] == x and seq[:-1] != pref)
        diff = herm(M_diff - F_diff)
        evE, vecE = eigh(Es[x])
        emax = float(np.max(evE))
        pos = evE > 1e-12 * emax
        ker = ~pos
        if np.any(ker):
            Vk = vecE[:, ker]
            if float(np.linalg.norm(Vk.conj().T @ diff @ Vk)) > 1e-11:
                mu_rel_B = math.inf
                continue
        Vp = vecE[:, pos]
        isq = 1.0 / np.sqrt(evE[pos])
        G = herm((isq[:, None]) * (Vp.conj().T @ diff @ Vp) * (isq[None, :]))
        mu_rel_B = max(mu_rel_B, float(np.max(np.abs(eigh(G, eigvals_only=True)))))

    max_diff = max(float(np.linalg.norm(A_comb[seq] - A_fresh[seq])) for seq in A_comb)
    bounds = []
    for Ex in Es:
        ev = eigh(Ex, eigvals_only=True)
        # Theorem 3(b) applies strictly to effects with spectral infimum m_x = inf Spec(E_x) in (0, 1)
        if 1e-12 < float(ev[0]) < 1.0 - 1e-12:
            bounds.append(1.0 - (float(ev[-1]) ** (k - 2)) * float(ev[0]))
    telescoping_applicable = len(bounds) > 0
    fresh_lb = max(bounds) if telescoping_applicable else 0.0
    comb_lb = max(0.0, fresh_lb - mu_rel_B) if (telescoping_applicable and math.isfinite(mu_rel_B)) else 0.0
    if telescoping_applicable:
        assert dB_fr >= fresh_lb - 1e-11
        assert dB_cb >= comb_lb - 1e-11
    return {
        "k": k,
        "dF_fr": dF_fr if math.isfinite(dF_fr) else None,
        "dB_fr": dB_fr if math.isfinite(dB_fr) else None,
        "dF_cb": dF_cb if math.isfinite(dF_cb) else None,
        "dB_cb": dB_cb if math.isfinite(dB_cb) else None,
        "dB_cb_is_inf": math.isinf(dB_cb),
        "mu_rel_B": mu_rel_B if math.isfinite(mu_rel_B) else None,
        "mu_rel_B_is_inf": math.isinf(mu_rel_B),
        "max_comb_fresh_diff": max_diff,
        "telescoping_applicable": telescoping_applicable,
        "telescoping_fresh_lb": fresh_lb,
        "telescoping_comb_lb": comb_lb,
    }


def make_delay_line(V_SE1, K):
    dS = 2
    d_e = V_SE1.shape[0] // dS
    n_slots = K - 1
    dE = d_e ** n_slots
    V_full = np.kron(V_SE1, np.eye(d_e ** (n_slots - 1), dtype=complex))
    SHIFT = np.zeros((dE, dE), dtype=complex)
    for idx in range(dE):
        digits, tmp = [], idx
        for _ in range(n_slots):
            digits.append(tmp % d_e)
            tmp //= d_e
        digits = digits[::-1]
        shifted = digits[1:] + [digits[0]]
        nidx = 0
        for dg in shifted:
            nidx = nidx * d_e + dg
        SHIFT[nidx, idx] = 1.0
    U = np.kron(np.eye(dS, dtype=complex), SHIFT) @ V_full
    assert float(np.linalg.norm(U.conj().T @ U - np.eye(dS * dE))) < 1e-13
    return U


def build_paper6_U_dep():
    """Exact 10x10 orthogonal U_dep from Paper 6 Appendix A (depolarizing suppression)."""
    s2 = 1.0 / math.sqrt(2.0)
    U = np.zeros((10, 10), dtype=complex)
    # Basis ordering: s*5 + e, s in {0,1}, e in {0..4}
    # Step 1 from e=0:
    # |0,0> -> (|0,1> + |1,2>)/sqrt(2), |1,0> -> (|0,3> + |1,4>)/sqrt(2)
    U[1, 0] = s2; U[7, 0] = s2
    U[3, 5] = s2; U[9, 5] = s2
    # Step 2 locked recovery:
    # |0,1> -> |0,0>, |0,3> -> |0,2>, |1,2> -> |1,0>, |1,4> -> |1,1>
    U[0, 1] = 1.0
    U[2, 3] = 1.0
    U[5, 7] = 1.0
    U[6, 9] = 1.0
    # Complete remaining 4 columns (2, 4, 6, 8) orthogonally onto unused rows (4, 8, and orthogonal complements of (1,7), (3,9))
    U[1, 2] = s2; U[7, 2] = -s2
    U[3, 4] = s2; U[9, 4] = -s2
    U[4, 6] = 1.0
    U[8, 8] = 1.0
    assert float(np.linalg.norm(U.conj().T @ U - np.eye(10))) < 1e-14
    return U


def run_N3():
    out = {
        "delay3_backflow": [],
        "delay4_backflow": [],
        "delay3_depolarizing_suppression": [],
        "delay3_thermal_heisenberg": [],
        "delay3_quantum_coherent_xxz": [],
        "continuous_time_qnd": [],
    }
    P0 = np.array([[1.0, 0.0], [0.0, 0.0]], dtype=complex)
    P1 = np.array([[0.0, 0.0], [0.0, 1.0]], dtype=complex)
    Ps = [P0, P1]
    rho0 = np.array([[1.0, 0.0], [0.0, 0.0]], dtype=complex)

    # 1. K=3 delayed backflow
    U_bf = np.zeros((4, 4), dtype=complex)
    for i in range(4):
        U_bf[(i + 1) % 4, i] = 1.0
    U3_bf = make_delay_line(U_bf, K=3)
    for k in [2, 3]:
        r = eval_k_step_comb(U3_bf, np.kron(rho0, rho0), Ps, k)
        out["delay3_backflow"].append(r)
    assert out["delay3_backflow"][0]["max_comb_fresh_diff"] < 1e-13
    assert abs(out["delay3_backflow"][1]["dF_cb"] - 1.0) < 1e-12
    assert out["delay3_backflow"][1]["dB_cb_is_inf"]

    # 2. K=4 delayed backflow
    U4_bf = make_delay_line(U_bf, K=4)
    rhoE3 = np.kron(np.kron(rho0, rho0), rho0)
    for k in [2, 3, 4]:
        r = eval_k_step_comb(U4_bf, rhoE3, Ps, k)
        out["delay4_backflow"].append(r)
    assert out["delay4_backflow"][0]["max_comb_fresh_diff"] < 1e-13
    assert out["delay4_backflow"][1]["max_comb_fresh_diff"] < 1e-13
    assert abs(out["delay4_backflow"][2]["dF_cb"] - 1.0) < 1e-12

    # 3. K=3 delayed depolarizing suppression (two-way separation at k=3!)
    # Single-step & 2-step are complete depolarization (dF = 0.5), while step 3 collapses dF^{(3),comb} -> 0!
    U_dep = build_paper6_U_dep()
    # Verify phase preservation in conditional bath states on superposed input alpha|0> + beta|1>:
    # U_dep (alpha|0,0> + beta|1,0>) = |0> (x) (alpha|1> + beta|3>)/sqrt(2) + |1> (x) (alpha|2> + beta|4>)/sqrt(2)
    alpha_t, beta_t = 0.6, 0.8j
    psi_in_dep = np.zeros(10, dtype=complex)
    psi_in_dep[0] = alpha_t
    psi_in_dep[5] = beta_t
    psi_out_dep = U_dep @ psi_in_dep
    cond_e0 = psi_out_dep[:5] * math.sqrt(2.0)
    cond_e1 = psi_out_dep[5:] * math.sqrt(2.0)
    exp_e0 = np.array([0.0, alpha_t, 0.0, beta_t, 0.0], dtype=complex)
    exp_e1 = np.array([0.0, 0.0, alpha_t, 0.0, beta_t], dtype=complex)
    assert float(np.linalg.norm(cond_e0 - exp_e0)) < 1e-14
    assert float(np.linalg.norm(cond_e1 - exp_e1)) < 1e-14

    U3_dep = make_delay_line(U_dep, K=3)
    rho0_5 = np.zeros((5, 5), dtype=complex); rho0_5[0, 0] = 1.0
    rhoE_dep = np.kron(rho0_5, rho0_5)
    # Note: 2 x 25 = 50D unitary! Fast for k=2, 3!
    for k in [2, 3]:
        r = eval_k_step_comb(U3_dep, rhoE_dep, Ps, k)
        out["delay3_depolarizing_suppression"].append(r)
    assert out["delay3_depolarizing_suppression"][0]["max_comb_fresh_diff"] < 1e-13
    assert abs(out["delay3_depolarizing_suppression"][0]["dF_cb"] - 0.5) < 1e-12
    assert out["delay3_depolarizing_suppression"][1]["dF_cb"] < 1e-12  # Exact delayed suppression 0.5 -> 0!

    # 4. K=3 full-rank thermal Gibbs with Heisenberg exchange
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
    sy = np.array([[0.0, -1j], [1j, 0.0]], dtype=complex)
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)
    H_heis = 0.5 * (np.kron(sx, sx) + np.kron(sy, sy) + 0.5 * np.kron(sz, sz))
    V_heis = expm(-1j * 0.75 * H_heis)
    U3_th = make_delay_line(V_heis, K=3)
    rho_th = np.diag([0.75, 0.25]).astype(complex)
    rhoE_th = np.kron(rho_th, rho_th)
    for k in [2, 3, 4]:
        r = eval_k_step_comb(U3_th, rhoE_th, Ps, k)
        assert r["dB_fr"] >= r["telescoping_fresh_lb"] - 1e-11
        assert r["dB_cb"] >= r["telescoping_comb_lb"] - 1e-11
        out["delay3_thermal_heisenberg"].append(r)
    assert out["delay3_thermal_heisenberg"][0]["max_comb_fresh_diff"] < 1e-13
    assert out["delay3_thermal_heisenberg"][1]["mu_rel_B"] > 0.35

    # 4b. Basis-dependent thermal-eigenbasis (sigma_z) coherence witness on K=3 XXZ delay line with fixed
    #     transverse sigma_x readout: compare against dephasing controls D_z (preserving rho_th), D_x, and D_y.
    #     Both D_z and D_y completely annihilate k=3 memory in the all-sigma_x readout history statistics
    #     (mu_rel = 0, coinciding with fresh bath); by contrast, because [H_XXZ, sigma_x x sigma_x] = 0 and
    #     step-2/3 readouts are fixed in sigma_x, returning-slot sigma_x-dephasing D_x reproduces the coherent
    #     comb identically (classically simulable in the sigma_x basis; basis-independent non-EB quantum memory
    #     requires incompatible readout bases across steps, and diagonal population memory survives D_z under
    #     all-sigma_z readouts as audited in 4c below).
    Ps_x = [0.5 * (np.eye(2, dtype=complex) + sx), 0.5 * (np.eye(2, dtype=complex) - sx)]
    Ps_y = [0.5 * (np.eye(2, dtype=complex) + sy), 0.5 * (np.eye(2, dtype=complex) - sy)]
    I2_loc = np.eye(2, dtype=complex)

    def eval_bath_dephased_comb(U_in, rho_E_in, Ps_in, k_in, deph_projs_single=None, returning_slot_only=False):
        dS_i = Ps_in[0].shape[0]
        dE_i = rho_E_in.shape[0]
        M_i = len(Ps_in)
        I_Ei = np.eye(dE_i, dtype=complex)
        I_Si = np.eye(dS_i, dtype=complex)
        if deph_projs_single is None:
            deph_projs_single = [P0, P1]

        def pt_r(op_SE):
            return herm(np.einsum("il,albi->ab", rho_E_in, op_SE.reshape(dS_i, dE_i, dS_i, dE_i)))

        def I_dag_i(x, B):
            return pt_r(U_in.conj().T @ np.kron(Ps_in[x] @ B @ Ps_in[x], I_Ei) @ U_in)

        def deph_E(op_SE, slot="both"):
            if slot == "both" and deph_projs_single[0] is P0:
                op_4 = op_SE.reshape(dS_i, dE_i, dS_i, dE_i)
                out_4 = np.zeros_like(op_4)
                for e_idx in range(dE_i):
                    out_4[:, e_idx, :, e_idx] = op_4[:, e_idx, :, e_idx]
                return out_4.reshape(dS_i * dE_i, dS_i * dE_i)
            if slot == "both":
                projs = [np.kron(pa, pb) for pa in deph_projs_single for pb in deph_projs_single]
            elif slot == "E1":
                projs = [np.kron(pa, I2_loc) for pa in deph_projs_single]
            elif slot == "E2":
                projs = [np.kron(I2_loc, pb) for pb in deph_projs_single]
            else:
                raise ValueError(f"Unknown dephasing slot: {slot}")
            out_op = np.zeros_like(op_SE)
            for P_e in projs:
                IP = np.kron(I_Si, P_e)
                out_op += IP @ op_SE @ IP
            return out_op

        Es_i = [I_dag_i(x, I_Si) for x in range(M_i)]
        cur = {(x,): U_in.conj().T @ np.kron(Ps_in[x], I_Ei) @ U_in for x in range(M_i)}
        for step_after in range(k_in - 1, 0, -1):
            # For K=3 delay line: after step 1 the step-1 register sits in E2; after step 2 it returns to E1.
            if returning_slot_only:
                slot_name = "E2" if step_after == 1 else "E1"
            else:
                slot_name = "both"
            nxt = {}
            for seq, op in cur.items():
                op_d = deph_E(op, slot=slot_name)
                for x in range(M_i):
                    P_xE = np.kron(Ps_in[x], I_Ei)
                    nxt[(x,) + seq] = U_in.conj().T @ (P_xE @ op_d @ P_xE) @ U_in
            cur = nxt
        A_deph = {seq: pt_r(op) for seq, op in cur.items()}

        fresh_p = {(): I_Si}
        for _ in range(k_in):
            nxt = {}
            for seq, B in fresh_p.items():
                for x in range(M_i):
                    nxt[(x,) + seq] = I_dag_i(x, B)
            fresh_p = nxt
        A_fr_i = fresh_p

        coh_ops = {(): np.eye(dS_i * dE_i, dtype=complex)}
        for _ in range(k_in):
            nxt = {}
            for seq, Kp in coh_ops.items():
                for x in range(M_i):
                    nxt[seq + (x,)] = np.kron(Ps_in[x], I_Ei) @ U_in @ Kp
            coh_ops = nxt
        A_coh_i = {seq: pt_r(K.conj().T @ K) for seq, K in coh_ops.items()}

        dF_d, dB_d, muB_d = 0.0, 0.0, 0.0
        for x in range(M_i):
            pref = (x,) * (k_in - 1)
            A_pref = sum(A_deph[pref + (y,)] for y in range(M_i))
            A_ferr = sum(A_deph[pref + (y,)] for y in range(M_i) if y != x)
            dF_d = max(dF_d, loewner_ratio(A_ferr, A_pref))
            M_diff = sum(op for seq, op in A_deph.items() if seq[-1] == x and seq[:-1] != pref)
            F_diff = sum(op for seq, op in A_fr_i.items() if seq[-1] == x and seq[:-1] != pref)
            dB_d = max(dB_d, loewner_ratio(M_diff, Es_i[x]))
            diff = herm(M_diff - F_diff)
            evE, vecE = eigh(Es_i[x])
            isq = 1.0 / np.sqrt(evE)
            G = herm((isq[:, None]) * (vecE.conj().T @ diff @ vecE) * (isq[None, :]))
            muB_d = max(muB_d, float(np.max(np.abs(eigh(G, eigvals_only=True)))))
        max_coh_deph_fro = max(float(np.linalg.norm(A_coh_i[seq] - A_deph[seq], ord="fro")) for seq in A_coh_i)
        max_coh_deph_op = max(float(np.linalg.norm(A_coh_i[seq] - A_deph[seq], ord=2)) for seq in A_coh_i)
        max_deph_fr_fro = max(float(np.linalg.norm(A_deph[seq] - A_fr_i[seq], ord="fro")) for seq in A_deph)
        max_deph_fr_op = max(float(np.linalg.norm(A_deph[seq] - A_fr_i[seq], ord=2)) for seq in A_deph)
        return (
            dF_d, dB_d, muB_d,
            max_coh_deph_fro, max_coh_deph_op,
            max_deph_fr_fro, max_deph_fr_op,
            A_deph, A_fr_i,
        )

    for k in [2, 3]:
        rc = eval_k_step_comb(U3_th, rhoE_th, Ps_x, k)
        dF_z, dB_z, muB_z, max_cz_f, max_cz_o, max_zf_f, max_zf_o, _, _ = eval_bath_dephased_comb(
            U3_th, rhoE_th, Ps_x, k, deph_projs_single=[P0, P1], returning_slot_only=False
        )
        dF_x, dB_x, muB_x, max_cx_f, max_cx_o, max_xf_f, max_xf_o, _, _ = eval_bath_dephased_comb(
            U3_th, rhoE_th, Ps_x, k, deph_projs_single=Ps_x, returning_slot_only=True
        )
        dF_y, dB_y, muB_y, max_cy_f, max_cy_o, max_yf_f, max_yf_o, _, _ = eval_bath_dephased_comb(
            U3_th, rhoE_th, Ps_x, k, deph_projs_single=Ps_y, returning_slot_only=True
        )
        out["delay3_quantum_coherent_xxz"].append({
            "k": k,
            "coherent_dF": rc["dF_cb"], "coherent_dB": rc["dB_cb"],
            "coherent_mu_rel_B": rc["mu_rel_B"], "coherent_max_comb_fresh_diff": rc["max_comb_fresh_diff"],
            "fresh_dF": rc["dF_fr"], "fresh_dB": rc["dB_fr"],
            "dephased_z_dF": dF_z, "dephased_z_dB": dB_z,
            "dephased_z_mu_rel_B": muB_z,
            "dephased_z_max_fresh_diff_fro": max_zf_f,
            "dephased_z_max_fresh_diff_op": max_zf_o,
            "coherent_vs_dephased_z_max_diff_fro": max_cz_f,
            "coherent_vs_dephased_z_max_diff_op": max_cz_o,
            "dephased_x_dF": dF_x, "dephased_x_dB": dB_x,
            "dephased_x_mu_rel_B": muB_x,
            "dephased_x_max_fresh_diff_fro": max_xf_f,
            "dephased_x_max_fresh_diff_op": max_xf_o,
            "coherent_vs_dephased_x_max_diff_fro": max_cx_f,
            "coherent_vs_dephased_x_max_diff_op": max_cx_o,
            "dephased_y_dF": dF_y, "dephased_y_dB": dB_y,
            "dephased_y_mu_rel_B": muB_y,
            "dephased_y_max_fresh_diff_fro": max_yf_f,
            "dephased_y_max_fresh_diff_op": max_yf_o,
            "coherent_vs_dephased_y_max_diff_fro": max_cy_f,
            "coherent_vs_dephased_y_max_diff_op": max_cy_o,
        })
    assert out["delay3_quantum_coherent_xxz"][0]["coherent_max_comb_fresh_diff"] < 1e-13
    assert out["delay3_quantum_coherent_xxz"][1]["dephased_z_mu_rel_B"] < 1e-13
    assert out["delay3_quantum_coherent_xxz"][1]["dephased_z_max_fresh_diff_fro"] < 1e-13
    assert out["delay3_quantum_coherent_xxz"][1]["dephased_z_max_fresh_diff_op"] < 1e-13
    assert out["delay3_quantum_coherent_xxz"][1]["coherent_mu_rel_B"] > 0.12
    assert abs(out["delay3_quantum_coherent_xxz"][1]["coherent_vs_dephased_z_max_diff_fro"] - 0.02994) < 1e-4
    assert abs(out["delay3_quantum_coherent_xxz"][1]["coherent_vs_dephased_z_max_diff_op"] - 0.02117) < 1e-4
    assert out["delay3_quantum_coherent_xxz"][1]["coherent_vs_dephased_x_max_diff_fro"] < 1e-13
    assert out["delay3_quantum_coherent_xxz"][1]["coherent_vs_dephased_x_max_diff_op"] < 1e-13
    assert out["delay3_quantum_coherent_xxz"][1]["dephased_y_mu_rel_B"] < 1e-13
    assert out["delay3_quantum_coherent_xxz"][1]["dephased_y_max_fresh_diff_fro"] < 1e-13
    assert out["delay3_quantum_coherent_xxz"][1]["coherent_vs_dephased_y_max_diff_fro"] > 0.025

    # 4c. Counter-check: same K=3 XXZ unitary (theta=0.75), same rho_th=diag(0.75, 0.25),
    #     same complete sigma_z-dephasing D_z, but all-sigma_z readouts starting from |0>.
    #     Verifies that diagonal bath populations retained after D_z remain visible under sigma_z readout:
    #       p = 0.75, r = cos^2(0.75), q = p + (1-p) r,
    #       P_retained(000) = q [p + (1-p) r^2],  P_fresh(000) = q^3,  diff = q p (1-p) (1-r)^2.
    dF_zz, dB_zz, muB_zz, max_czz_f, max_czz_o, max_zzf_f, max_zzf_o, A_deph_zz, A_fr_zz = eval_bath_dephased_comb(
        U3_th, rhoE_th, Ps, 3, deph_projs_single=[P0, P1], returning_slot_only=False
    )
    p_th = 0.75
    r_xxz = math.cos(0.75) ** 2
    q_xxz = p_th + (1.0 - p_th) * r_xxz
    P_ret_000_exact = q_xxz * (p_th + (1.0 - p_th) * (r_xxz ** 2))
    P_fr_000_exact = q_xxz ** 3
    P_diff_000_exact = q_xxz * p_th * (1.0 - p_th) * ((1.0 - r_xxz) ** 2)
    P_ret_000_comb = float(np.real(A_deph_zz[(0, 0, 0)][0, 0]))
    P_fr_000_comb = float(np.real(A_fr_zz[(0, 0, 0)][0, 0]))
    # Direct 4D unitary check (step 1 on E1 -> D_z -> step 2 on fresh E2 -> step 3 on returning E1)
    rho_S0 = P0
    rho_SE_1 = np.kron(P0, I2_loc) @ V_heis @ np.kron(rho_S0, rho_th) @ V_heis.conj().T @ np.kron(P0, I2_loc)
    sigma_E1_after1 = np.einsum("aibj,ab->ij", rho_SE_1.reshape(2, 2, 2, 2), np.eye(2))
    sigma_E1_deph = np.diag(np.diag(sigma_E1_after1))
    prob_step2 = float(np.real(np.trace(np.kron(P0, I2_loc) @ V_heis @ np.kron(rho_S0, rho_th) @ V_heis.conj().T)))
    prob_step3_given_1 = float(np.real(np.trace(np.kron(P0, I2_loc) @ V_heis @ np.kron(rho_S0, sigma_E1_deph) @ V_heis.conj().T)))
    P_ret_000_4d = prob_step2 * prob_step3_given_1
    P_fr_000_4d = prob_step2 ** 3
    assert abs(P_ret_000_comb - P_ret_000_exact) < 1e-14
    assert abs(P_fr_000_comb - P_fr_000_exact) < 1e-14
    assert abs(P_ret_000_4d - P_ret_000_exact) < 1e-14
    assert abs(P_fr_000_4d - P_fr_000_exact) < 1e-14
    assert abs((P_ret_000_comb - P_fr_000_comb) - P_diff_000_exact) < 1e-14
    out["delay3_xxz_dz_sigmaz_countercheck"] = {
        "k": 3,
        "theta": 0.75,
        "p_thermal": p_th,
        "r_cos2_theta": r_xxz,
        "q_single_step": q_xxz,
        "P_retained_000_exact": P_ret_000_exact,
        "P_retained_000_8d_comb": P_ret_000_comb,
        "P_retained_000_4d_unitary": P_ret_000_4d,
        "P_fresh_000_exact": P_fr_000_exact,
        "P_fresh_000_8d_comb": P_fr_000_comb,
        "P_fresh_000_4d_unitary": P_fr_000_4d,
        "diff_000_exact": P_diff_000_exact,
        "diff_000_comb": P_ret_000_comb - P_fr_000_comb,
        "max_abs_err_vs_closed_form": max(
            abs(P_ret_000_comb - P_ret_000_exact),
            abs(P_fr_000_comb - P_fr_000_exact),
            abs(P_ret_000_4d - P_ret_000_exact),
            abs(P_fr_000_4d - P_fr_000_exact),
        ),
        "dephased_z_sigmaz_dF": dF_zz,
        "dephased_z_sigmaz_dB": dB_zz,
        "dephased_z_sigmaz_mu_rel_B": muB_zz,
        "dephased_z_sigmaz_max_fresh_diff_fro": max_zzf_f,
        "dephased_z_sigmaz_max_fresh_diff_op": max_zzf_o,
    }

    # 5. Continuous-time coarse-grained QND readout vs retained-trajectory & reset OU colored noise
    # Exact bivariate normal Phi_2(a, a; rho) via Plackett identity (64-pt Gauss-Legendre, 1e-15 accuracy):
    #   Phi_2(a, a; rho) = Phi(a)^2 + (1 / (2 pi)) int_0^{arcsin(rho)} exp(-a^2 / (1 + sin u)) du
    gl_x, gl_w = np.polynomial.legendre.leggauss(64)

    def bvn_sym_cdf(a, rho):
        phi_a = 0.5 * math.erfc(-a / math.sqrt(2.0))
        if abs(rho) < 1e-15:
            return phi_a * phi_a
        u_hi = math.asin(max(-1.0, min(1.0, rho)))
        u_pts = 0.5 * u_hi * (gl_x + 1.0)
        integrand = np.exp(-(a * a) / (1.0 + np.sin(u_pts)))
        return phi_a * phi_a + (0.5 * u_hi / (2.0 * math.pi)) * float(np.sum(gl_w * integrand))

    gamma = 1.0
    p_min = 1e-3
    sigma2 = 0.25
    tau_c = 10.0
    out["ou_quasistatic_scan"] = []
    for T in [0.25, 0.5, 1.0, 2.0, 3.5, 5.0, 7.5, 10.0, 12.0, 20.0, 40.0, 60.0, 80.0]:
        e_M = 0.5 * math.erfc(math.sqrt(gamma * T))
        unres_sum = 2.0 * (1.0 - e_M)
        dF_reg_M = (e_M * (1.0 - e_M) / max(e_M, p_min))
        var_M = 1.0 / (2.0 * gamma * T)
        var_OU = 2.0 * sigma2 * (tau_c / T) * (1.0 - (tau_c / T) * (1.0 - math.exp(-T / tau_c)))
        V_tot = var_M + var_OU
        C_12 = sigma2 * ((tau_c / T) ** 2) * ((1.0 - math.exp(-T / tau_c)) ** 2)
        rho_12 = C_12 / V_tot
        a_thr = -1.0 / math.sqrt(V_tot)
        e_OU = 0.5 * math.erfc(1.0 / math.sqrt(2.0 * V_tot))
        q_OU = bvn_sym_cdf(a_thr, rho_12)
        dF_reg_OU_reset = (e_OU * (1.0 - e_OU)) / max(e_OU, p_min)
        dF_reg_OU_retained = (e_OU - q_OU) / max(e_OU, p_min)
        # Variance-matched white-noise control: gamma_eff = 1 / (2 T V_tot) => identical single-window e_WM = e_OU
        gamma_eff_wm = 1.0 / (2.0 * T * V_tot)
        e_WM = 0.5 * math.erfc(math.sqrt(gamma_eff_wm * T))
        dF_reg_white_matched = (e_WM * (1.0 - e_WM)) / max(e_WM, p_min)
        assert abs(e_WM - e_OU) < 1e-15
        assert abs(dF_reg_white_matched - dF_reg_OU_reset) < 1e-15
        assert unres_sum >= 1.0
        assert dF_reg_OU_retained <= dF_reg_OU_reset + 1e-12
        if abs(T - 12.0) < 1e-12:
            assert abs(V_tot - 0.21569243) < 1e-6
            assert abs(rho_12 - 0.3930571) < 1e-5
            assert abs(dF_reg_OU_retained - 0.895541) < 2e-5
            assert abs(dF_reg_OU_reset - 0.984348) < 2e-5
        out["continuous_time_qnd"].append({
            "T": T, "e_Markov": e_M, "unrestricted_sum": unres_sum,
            "floor_reg_Markov": dF_reg_M,
            "V_tot_OU": V_tot, "rho_12_OU": rho_12, "e_OU": e_OU, "q_joint_OU": q_OU,
            "floor_reg_OU_retained": dF_reg_OU_retained,
            "floor_reg_OU_reset": dF_reg_OU_reset,
            "gamma_eff_white_matched": gamma_eff_wm,
            "floor_reg_white_matched": dF_reg_white_matched,
        })

    # Quasi-static tau_c/T -> infty control at fixed T = 5.0 (showing correlated-error suppression)
    T_qs = 5.0
    var_M_qs = 1.0 / (2.0 * gamma * T_qs)
    for tc_val in [1.0, 5.0, 10.0, 50.0, 200.0, 1000.0]:
        var_ou_q = 2.0 * sigma2 * (tc_val / T_qs) * (1.0 - (tc_val / T_qs) * (1.0 - math.exp(-T_qs / tc_val)))
        V_q = var_M_qs + var_ou_q
        C_q = sigma2 * ((tc_val / T_qs) ** 2) * ((1.0 - math.exp(-T_qs / tc_val)) ** 2)
        rho_q = C_q / V_q
        e_q = 0.5 * math.erfc(1.0 / math.sqrt(2.0 * V_q))
        q_q = bvn_sym_cdf(-1.0 / math.sqrt(V_q), rho_q)
        out["ou_quasistatic_scan"].append({
            "T": T_qs, "tau_c": tc_val, "rho_12": rho_q, "e_OU": e_q, "q_joint": q_q,
            "floor_reg_retained": (e_q - q_q) / max(e_q, p_min),
            "floor_reg_reset": (e_q * (1.0 - e_q)) / max(e_q, p_min),
        })

    return out


# =============================================================================
# MODULE N4: Theorem 4 — Covariant Operator-Valued Riesz & U(5) Bosonic YM Backreaction
# =============================================================================
def build_R2(Xs):
    N = Xs[0].shape[0]
    I_N = np.eye(N, dtype=complex)
    Xt = [X - (np.trace(X) / N) * I_N for X in Xs]
    R2 = herm(sum(A @ A for A in Xt))
    return Xt, R2


def riesz_split(Xs):
    N = Xs[0].shape[0]
    Xt, R2 = build_R2(Xs)
    evals, evecs = eigh(R2)
    gap = float(evals[-1] - evals[-2])
    v_P = evecs[:, -1:]
    P_P = v_P @ v_P.conj().T
    P_BH = np.eye(N, dtype=complex) - P_P
    return Xt, R2, evals, evecs, gap, P_BH, P_P


def run_N4():
    out = {
        "n2_obstruction": [],
        "covariant_identities": [],
        "fuzzy_sphere_born_huang": [],
        "yoshida_u5_backreaction": {},
    }

    # 1. N=2 exact Z_2 obstruction across D in {2, 3, 5, 9}
    rng = np.random.default_rng(20261202)
    for D in [2, 3, 5, 9]:
        max_gap = 0.0
        for _ in range(5):
            Xs2 = [herm(rng.standard_normal((2, 2)) + 1j * rng.standard_normal((2, 2))) for _ in range(D)]
            _, _, _, _, gap2, _, _ = riesz_split(Xs2)
            max_gap = max(max_gap, gap2)
        assert max_gap < 1e-13
        out["n2_obstruction"].append({"D": D, "max_gap_over_5_configs": max_gap})

    # 2. Covariant Riesz algebraic identities & Faddeev-Popov across N in {3, 4, 5, 6, 8}
    for N in [3, 4, 5, 6, 8]:
        D = 3
        r = 4.5
        Xs = []
        for I in range(D):
            M = np.zeros((N, N), dtype=complex)
            B = 0.3 * herm(rng.standard_normal((N - 1, N - 1)) + 1j * rng.standard_normal((N - 1, N - 1)))
            M[:N - 1, :N - 1] = B
            if I == 0:
                M[N - 1, N - 1] = r
            w = 0.2 * (rng.standard_normal(N - 1) + 1j * rng.standard_normal(N - 1))
            M[:N - 1, N - 1] = w
            M[N - 1, :N - 1] = w.conj()
            Xs.append(M)
        Xt, R2, ev, vec, gap, PB, PP = riesz_split(Xs)
        U = expm(1j * herm(rng.standard_normal((N, N)) + 1j * rng.standard_normal((N, N))))
        Xs_rot = [U @ X @ U.conj().T for X in Xs]
        Xt_r, _, _, _, _, PB_r, PP_r = riesz_split(Xs_rot)

        cov_err = float(np.linalg.norm(PB_r - U @ PB @ U.conj().T, ord="fro"))
        X_BH = [PB @ Xt[I] @ PB for I in range(D)]
        X_P = [PP @ Xt[I] @ PP for I in range(D)]
        W = [PB @ Xt[I] @ PP for I in range(D)]
        sylv_err = float(np.linalg.norm(sum(X_BH[I] @ W[I] + W[I] @ X_P[I] for I in range(D)), ord="fro"))
        B_r = sum(X_BH[I] @ W[I] - W[I] @ X_P[I] for I in range(D))
        bfg_err = float(np.linalg.norm(B_r - 2.0 * sum(X_BH[I] @ W[I] for I in range(D)), ord="fro"))
        B_rot = sum((PB_r @ Xt_r[I] @ PB_r) @ (PB_r @ Xt_r[I] @ PP_r)
                    - (PB_r @ Xt_r[I] @ PP_r) @ (PP_r @ Xt_r[I] @ PP_r) for I in range(D))
        bfg_inv_err = abs(float(np.linalg.norm(B_r, ord="fro")) - float(np.linalg.norm(B_rot, ord="fro")))

        xP_v = np.array([float(np.real(np.trace(X_P[I]))) for I in range(D)])
        xP_n = float(np.linalg.norm(xP_v))
        eP = xP_v / xP_n
        W_par = sum(eP[I] * W[I] for I in range(D))
        X_BH_par = sum(eP[I] * X_BH[I] for I in range(D))
        W_perp = [W[I] - eP[I] * W_par for I in range(D)]
        wpar_err = float(np.linalg.norm((xP_n * PB + X_BH_par) @ W_par
                                        + sum(X_BH[I] @ W_perp[I] for I in range(D)), ord="fro"))

        # Fixed-projector radial-block gauge slice P_0 R^2(X) P_0^perp = 0:
        # Audit ALL 2*(N-1) real coset directions (Re-symmetric + Im-antisymmetric)!
        vP = vec[:, -1]
        VB = vec[:, :-1]
        M_FP_num = np.zeros((N - 1, N - 1), dtype=complex)
        J_FP_real = np.zeros((2 * (N - 1), 2 * (N - 1)), dtype=float)
        eps_fd = 1e-7
        for k_i in range(N - 1):
            Lam = np.outer(VB[:, k_i], vP.conj())
            # Real coset direction 1: L_R = |v_k><v_P| + |v_P><v_k|
            L_re = Lam + Lam.conj().T
            Up = expm(1j * eps_fd * L_re)
            Um = expm(-1j * eps_fd * L_re)
            _, R2p = build_R2([Up @ X @ Up.conj().T for X in Xs])
            _, R2m = build_R2([Um @ X @ Um.conj().T for X in Xs])
            d_re = VB.conj().T @ ((R2p - R2m) / (2.0 * eps_fd)) @ vP
            M_FP_num[:, k_i] = d_re
            J_FP_real[:N - 1, k_i] = np.real(d_re)
            J_FP_real[N - 1:, k_i] = np.imag(d_re)
            # Real coset direction 2: L_I = i (|v_k><v_P| - |v_P><v_k|)
            L_im = 1j * (Lam - Lam.conj().T)
            Up2 = expm(1j * eps_fd * L_im)
            Um2 = expm(-1j * eps_fd * L_im)
            _, R2p2 = build_R2([Up2 @ X @ Up2.conj().T for X in Xs])
            _, R2m2 = build_R2([Um2 @ X @ Um2.conj().T for X in Xs])
            d_im = VB.conj().T @ ((R2p2 - R2m2) / (2.0 * eps_fd)) @ vP
            J_FP_real[:N - 1, (N - 1) + k_i] = np.real(d_im)
            J_FP_real[N - 1:, (N - 1) + k_i] = np.imag(d_im)
        M_FP_ex = 1j * np.diag(ev[-1] - ev[:-1])
        fp_err = float(np.linalg.norm(M_FP_num - M_FP_ex, ord="fro"))
        det_C = float(np.prod(ev[-1] - ev[:-1]))
        det_R_exact = det_C ** 2
        det_R_num = abs(float(np.linalg.det(J_FP_real)))
        fp_real_rel_err = abs(det_R_num - det_R_exact) / max(det_R_exact, 1e-30)
        assert cov_err < 1e-13 and sylv_err < 1e-13 and bfg_err < 1e-13
        assert bfg_inv_err < 1e-13 and wpar_err < 1e-13 and fp_err < 1e-6 and fp_real_rel_err < 1e-6
        out["covariant_identities"].append({
            "N": N, "gap": gap, "cov_err": cov_err, "sylv_err": sylv_err,
            "bfg_id_err": bfg_err, "bfg_inv_err": bfg_inv_err, "wpar_err": wpar_err,
            "fp_fd_err": fp_err, "fp_real_jac_rel_err": fp_real_rel_err,
            "B_riesz_norm": float(np.linalg.norm(B_r, ord="fro")),
            "det_FP_complex_exact": det_C,
            "det_FP_real_exact": det_R_exact,
        })

    # 3. Fuzzy sphere (j = 1, N = 4) Kato / Born-Huang geometric potential divergence
    j = 1.0
    N_BH = 3
    N_fs = 4
    Jx = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], dtype=complex) / math.sqrt(2.0)
    Jy = np.array([[0, -1j, 0], [1j, 0, -1j], [0, 1j, 0]], dtype=complex) / math.sqrt(2.0)
    Jz = np.diag([1.0, 0.0, -1.0]).astype(complex)
    Js = [Jx, Jy, Jz]
    R_BH_fs = math.sqrt(j * (j + 1.0))
    r_crit = (2.0 * j + math.sqrt(4.0 * j ** 2 + 4.0 * N_fs * (N_fs - 2) * R_BH_fs ** 2)) / (2.0 * (N_fs - 2))

    basis = []
    for a in range(N_fs):
        E = np.zeros((N_fs, N_fs), dtype=complex); E[a, a] = 1.0
        basis.append(E)
    for a in range(N_fs):
        for b in range(a + 1, N_fs):
            Er = np.zeros((N_fs, N_fs), dtype=complex); Er[a, b] = Er[b, a] = 1.0 / math.sqrt(2.0)
            Ei = np.zeros((N_fs, N_fs), dtype=complex); Ei[a, b] = 1j / math.sqrt(2.0); Ei[b, a] = -1j / math.sqrt(2.0)
            basis.extend([Er, Ei])

    for dr in [2.5, 1.5, 1.0, 0.5, 0.25, 0.1, 0.04, 0.02]:
        rr = r_crit + dr
        X_fs = [np.zeros((N_fs, N_fs), dtype=complex) for _ in range(3)]
        for I in range(3):
            X_fs[I][:N_BH, :N_BH] = Js[I]
        X_fs[0][N_BH, N_BH] = rr
        Xt_f, _, ev_f, vec_f, gap_f, _, _ = riesz_split(X_fs)
        vP_f = vec_f[:, -1]
        VB_f = vec_f[:, :-1]
        gaps_k = ev_f[-1] - ev_f[:-1]
        V_ex = 0.0
        V_fd = None
        do_fd = dr in [1.0, 0.1]
        if do_fd:
            V_fd = 0.0
        h_fd = 1e-6
        for I in range(3):
            for E_al in basis:
                Et = E_al - (np.trace(E_al) / N_fs) * np.eye(N_fs)
                dR2 = Xt_f[I] @ Et + Et @ Xt_f[I]
                proj = VB_f.conj().T @ dR2 @ vP_f
                V_ex += float(np.sum((np.abs(proj) ** 2) / (gaps_k ** 2)))
                if do_fd:
                    Xp = [X.copy() for X in X_fs]; Xp[I] += h_fd * E_al
                    Xm = [X.copy() for X in X_fs]; Xm[I] -= h_fd * E_al
                    _, _, _, _, _, _, PPp = riesz_split(Xp)
                    _, _, _, _, _, _, PPm = riesz_split(Xm)
                    V_fd += 0.5 * float(np.linalg.norm((PPp - PPm) / (2.0 * h_fd), ord="fro") ** 2)
        if do_fd:
            assert abs(V_ex - V_fd) / V_ex < 1e-6
        out["fuzzy_sphere_born_huang"].append({
            "r": rr, "r_crit": r_crit, "Delta_gap": gap_f,
            "V_geom_exact": V_ex, "V_geom_fd": V_fd, "V_geom_times_gap2": V_ex * (gap_f ** 2),
        })
    # Exact Delta_gap -> 0+ analytical asymptote c(r_crit) for j=1, N=4
    X_crit = [np.zeros((N_fs, N_fs), dtype=complex) for _ in range(3)]
    for I in range(3):
        X_crit[I][:N_BH, :N_BH] = Js[I]
    X_crit[0][N_BH, N_BH] = r_crit
    Xt_c = [X - (np.trace(X) / N_fs) * np.eye(N_fs) for X in X_crit]
    vP_c = np.array([0.0, 0.0, 0.0, 1.0], dtype=complex)
    _, vecJ = eigh(Jx)
    v_star_c = np.zeros(N_fs, dtype=complex)
    v_star_c[:N_BH] = vecJ[:, 0]
    c_asymp = 0.0
    for I in range(3):
        for E_al in basis:
            Et = E_al - (np.trace(E_al) / N_fs) * np.eye(N_fs)
            dR2 = Xt_c[I] @ Et + Et @ Xt_c[I]
            c_asymp += float(abs(np.vdot(v_star_c, dR2 @ vP_c)) ** 2)
    out["fuzzy_sphere_asymptote"] = {"r_crit": r_crit, "c_exact_gap_to_zero": c_asymp}

    # 3b. Exact closed-form Born-Huang numerator N_k(X) identity check AND N=3, D=2 antipodal counterexample
    # N_k(X) = ||r_P + r_k||^2 + Var_{v_P}(X~) + Var_{v_k}(X~) - (4/N) sum_I |<v_k|X~^I|v_P>|^2
    def closed_form_V_geom(Xs_in):
        N_in = Xs_in[0].shape[0]
        D_in = len(Xs_in)
        Xt_in, R2_in, ev_in, vec_in, gap_in, _, _ = riesz_split(Xs_in)
        vP_in = vec_in[:, -1]
        rP = np.array([float(np.real(np.vdot(vP_in, Xt_in[I] @ vP_in))) for I in range(D_in)])
        Lam_out = float(ev_in[-1])
        V_cf = 0.0
        N_ks = []
        for k_i in range(N_in - 1):
            vk = vec_in[:, k_i]
            rk = np.array([float(np.real(np.vdot(vk, Xt_in[I] @ vk))) for I in range(D_in)])
            var_P = Lam_out - float(np.dot(rP, rP))
            var_k = float(ev_in[k_i]) - float(np.dot(rk, rk))
            off_sq = sum(float(abs(np.vdot(vk, Xt_in[I] @ vP_in)) ** 2) for I in range(D_in))
            Nk = float(np.dot(rP + rk, rP + rk)) + var_P + var_k - (4.0 / N_in) * off_sq
            N_ks.append(Nk)
            V_cf += Nk / ((Lam_out - float(ev_in[k_i])) ** 2)
        return V_cf, N_ks, gap_in, float(np.prod(Lam_out - ev_in[:-1]) ** 2)

    # Verify closed-form N_k(X) against explicit fuzzy-sphere basis sum (< 1e-12)
    X_fs_chk = [np.zeros((N_fs, N_fs), dtype=complex) for _ in range(3)]
    for I in range(3):
        X_fs_chk[I][:N_BH, :N_BH] = Js[I]
    X_fs_chk[0][N_BH, N_BH] = r_crit + 0.1
    V_cf_fs, _, _, _ = closed_form_V_geom(X_fs_chk)
    V_ex_fs_01 = [r["V_geom_exact"] for r in out["fuzzy_sphere_born_huang"] if abs(r["r"] - (r_crit + 0.1)) < 1e-12][0]
    assert abs(V_cf_fs - V_ex_fs_01) < 1e-11

    # Antipodal counterexample: N=3, D=2, X~^1 = diag(1+t, -1, -t), X~^2 = 0 (0 < t < 1/2)
    # Gap -> 0 and det_R(M_FP) -> 0, yet Delta V_geom(t) = (2+t)^{-2} + (1+2t)^{-2} -> 5/4 (FINITE!)
    basis3 = []
    for a in range(3):
        E = np.zeros((3, 3), dtype=complex); E[a, a] = 1.0
        basis3.append(E)
    for a in range(3):
        for b in range(a + 1, 3):
            Er = np.zeros((3, 3), dtype=complex); Er[a, b] = Er[b, a] = 1.0 / math.sqrt(2.0)
            Ei = np.zeros((3, 3), dtype=complex); Ei[a, b] = 1j / math.sqrt(2.0); Ei[b, a] = -1j / math.sqrt(2.0)
            basis3.extend([Er, Ei])

    out["antipodal_counterexample"] = []
    h_fd3 = 1e-6
    for t_val in [0.4, 0.2, 0.1, 0.05, 0.01, 0.001]:
        X_ap = [np.diag([1.0 + t_val, -1.0, -t_val]).astype(complex), np.zeros((3, 3), dtype=complex)]
        V_cf_ap, Nks_ap, gap_ap, detR_ap = closed_form_V_geom(X_ap)
        V_ana = 1.0 / ((2.0 + t_val) ** 2) + 1.0 / ((1.0 + 2.0 * t_val) ** 2)
        V_fd_ap = None
        if t_val in [0.1, 0.01, 0.001]:
            V_fd_ap = 0.0
            for I in range(2):
                for E_al in basis3:
                    Xp = [X.copy() for X in X_ap]; Xp[I] += h_fd3 * E_al
                    Xm = [X.copy() for X in X_ap]; Xm[I] -= h_fd3 * E_al
                    _, _, _, _, _, _, PPp = riesz_split(Xp)
                    _, _, _, _, _, _, PPm = riesz_split(Xm)
                    V_fd_ap += 0.5 * float(np.linalg.norm((PPp - PPm) / (2.0 * h_fd3), ord="fro") ** 2)
            assert abs(V_fd_ap - V_ana) < 1e-6
        assert abs(V_cf_ap - V_ana) < 1e-12
        out["antipodal_counterexample"].append({
            "t": t_val, "Delta_gap": gap_ap, "det_FP_real": detR_ap,
            "V_geom_analytic": V_ana, "V_geom_closed_form": V_cf_ap,
            "V_geom_fd": V_fd_ap, "N_k_colliding": Nks_ap[-1],
        })
    out["closed_form_numerator_fuzzy_err"] = abs(V_cf_fs - V_ex_fs_01)

    # 3c. Counterexample 1: N=3, D=2 localized antipodal Delta^{-1} divergence (0 < t < 1)
    # X~^1 = diag(1, -1, 0), X~^2 = diag(t, 0, -t) => d_2 = Delta = t^2, N_2 = t^2 -> 0,
    # d_3 = 1, N_3 = 1 => Delta V_geom = 1 + t^{-2} = 1 + Delta^{-1} -> infty, Delta^2 V = t^4 + t^2 -> 0.
    out["antipodal_inv_gap_counterexample"] = []
    h_fd_ce = 1e-7
    for t_val in [0.5, 0.3, 0.2, 0.1, 0.05]:
        X_inv = [
            np.diag([1.0, -1.0, 0.0]).astype(complex),
            np.diag([t_val, 0.0, -t_val]).astype(complex),
        ]
        assert abs(np.trace(X_inv[0])) < 1e-15 and abs(np.trace(X_inv[1])) < 1e-15
        V_cf_inv, Nks_inv, gap_inv, detR_inv = closed_form_V_geom(X_inv)
        V_ana_inv = 1.0 + 1.0 / (t_val ** 2)
        d2_ana = t_val ** 2
        weighted_ana = (t_val ** 4) + (t_val ** 2)
        assert abs(gap_inv - d2_ana) < 1e-14
        assert abs(Nks_inv[-1] - d2_ana) < 1e-14
        assert abs(V_cf_inv - V_ana_inv) / V_ana_inv < 1e-12
        assert abs((gap_inv ** 2) * V_cf_inv - weighted_ana) < 1e-13
        V_fd_inv = None
        V_fd_rel_err = None
        if t_val in [0.2, 0.1, 0.05]:
            V_fd_inv = 0.0
            for I in range(2):
                for E_al in basis3:
                    Xp = [X.copy() for X in X_inv]; Xp[I] += h_fd_ce * E_al
                    Xm = [X.copy() for X in X_inv]; Xm[I] -= h_fd_ce * E_al
                    _, _, _, _, _, _, PPp = riesz_split(Xp)
                    _, _, _, _, _, _, PPm = riesz_split(Xm)
                    V_fd_inv += 0.5 * float(np.linalg.norm((PPp - PPm) / (2.0 * h_fd_ce), ord="fro") ** 2)
            V_fd_rel_err = abs(V_fd_inv - V_ana_inv) / V_ana_inv
            assert V_fd_rel_err < 1e-6
        out["antipodal_inv_gap_counterexample"].append({
            "t": t_val, "Delta_gap": gap_inv, "det_FP_real": detR_inv,
            "N_2": Nks_inv[-1], "V_geom_analytic": V_ana_inv,
            "V_geom_closed_form": V_cf_inv, "V_geom_fd": V_fd_inv,
            "V_geom_fd_rel_err": V_fd_rel_err,
            "Delta2_times_V_geom": (gap_inv ** 2) * V_cf_inv,
        })

    # 3d. Counterexample 2: N=4, D=2 multi-level different-rate collision (0 < t < 1/2)
    # Positions: (1+t^2, 0), (-1, 0), (-t^2/2, 1-t), (-t^2/2, -1+t)
    # d_2 = Delta = 2t^2 + t^4, N_2 = t^4 (N_2/d_2^2 = (2+t^2)^{-2} -> 1/4),
    # d_{3,4} = 2t + t^2 + (3/4)t^4 >> Delta, N_{3,4} = (1+t^2/2)^2 + (1-t)^2 -> 2 > 0,
    # => Delta V_geom ~ t^{-2} ~ 2 Delta^{-1} -> infty yet Delta^2 Delta V_geom < 5 t^2 -> 0.
    out["multilevel_rate_mismatch_counterexample"] = []
    for t_val in [0.2, 0.1, 0.05, 0.01]:
        X_ml = [
            np.diag([1.0 + t_val ** 2, -1.0, -0.5 * (t_val ** 2), -0.5 * (t_val ** 2)]).astype(complex),
            np.diag([0.0, 0.0, 1.0 - t_val, -(1.0 - t_val)]).astype(complex),
        ]
        assert abs(np.trace(X_ml[0])) < 1e-15 and abs(np.trace(X_ml[1])) < 1e-15
        V_cf_ml, Nks_ml, gap_ml, detR_ml = closed_form_V_geom(X_ml)
        d2_ml = 2.0 * (t_val ** 2) + (t_val ** 4)
        d34_ml = 2.0 * t_val + (t_val ** 2) + 0.75 * (t_val ** 4)
        N2_ml = t_val ** 4
        N34_ml = ((1.0 + 0.5 * (t_val ** 2)) ** 2) + ((1.0 - t_val) ** 2)
        V_ana_ml = 1.0 / ((2.0 + t_val ** 2) ** 2) + 2.0 * N34_ml / (d34_ml ** 2)
        weighted_ml = (d2_ml ** 2) * V_ana_ml
        assert abs(gap_ml - d2_ml) < 1e-14
        assert abs(Nks_ml[-1] - N2_ml) < 1e-14
        assert abs((Nks_ml[0] + Nks_ml[1]) - 2.0 * N34_ml) < 1e-12
        assert abs(V_cf_ml - V_ana_ml) / V_ana_ml < 1e-11
        assert abs((gap_ml ** 2) * V_cf_ml - weighted_ml) < 1e-12
        assert V_ana_ml >= 1.0 / (4.0 * (t_val ** 2))
        assert weighted_ml < 5.0 * (t_val ** 2)
        V_fd_ml = None
        V_fd_ml_rel_err = None
        if t_val in [0.1, 0.05, 0.01]:
            V_fd_ml = 0.0
            for I in range(2):
                for E_al in basis:
                    Xp = [X.copy() for X in X_ml]; Xp[I] += h_fd_ce * E_al
                    Xm = [X.copy() for X in X_ml]; Xm[I] -= h_fd_ce * E_al
                    _, _, _, _, _, _, PPp = riesz_split(Xp)
                    _, _, _, _, _, _, PPm = riesz_split(Xm)
                    V_fd_ml += 0.5 * float(np.linalg.norm((PPp - PPm) / (2.0 * h_fd_ce), ord="fro") ** 2)
            V_fd_ml_rel_err = abs(V_fd_ml - V_ana_ml) / V_ana_ml
            assert V_fd_ml_rel_err < 1e-5
        out["multilevel_rate_mismatch_counterexample"].append({
            "t": t_val, "d2_Delta_gap": gap_ml, "d34_gap": d34_ml,
            "det_FP_real": detR_ml, "N_2": Nks_ml[-1],
            "N_2_over_d2_sq": N2_ml / (d2_ml ** 2),
            "N_34_each": N34_ml, "V_geom_analytic": V_ana_ml,
            "V_geom_closed_form": V_cf_ml, "V_geom_fd": V_fd_ml,
            "V_geom_fd_rel_err": V_fd_ml_rel_err,
            "Delta2_times_V_geom": weighted_ml,
        })

    # 3e. Intermediate-exponent family: N=3, D=2, r_1=(1+t^4, t), r_2=(-1, t), r_3=(-t^4, -2t)
    # Exact traceless diagonal family: Delta = d_2 = 2t^4 + t^8, N_2 = 4t^2 + t^8,
    # d_3 = 1 - 3t^2 + 2t^4, N_3 = 1 + t^2 => Delta^{3/2} * Delta V_geom -> 2*sqrt(2).
    out["intermediate_3_2_counterexample"] = []
    for t_val in [0.3, 0.2, 0.1, 0.05]:
        X_32 = [
            np.diag([1.0 + t_val ** 4, -1.0, -(t_val ** 4)]).astype(complex),
            np.diag([t_val, t_val, -2.0 * t_val]).astype(complex),
        ]
        assert abs(np.trace(X_32[0])) < 1e-15 and abs(np.trace(X_32[1])) < 1e-15
        V_cf_32, Nks_32, gap_32, detR_32 = closed_form_V_geom(X_32)
        d2_32 = 2.0 * (t_val ** 4) + (t_val ** 8)
        d3_32 = 1.0 - 3.0 * (t_val ** 2) + 2.0 * (t_val ** 4)
        N2_32 = 4.0 * (t_val ** 2) + (t_val ** 8)
        N3_32 = 1.0 + (t_val ** 2)
        V_ana_32 = N2_32 / (d2_32 ** 2) + N3_32 / (d3_32 ** 2)
        assert abs(gap_32 - d2_32) < 1e-14
        assert abs(Nks_32[-1] - N2_32) < 1e-14
        assert abs(V_cf_32 - V_ana_32) / V_ana_32 < 1e-11
        h_32 = 1e-8 if t_val <= 0.1 else 1e-7
        V_fd_32 = 0.0
        for I in range(2):
            for E_al in basis3:
                Xp = [X.copy() for X in X_32]; Xp[I] += h_32 * E_al
                Xm = [X.copy() for X in X_32]; Xm[I] -= h_32 * E_al
                _, _, _, _, _, _, PPp = riesz_split(Xp)
                _, _, _, _, _, _, PPm = riesz_split(Xm)
                V_fd_32 += 0.5 * float(np.linalg.norm((PPp - PPm) / (2.0 * h_32), ord="fro") ** 2)
        V_fd_32_rel_err = abs(V_fd_32 - V_ana_32) / V_ana_32
        assert V_fd_32_rel_err < 1e-6
        out["intermediate_3_2_counterexample"].append({
            "t": t_val, "Delta_gap": gap_32, "det_FP_real": detR_32,
            "N_2": Nks_32[-1], "V_geom_analytic": V_ana_32,
            "V_geom_closed_form": V_cf_32, "V_geom_fd": V_fd_32,
            "V_geom_fd_rel_err": V_fd_32_rel_err,
            "Delta_3_2_times_V_geom": (gap_32 ** 1.5) * V_ana_32,
            "exact_asymptote_2sqrt2": 2.0 * math.sqrt(2.0),
        })

    # 4. Real-time 4th-order Yoshida symplectic U(5) bosonic YM backreaction
    #    Per-step observable & extrema evaluation (dt=0.005 and dt=0.0025 across all 5 seeds)
    #    plus independent continuous-time DOP853 (rtol=1e-11, atol=1e-13) dense-output cross-check.
    N_BHs, Ns, Ds, gs = 4, 5, 3, 1.0

    def init_u5_ic(seed_val):
        rng_y = np.random.default_rng(seed_val)
        Xs = [np.zeros((Ns, Ns), dtype=complex) for _ in range(Ds)]
        Ps = [np.zeros((Ns, Ns), dtype=complex) for _ in range(Ds)]
        for I in range(Ds):
            B = 0.35 * herm(rng_y.standard_normal((N_BHs, N_BHs)) + 1j * rng_y.standard_normal((N_BHs, N_BHs)))
            B -= (np.trace(B) / N_BHs) * np.eye(N_BHs)
            Xs[I][:N_BHs, :N_BHs] = B
        Xs[0][N_BHs, N_BHs] = 4.5
        w_seed = np.array([0.08, -0.05j, 0.06, 0.04j], dtype=complex)
        Xs[1][:N_BHs, N_BHs] = w_seed
        Xs[1][N_BHs, :N_BHs] = w_seed.conj()
        Ps[0][N_BHs, N_BHs] = -0.35
        Ps[0][:N_BHs, :N_BHs] = (0.35 / N_BHs) * np.eye(N_BHs)
        return Xs, Ps

    def u5_forces(X):
        F = []
        for I in range(Ds):
            acc = np.zeros((Ns, Ns), dtype=complex)
            for J in range(Ds):
                if J == I:
                    continue
                C = X[J] @ X[I] - X[I] @ X[J]
                acc += X[J] @ C - C @ X[J]
            F.append(-gs ** 2 * acc)
        return F

    def u5_energy(X, P):
        T_k = 0.5 * sum(float(np.real(np.trace(P[I] @ P[I]))) for I in range(Ds))
        V_p = 0.0
        for I in range(Ds):
            for J in range(Ds):
                if J == I:
                    continue
                C = X[I] @ X[J] - X[J] @ X[I]
                V_p -= 0.25 * gs ** 2 * float(np.real(np.trace(C @ C)))
        return T_k + V_p

    def u5_gauss_norm(X, P):
        return float(np.linalg.norm(sum(X[I] @ P[I] - P[I] @ X[I] for I in range(Ds)), ord="fro"))

    def u5_eval_obs(Xs):
        Xt, R2, _, _, gap, PB, PP = riesz_split(Xs)
        xPv = np.array([float(np.real(np.trace(PP @ Xt[I] @ PP))) for I in range(Ds)])
        r_eff = float(np.linalg.norm(xPv)) * Ns / N_BHs
        R_rms = math.sqrt(float(np.real(np.trace(PB @ R2 @ PB))) / N_BHs)
        Wl = [PB @ Xt[I] @ PP for I in range(Ds)]
        XBl = [PB @ Xt[I] @ PB for I in range(Ds)]
        # Cluster-CM-centered intrinsic cluster coordinates: Xhat_BH^I = X_BH^I - (Tr(X_BH^I)/N_BH) P_BH
        XBl_intr = [XBl[I] - (float(np.real(np.trace(XBl[I]))) / N_BHs) * PB for I in range(Ds)]
        R_intr = math.sqrt(sum(float(np.real(np.trace(A @ A))) for A in XBl_intr) / N_BHs)
        W_n = math.sqrt(sum(float(np.linalg.norm(w, "fro") ** 2) for w in Wl))
        B_n = float(np.linalg.norm(2.0 * sum(XBl[I] @ Wl[I] for I in range(Ds)), "fro"))
        Gm = np.array([[float(np.real(np.trace(XBl[I] @ XBl[J]))) / N_BHs for J in range(Ds)] for I in range(Ds)])
        lminG = float(np.min(eigh(Gm, eigvals_only=True)))
        Gm_intr = np.array([[float(np.real(np.trace(XBl_intr[I] @ XBl_intr[J]))) / N_BHs for J in range(Ds)] for I in range(Ds)])
        lminG_intr = float(np.min(eigh(Gm_intr, eigvals_only=True)))
        return {
            "r_probe": r_eff, "R_BH_rms": R_rms, "R_BH_intr": R_intr,
            "Delta_gap": gap, "W_norm": W_n, "B_riesz_norm": B_n,
            "lambda_min_G": lminG, "lambda_min_G_intr": lminG_intr,
        }

    def run_yoshida_sim(dt_val, T_tot=12.0, seed_val=2026, plot_dt=0.025):
        Xs, Ps = init_u5_ic(seed_val)
        cbrt2 = 2.0 ** (1.0 / 3.0)
        w1 = 1.0 / (2.0 - cbrt2)
        w0 = -cbrt2 * w1
        cy = [w1 / 2.0, (w0 + w1) / 2.0, (w0 + w1) / 2.0, w1 / 2.0]
        dy = [w1, w0, w1]

        E0 = u5_energy(Xs, Ps)
        n_steps = int(round(T_tot / dt_val))
        all_rows = []
        max_dE, max_G = 0.0, 0.0
        for st in range(n_steps + 1):
            t_now = st * dt_val
            Et = u5_energy(Xs, Ps)
            Gt = u5_gauss_norm(Xs, Ps)
            max_dE = max(max_dE, abs(Et - E0))
            max_G = max(max_G, Gt)
            obs = u5_eval_obs(Xs)
            obs["t"] = round(t_now, 6)
            all_rows.append(obs)
            if st < n_steps:
                for s_i in range(3):
                    for I in range(Ds):
                        Xs[I] += cy[s_i] * dt_val * Ps[I]
                    Fs = u5_forces(Xs)
                    for I in range(Ds):
                        Ps[I] += dy[s_i] * dt_val * Fs[I]
                for I in range(Ds):
                    Xs[I] += cy[3] * dt_val * Ps[I]

        idx_min_gap = min(range(len(all_rows)), key=lambda i: all_rows[i]["Delta_gap"])
        idx_max_W = max(range(len(all_rows)), key=lambda i: all_rows[i]["W_norm"])
        idx_max_B = max(range(len(all_rows)), key=lambda i: all_rows[i]["B_riesz_norm"])
        idx_min_r_probe = min(range(len(all_rows)), key=lambda i: all_rows[i]["r_probe"])
        idx_min_R_rms = min(range(len(all_rows)), key=lambda i: all_rows[i]["R_BH_rms"])
        idx_min_R_intr = min(range(len(all_rows)), key=lambda i: all_rows[i]["R_BH_intr"])
        idx_max_R_intr_post = max(range(idx_min_R_intr, len(all_rows)), key=lambda i: all_rows[i]["R_BH_intr"])
        idx_min_lminG = min(range(len(all_rows)), key=lambda i: all_rows[i]["lambda_min_G"])
        idx_min_lminG_intr = min(range(len(all_rows)), key=lambda i: all_rows[i]["lambda_min_G_intr"])

        # Inject all local minima & maxima of every plotted curve so no encounter valley or spike is clipped
        local_ext_idxs = []
        for obs_key in ("r_probe", "R_BH_intr", "Delta_gap", "W_norm", "B_riesz_norm", "lambda_min_G_intr"):
            vals_k = [row[obs_key] for row in all_rows]
            for i in range(1, n_steps):
                if (vals_k[i] <= vals_k[i - 1] and vals_k[i] <= vals_k[i + 1]) or (
                    vals_k[i] >= vals_k[i - 1] and vals_k[i] >= vals_k[i + 1]
                ):
                    local_ext_idxs.append(i)

        plot_every = max(1, int(round(plot_dt / dt_val)))
        keep_idxs = sorted(set(
            list(range(0, n_steps + 1, plot_every))
            + local_ext_idxs
            + [idx_min_gap, idx_max_W, idx_max_B, idx_min_r_probe, idx_min_R_rms,
               idx_min_R_intr, idx_max_R_intr_post, idx_min_lminG, idx_min_lminG_intr, n_steps]
        ))
        plot_traj = [all_rows[i] for i in keep_idxs]
        extrema = {
            "t0_Delta_gap": all_rows[0]["Delta_gap"],
            "t0_W_norm": all_rows[0]["W_norm"],
            "t0_B_riesz_norm": all_rows[0]["B_riesz_norm"],
            "t0_r_probe": all_rows[0]["r_probe"],
            "t0_R_BH_rms": all_rows[0]["R_BH_rms"],
            "t0_R_BH_intr": all_rows[0]["R_BH_intr"],
            "t0_lambda_min_G_intr": all_rows[0]["lambda_min_G_intr"],
            "min_Delta_gap": all_rows[idx_min_gap]["Delta_gap"],
            "t_min_Delta_gap": all_rows[idx_min_gap]["t"],
            "gap_collapse_factor": all_rows[0]["Delta_gap"] / all_rows[idx_min_gap]["Delta_gap"],
            "max_W_norm": all_rows[idx_max_W]["W_norm"],
            "t_max_W_norm": all_rows[idx_max_W]["t"],
            "max_B_riesz_norm": all_rows[idx_max_B]["B_riesz_norm"],
            "t_max_B_riesz_norm": all_rows[idx_max_B]["t"],
            "min_r_probe": all_rows[idx_min_r_probe]["r_probe"],
            "t_min_r_probe": all_rows[idx_min_r_probe]["t"],
            "min_R_BH_rms": all_rows[idx_min_R_rms]["R_BH_rms"],
            "t_min_R_BH_rms": all_rows[idx_min_R_rms]["t"],
            "min_R_BH_intr": all_rows[idx_min_R_intr]["R_BH_intr"],
            "t_min_R_BH_intr": all_rows[idx_min_R_intr]["t"],
            "post_min_max_R_BH_intr": all_rows[idx_max_R_intr_post]["R_BH_intr"],
            "t_post_min_max_R_BH_intr": all_rows[idx_max_R_intr_post]["t"],
            "min_lambda_min_G": all_rows[idx_min_lminG]["lambda_min_G"],
            "t_min_lambda_min_G": all_rows[idx_min_lminG]["t"],
            "min_lambda_min_G_intr": all_rows[idx_min_lminG_intr]["lambda_min_G_intr"],
            "t_min_lambda_min_G_intr": all_rows[idx_min_lminG_intr]["t"],
        }
        return {
            "E0": E0, "dt": dt_val, "n_steps": n_steps,
            "max_dE": max_dE, "max_Gauss": max_G,
            "extrema": extrema, "all_rows": all_rows, "plot_trajectory": plot_traj,
        }

    def run_dop853_crosscheck(T_tot=12.0, seed_val=2026):
        Xs0, Ps0 = init_u5_ic(seed_val)
        E0 = u5_energy(Xs0, Ps0)
        n_mat = Ns * Ns

        def pack(Xs, Ps):
            parts = []
            for M in Xs + Ps:
                parts.append(M.real.ravel())
                parts.append(M.imag.ravel())
            return np.concatenate(parts)

        def unpack(y):
            Xs, Ps = [], []
            off = 0
            for _ in range(Ds):
                re = y[off:off + n_mat].reshape((Ns, Ns)); off += n_mat
                im = y[off:off + n_mat].reshape((Ns, Ns)); off += n_mat
                Xs.append(herm(re + 1j * im))
            for _ in range(Ds):
                re = y[off:off + n_mat].reshape((Ns, Ns)); off += n_mat
                im = y[off:off + n_mat].reshape((Ns, Ns)); off += n_mat
                Ps.append(herm(re + 1j * im))
            return Xs, Ps

        def rhs(_t, y):
            Xs, Ps = unpack(y)
            Fs = u5_forces(Xs)
            return pack(Ps, Fs)

        y0 = pack(Xs0, Ps0)
        sol = solve_ivp(rhs, (0.0, T_tot), y0, method="DOP853", rtol=1e-11, atol=1e-13, dense_output=True)
        assert sol.success, f"DOP853 failed for seed {seed_val}: {sol.message}"

        dt_scan = 0.005
        n_scan = int(round(T_tot / dt_scan))
        t_scan = np.linspace(0.0, T_tot, n_scan + 1)
        grid_obs = []
        max_dE, max_G = 0.0, 0.0
        for t_v in t_scan:
            Xs_t, Ps_t = unpack(sol.sol(t_v))
            max_dE = max(max_dE, abs(u5_energy(Xs_t, Ps_t) - E0))
            max_G = max(max_G, u5_gauss_norm(Xs_t, Ps_t))
            grid_obs.append(u5_eval_obs(Xs_t))

        def refine_extremum(key, minimize=True, t_lo=0.0):
            vals = np.array([r[key] for r in grid_obs])
            i_start = int(np.searchsorted(t_scan, t_lo, side="left"))
            cands = [i_start, n_scan]
            for i in range(max(1, i_start), n_scan):
                if minimize and vals[i] <= vals[i - 1] and vals[i] <= vals[i + 1]:
                    cands.append(i)
                elif (not minimize) and vals[i] >= vals[i - 1] and vals[i] >= vals[i + 1]:
                    cands.append(i)
            cands = sorted(set(cands), key=lambda i: vals[i] if minimize else -vals[i])
            sign = 1.0 if minimize else -1.0

            def obj_fn(t_q):
                Xs_q, _ = unpack(sol.sol(t_q))
                return sign * u5_eval_obs(Xs_q)[key]

            best_t = float(t_scan[cands[0]])
            best_v = float(vals[cands[0]])
            for idx_c in cands:
                t_c = float(t_scan[idx_c])
                lo = max(t_lo, t_c - dt_scan)
                hi = min(T_tot, t_c + dt_scan)
                if hi <= lo:
                    continue
                res_opt = minimize_scalar(obj_fn, bounds=(lo, hi), method="bounded", options={"xatol": 1e-11})
                v_opt = float(sign * res_opt.fun)
                if (minimize and v_opt < best_v) or ((not minimize) and v_opt > best_v):
                    best_v = v_opt
                    best_t = float(res_opt.x)
            return best_v, best_t

        min_gap_c, t_min_gap_c = refine_extremum("Delta_gap", minimize=True)
        max_W_c, t_max_W_c = refine_extremum("W_norm", minimize=False)
        max_B_c, t_max_B_c = refine_extremum("B_riesz_norm", minimize=False)
        min_rp_c, t_min_rp_c = refine_extremum("r_probe", minimize=True)
        min_Rrms_c, t_min_Rrms_c = refine_extremum("R_BH_rms", minimize=True)
        min_R_c, t_min_R_c = refine_extremum("R_BH_intr", minimize=True)
        post_max_R_c, t_post_max_R_c = refine_extremum("R_BH_intr", minimize=False, t_lo=t_min_R_c)
        min_lG_full_c, t_min_lG_full_c = refine_extremum("lambda_min_G", minimize=True)
        min_lG_c, t_min_lG_c = refine_extremum("lambda_min_G_intr", minimize=True)
        t0_gap_c = grid_obs[0]["Delta_gap"]
        return {
            "max_dE": max_dE, "max_Gauss": max_G,
            "t0_Delta_gap": t0_gap_c,
            "min_Delta_gap": min_gap_c, "t_min_Delta_gap": t_min_gap_c,
            "gap_collapse_factor": t0_gap_c / min_gap_c,
            "max_W_norm": max_W_c, "t_max_W_norm": t_max_W_c,
            "max_B_riesz_norm": max_B_c, "t_max_B_riesz_norm": t_max_B_c,
            "min_r_probe": min_rp_c, "t_min_r_probe": t_min_rp_c,
            "min_R_BH_rms": min_Rrms_c, "t_min_R_BH_rms": t_min_Rrms_c,
            "min_R_BH_intr": min_R_c, "t_min_R_BH_intr": t_min_R_c,
            "post_min_max_R_BH_intr": post_max_R_c, "t_post_min_max_R_BH_intr": t_post_max_R_c,
            "min_lambda_min_G": min_lG_full_c, "t_min_lambda_min_G": t_min_lG_full_c,
            "min_lambda_min_G_intr": min_lG_c, "t_min_lambda_min_G_intr": t_min_lG_c,
            "grid_obs": grid_obs,
        }

    ens_rows = []
    baseline_pack = None
    for sd in [2026, 2027, 2028, 2029, 2030]:
        sim_005 = run_yoshida_sim(0.005, 12.0, seed_val=sd, plot_dt=0.025)
        sim_0025 = run_yoshida_sim(0.0025, 12.0, seed_val=sd, plot_dt=0.025)
        dop = run_dop853_crosscheck(12.0, seed_val=sd)
        assert sim_005["max_dE"] < 1e-6 and sim_005["max_Gauss"] < 1e-12
        assert sim_0025["max_dE"] < 1e-7 and sim_0025["max_Gauss"] < 1e-12
        assert dop["max_dE"] < 1e-8 and dop["max_Gauss"] < 1e-9

        # Full common-step convergence across all 2401 steps (dt=0.005 vs dt=0.0025[::2] vs DOP853)
        rows_005 = sim_005["all_rows"]
        rows_0025_even = sim_0025["all_rows"][::2]
        rows_dop = dop["grid_obs"]
        dt_diff_gap = max(abs(a["Delta_gap"] - b["Delta_gap"]) for a, b in zip(rows_005, rows_0025_even))
        dt_diff_W = max(abs(a["W_norm"] - b["W_norm"]) for a, b in zip(rows_005, rows_0025_even))
        dt_diff_B = max(abs(a["B_riesz_norm"] - b["B_riesz_norm"]) for a, b in zip(rows_005, rows_0025_even))
        dop_diff_gap = max(abs(a["Delta_gap"] - b["Delta_gap"]) for a, b in zip(rows_0025_even, rows_dop))
        dop_diff_W = max(abs(a["W_norm"] - b["W_norm"]) for a, b in zip(rows_0025_even, rows_dop))
        dop_diff_B = max(abs(a["B_riesz_norm"] - b["B_riesz_norm"]) for a, b in zip(rows_0025_even, rows_dop))
        assert dt_diff_gap < 5e-6 and dt_diff_W < 2e-5 and dt_diff_B < 1e-4
        assert dop_diff_gap < 5e-6 and dop_diff_W < 2e-5 and dop_diff_B < 1e-4
        if sd == 2026:
            assert dt_diff_gap < 1e-6 and dt_diff_W < 2e-6 and dt_diff_B < 1e-5
            assert dop_diff_gap < 1e-6 and dop_diff_W < 2e-6 and dop_diff_B < 1e-5
        assert dop["min_Delta_gap"] <= sim_0025["extrema"]["min_Delta_gap"] + 1e-8
        assert dop["min_Delta_gap"] <= sim_005["extrema"]["min_Delta_gap"] + 1e-8
        # Verify per-step extrema convergence (dt=0.005 vs dt=0.0025 and dt=0.0025 vs continuous DOP853)
        assert abs(sim_0025["extrema"]["min_Delta_gap"] - dop["min_Delta_gap"]) / dop["min_Delta_gap"] < 6e-3
        assert abs(sim_005["extrema"]["min_Delta_gap"] - sim_0025["extrema"]["min_Delta_gap"]) / sim_0025["extrema"]["min_Delta_gap"] < 1.5e-2
        assert abs(sim_0025["extrema"]["max_W_norm"] - dop["max_W_norm"]) / dop["max_W_norm"] < 5e-3
        assert abs(sim_0025["extrema"]["max_B_riesz_norm"] - dop["max_B_riesz_norm"]) / dop["max_B_riesz_norm"] < 1e-2
        if sd == 2026:
            assert abs(sim_005["extrema"]["min_Delta_gap"] - sim_0025["extrema"]["min_Delta_gap"]) < 1e-7
            assert abs(sim_0025["extrema"]["min_Delta_gap"] - dop["min_Delta_gap"]) / dop["min_Delta_gap"] < 1e-3

        ex005 = sim_005["extrema"]
        ex0025 = sim_0025["extrema"]
        row_s = {
            "seed": sd, "E0": sim_005["E0"],
            "t0_Delta_gap": ex0025["t0_Delta_gap"],
            "yoshida_dt005_min_Delta_gap": ex005["min_Delta_gap"],
            "yoshida_dt005_t_min_Delta_gap": ex005["t_min_Delta_gap"],
            "yoshida_dt0025_min_Delta_gap": ex0025["min_Delta_gap"],
            "yoshida_dt0025_t_min_Delta_gap": ex0025["t_min_Delta_gap"],
            "dop853_min_Delta_gap": dop["min_Delta_gap"],
            "dop853_t_min_Delta_gap": dop["t_min_Delta_gap"],
            "dop853_gap_collapse_factor": dop["gap_collapse_factor"],
            "yoshida_dt0025_gap_collapse_factor": ex0025["gap_collapse_factor"],
            "yoshida_dt005_max_W_norm": ex005["max_W_norm"],
            "yoshida_dt0025_max_W_norm": ex0025["max_W_norm"],
            "dop853_max_W_norm": dop["max_W_norm"],
            "dop853_t_max_W_norm": dop["t_max_W_norm"],
            "yoshida_dt005_max_B_riesz_norm": ex005["max_B_riesz_norm"],
            "yoshida_dt0025_max_B_riesz_norm": ex0025["max_B_riesz_norm"],
            "dop853_max_B_riesz_norm": dop["max_B_riesz_norm"],
            "dop853_t_max_B_riesz_norm": dop["t_max_B_riesz_norm"],
            "yoshida_dt0025_min_R_BH_intr": ex0025["min_R_BH_intr"],
            "dop853_min_R_BH_intr": dop["min_R_BH_intr"],
            "dop853_t_min_R_BH_intr": dop["t_min_R_BH_intr"],
            "yoshida_dt0025_min_lambda_min_G_intr": ex0025["min_lambda_min_G_intr"],
            "dop853_min_lambda_min_G_intr": dop["min_lambda_min_G_intr"],
            "dop853_t_min_lambda_min_G_intr": dop["t_min_lambda_min_G_intr"],
            "dt_refinement_max_gap_diff_all_steps": dt_diff_gap,
            "dt_refinement_max_W_diff_all_steps": dt_diff_W,
            "dt_refinement_max_B_diff_all_steps": dt_diff_B,
            "dop853_vs_dt0025_max_gap_diff_all_steps": dop_diff_gap,
            "yoshida_dt005_max_dE": sim_005["max_dE"],
            "yoshida_dt0025_max_dE": sim_0025["max_dE"],
            "yoshida_dt005_max_Gauss": sim_005["max_Gauss"],
            "yoshida_dt0025_max_Gauss": sim_0025["max_Gauss"],
            "dop853_max_dE": dop["max_dE"],
            "dop853_max_Gauss": dop["max_Gauss"],
        }
        ens_rows.append(row_s)
        if sd == 2026:
            assert abs(dop["min_Delta_gap"] - 0.0161884) < 1e-5
            assert abs(dop["t_min_Delta_gap"] - 7.091053) < 1e-4
            baseline_pack = (sim_005, sim_0025, dop, row_s)

    sim_c0, sim_f0, dop0, row0 = baseline_pack
    ex_f0 = sim_f0["extrema"]
    ex_c0 = sim_c0["extrema"]
    out["yoshida_u5_backreaction"] = {
        "E0": sim_f0["E0"],
        "dt_005_max_dE": sim_c0["max_dE"],
        "dt_0025_max_dE": sim_f0["max_dE"],
        "dop853_max_dE": dop0["max_dE"],
        "max_Gauss": sim_c0["max_Gauss"],
        "dt_0025_max_Gauss": sim_f0["max_Gauss"],
        "dop853_max_Gauss": dop0["max_Gauss"],
        "dt_refinement_max_gap_diff_all_steps": row0["dt_refinement_max_gap_diff_all_steps"],
        "dt_refinement_max_W_diff_all_steps": row0["dt_refinement_max_W_diff_all_steps"],
        "dt_refinement_max_B_diff_all_steps": row0["dt_refinement_max_B_diff_all_steps"],
        "dop853_vs_dt0025_max_gap_diff_all_steps": row0["dop853_vs_dt0025_max_gap_diff_all_steps"],
        "t0_Delta_gap": ex_f0["t0_Delta_gap"],
        "t0_W_norm": ex_f0["t0_W_norm"],
        "t0_B_riesz_norm": ex_f0["t0_B_riesz_norm"],
        "t0_r_probe": ex_f0["t0_r_probe"],
        "t0_R_BH_rms": ex_f0["t0_R_BH_rms"],
        "t0_R_BH_intr": ex_f0["t0_R_BH_intr"],
        "t0_lambda_min_G_intr": ex_f0["t0_lambda_min_G_intr"],
        "per_step_dt005_min_Delta_gap": ex_c0["min_Delta_gap"],
        "per_step_dt005_t_min_Delta_gap": ex_c0["t_min_Delta_gap"],
        "per_step_dt0025_min_Delta_gap": ex_f0["min_Delta_gap"],
        "per_step_dt0025_t_min_Delta_gap": ex_f0["t_min_Delta_gap"],
        "min_Delta_gap": dop0["min_Delta_gap"],
        "t_min_Delta_gap": dop0["t_min_Delta_gap"],
        "gap_collapse_factor": dop0["gap_collapse_factor"],
        "max_W_norm": dop0["max_W_norm"],
        "t_max_W_norm": dop0["t_max_W_norm"],
        "per_step_dt0025_max_W_norm": ex_f0["max_W_norm"],
        "max_B_riesz_norm": dop0["max_B_riesz_norm"],
        "t_max_B_riesz_norm": dop0["t_max_B_riesz_norm"],
        "per_step_dt0025_max_B_riesz_norm": ex_f0["max_B_riesz_norm"],
        "min_r_probe": dop0["min_r_probe"],
        "t_min_r_probe": dop0["t_min_r_probe"],
        "per_step_dt0025_min_r_probe": ex_f0["min_r_probe"],
        "min_R_BH_rms": dop0["min_R_BH_rms"],
        "t_min_R_BH_rms": dop0["t_min_R_BH_rms"],
        "per_step_dt0025_min_R_BH_rms": ex_f0["min_R_BH_rms"],
        "min_R_BH_intr": dop0["min_R_BH_intr"],
        "t_min_R_BH_intr": dop0["t_min_R_BH_intr"],
        "post_min_max_R_BH_intr": dop0["post_min_max_R_BH_intr"],
        "t_post_min_max_R_BH_intr": dop0["t_post_min_max_R_BH_intr"],
        "per_step_dt0025_post_min_max_R_BH_intr": ex_f0["post_min_max_R_BH_intr"],
        "min_lambda_min_G": dop0["min_lambda_min_G"],
        "t_min_lambda_min_G": dop0["t_min_lambda_min_G"],
        "per_step_dt0025_min_lambda_min_G": ex_f0["min_lambda_min_G"],
        "min_lambda_min_G_intr": dop0["min_lambda_min_G_intr"],
        "t_min_lambda_min_G_intr": dop0["t_min_lambda_min_G_intr"],
        "per_step_dt0025_min_lambda_min_G_intr": ex_f0["min_lambda_min_G_intr"],
        "trajectory": sim_f0["plot_trajectory"],
    }

    ratios_e = sorted(r["dop853_gap_collapse_factor"] for r in ens_rows)
    min_gaps_e = sorted(r["dop853_min_Delta_gap"] for r in ens_rows)
    max_Ws_e = sorted(r["dop853_max_W_norm"] for r in ens_rows)
    max_Bs_e = sorted(r["dop853_max_B_riesz_norm"] for r in ens_rows)
    min_Rs_e = sorted(r["dop853_min_R_BH_intr"] for r in ens_rows)
    min_lGs_e = sorted(r["dop853_min_lambda_min_G_intr"] for r in ens_rows)
    out["yoshida_u5_ensemble_5seeds"] = {
        "seeds": ens_rows,
        "gap_collapse_min": ratios_e[0], "gap_collapse_median": ratios_e[2], "gap_collapse_max": ratios_e[-1],
        "min_gap_min": min_gaps_e[0], "min_gap_median": min_gaps_e[2], "min_gap_max": min_gaps_e[-1],
        "max_W_min": max_Ws_e[0], "max_W_median": max_Ws_e[2], "max_W_max": max_Ws_e[-1],
        "max_B_min": max_Bs_e[0], "max_B_median": max_Bs_e[2], "max_B_max": max_Bs_e[-1],
        "min_R_intr_min": min_Rs_e[0], "min_R_intr_median": min_Rs_e[2], "min_R_intr_max": min_Rs_e[-1],
        "min_lminG_intr_min": min_lGs_e[0], "min_lminG_intr_median": min_lGs_e[2], "min_lminG_intr_max": min_lGs_e[-1],
    }
    return out


# =============================================================================
# MODULE N5: Theorem 5 — Large-N_BH Planar 2PI YMY Bath & GFF Floor Threshold
# =============================================================================
def solve_thermal_gap(D, lam, T):
    def f(m):
        x = m / (2.0 * T)
        coth = 1.0 / math.tanh(x) if x < 50.0 else 1.0
        return m ** 3 - (D - 1) * lam * coth
    m_hi = max(10.0 * ((D - 1) * lam * max(1.0, T)) ** 0.35, 10.0)
    while f(m_hi) < 0:
        m_hi *= 2.0
    m_BH = brentq(f, 1e-4, m_hi, xtol=1e-13)
    U_BH = math.sqrt(D / (2.0 * (D - 1))) * m_BH
    return m_BH, U_BH


def hilbert_transform_fft(y, dw):
    n = len(y)
    n_pad = 2 * n
    y_pad = np.zeros(n_pad)
    y_pad[:n] = y
    Y = np.fft.fft(y_pad)
    freqs = np.fft.fftfreq(n_pad, d=dw)
    mult = 1j * np.sign(freqs)
    mult[0] = 0.0
    return np.real(np.fft.ifft(Y * mult))[:n]


def solve_planar_2pi_sym(U_probe, T, D=8, lam=1.0, n_grid=4096, w_max=40.0, n_iter=200,
                         gamma_B_ratio=0.15, init_width=0.35, im_floor=-1e-12):
    beta = 1.0 / T
    m_BH, U_BH = solve_thermal_gap(D, lam, T)
    n_odd = n_grid + 1
    w = np.linspace(-w_max, w_max, n_odd)
    dw = float(w[1] - w[0])
    mid_idx = n_odd // 2

    fF = 1.0 / (np.exp(np.clip(beta * w, -500.0, 500.0)) + 1.0)
    # Exact D=8 transverse SO(8) Yukawa rainbow coupling: H_Yuk = (g/2) sum_{I=1}^D psi^dag gamma^I X^I psi
    # => lambda_Y = (g^2 / 4) N_BH * D = (D / 4) * lambda (= 2 * lambda for D = 8; zero dropped directions!)
    lam_Y = 0.25 * D * lam

    if gamma_B_ratio > 0.0:
        gamma_B = gamma_B_ratio * m_BH
        rho_B_over_v = (1.0 / (2.0 * m_BH)) * (gamma_B / np.pi) * (
            4.0 * m_BH / (((w - m_BH) ** 2 + gamma_B ** 2) * ((w + m_BH) ** 2 + gamma_B ** 2))
        )

        def bose_factor_gt(v):
            bv = beta * v
            res = np.empty_like(v)
            small = np.abs(bv) < 1e-6
            res[small] = (1.0 / beta) * (1.0 + 0.5 * bv[small])
            bvs = np.clip(bv[~small], -500.0, 500.0)
            res[~small] = v[~small] / (1.0 - np.exp(-bvs))
            return res

        G_B_gt = 2.0 * np.pi * rho_B_over_v * bose_factor_gt(w)
        G_B_lt = G_B_gt[::-1].copy()
    else:
        nB_exact = 1.0 / (math.exp(min(beta * m_BH, 500.0)) - 1.0)

    rho_psi = (init_width / np.pi) / ((w - U_probe) ** 2 + init_width ** 2)
    rho_psi /= float(np.sum(rho_psi) * dw)

    n_fft = 1 << int(math.ceil(math.log2(2 * n_odd)))
    def conv_exact(f, g):
        c = np.fft.irfft(np.fft.rfft(f, n=n_fft) * np.fft.rfft(g, n=n_fft), n=n_fft)[: 2 * n_odd - 1] * dw
        return c[mid_idx : mid_idx + n_odd]

    delta_conv = math.inf
    raw_rho_int = 1.0
    Im_Sig_raw = np.zeros_like(w)
    iters_used = 0
    for it in range(n_iter):
        iters_used = it + 1
        Gp_gt = 2.0 * np.pi * (1.0 - fF) * rho_psi
        Gp_lt = 2.0 * np.pi * fF * rho_psi
        if gamma_B_ratio > 0.0:
            Sig_gt = (lam_Y / (2.0 * np.pi)) * conv_exact(Gp_gt, G_B_gt)
            Sig_lt = (lam_Y / (2.0 * np.pi)) * conv_exact(Gp_lt, G_B_lt)
        else:
            # Exact sharp massive boson: rho_B(nu) = (1/(2 m_BH)) [delta(nu - m_BH) - delta(nu + m_BH)]
            Gp_gt_m = np.interp(w - m_BH, w, Gp_gt, left=0.0, right=0.0)
            Gp_gt_p = np.interp(w + m_BH, w, Gp_gt, left=0.0, right=0.0)
            Gp_lt_m = np.interp(w - m_BH, w, Gp_lt, left=0.0, right=0.0)
            Gp_lt_p = np.interp(w + m_BH, w, Gp_lt, left=0.0, right=0.0)
            Sig_gt = (lam_Y / (2.0 * m_BH)) * ((1.0 + nB_exact) * Gp_gt_m + nB_exact * Gp_gt_p)
            Sig_lt = (lam_Y / (2.0 * m_BH)) * (nB_exact * Gp_lt_m + (1.0 + nB_exact) * Gp_lt_p)
        Im_Sig_raw = -0.5 * (Sig_gt + Sig_lt)
        Im_Sig = np.minimum(Im_Sig_raw, im_floor)
        Re_Sig = hilbert_transform_fft(Im_Sig, dw)
        G_R = 1.0 / (w - U_probe - Re_Sig - 1j * Im_Sig)
        rho_raw = np.maximum(-(1.0 / np.pi) * np.imag(G_R), 0.0)
        raw_rho_int = float(np.sum(rho_raw) * dw)
        rho_new = rho_raw / raw_rho_int
        delta_conv = float(np.max(np.abs(rho_new - rho_psi)))
        rho_psi = 0.65 * rho_psi + 0.35 * rho_new
        if delta_conv < 1e-9:
            break

    Gp_gt = 2.0 * np.pi * (1.0 - fF) * rho_psi
    Gp_lt = 2.0 * np.pi * fF * rho_psi
    S_SYM = np.maximum((1.0 / (2.0 * np.pi)) * conv_exact(Gp_gt, Gp_lt[::-1]), 0.0)
    mid_s = (np.abs(beta * w) < 8.0) & (S_SYM > 1e-8 * np.max(S_SYM))
    kms_err = float(np.max(np.abs(S_SYM[mid_s] - np.exp(beta * w[mid_s]) * S_SYM[::-1][mid_s])
                           / (S_SYM[mid_s] + 1e-30)))
    return {
        "w": w, "dw": dw, "m_BH": m_BH, "U_BH": U_BH, "gamma_B_ratio": gamma_B_ratio,
        "rho_psi": rho_psi, "Im_Sig_raw": Im_Sig_raw, "S_SYM": S_SYM,
        "delta_conv": delta_conv, "iters_used": iters_used,
        "raw_rho_integral": raw_rho_int, "kms_err": kms_err,
        "S_int": float(np.sum(S_SYM) * dw / (2.0 * np.pi)),
    }


def _cell_averaged_spectral_density(dw, a_re, b_im):
    """
    Exact piecewise-linear bin-averaged spectral density over every non-flat frequency cell [w_j - dw/2, w_j + dw/2]:
      rho_j = (1 / (pi * da)) * atan2(b_j * da, b_j^2 + a_hi * a_lo)   for |da| > 1e-12 * dw,
    with midpoint fallback (1 / pi) * b_j / (a_j^2 + b_j^2) on flat cells (|da| <= 1e-12 * dw).
    Captures arbitrarily narrow quasiparticle poles (b_j << dw) of either slope sign with exact
    residue Z = |1 - d Re Sigma / dw|^{-1} while coinciding with -(1/pi) Im G^R(w_j) wherever b_j >> dw.
    """
    a_mid = 0.5 * (a_re[:-1] + a_re[1:])
    a_lo = np.empty_like(a_re)
    a_hi = np.empty_like(a_re)
    a_lo[1:] = a_mid
    a_lo[0] = a_re[0] - 0.5 * (a_re[1] - a_re[0])
    a_hi[:-1] = a_mid
    a_hi[-1] = a_re[-1] + 0.5 * (a_re[-1] - a_re[-2])
    da = a_hi - a_lo
    good = np.abs(da) > 1e-12 * dw
    rho = np.empty_like(a_re)
    rho[good] = np.arctan2(b_im[good] * da[good], b_im[good] ** 2 + a_hi[good] * a_lo[good]) / (np.pi * da[good])
    rho[~good] = (1.0 / np.pi) * b_im[~good] / (a_re[~good] ** 2 + b_im[~good] ** 2)
    return np.maximum(rho, 0.0)


def solve_dirac_2pi_sym(U_probe, T, D=8, lam=1.0, n_grid=8192, w_max=50.0, n_iter=350,
                        gamma_B_ratio=0.15, yukawa_prefactor=1.0):
    """
    Coupled 2-band planar 2PI solver for the BFSS Eq. (17) off-diagonal Dirac-mass reduction at mu=0 half-filling:
      H_Dirac^BFSS(U) = H_BH + U psi^dag gamma^9 psi + (yukawa_prefactor * g) sum_{I=1}^8 psi^dag gamma^I X^I_BH psi,
    where expanding (g/2) Tr(Psi^T gamma^I [X^I, Psi]) on X^I = diag(X_BH^I, 0) (I=1..8), X^9 = diag(0, -r)
    sums two identical off-diagonal blocks (a,P)(P,a) and (P,a)(a,P), canceling the 1/2 prefactor and giving:
      omega_F = omega_B = U = g*r (chiral bands at +/- U, Dirac gap 2U),
      yukawa_prefactor = 1.0 => lam_Y^BFSS = D*lam = 8*lam (exact Eq. (17) off-diagonal coupling g);
      yukawa_prefactor = 0.5 => lam_Y = (D/4)*lam = 2*lam (matched-Yukawa control with Eq. (27)'s g/2 prefactor).
    Since gamma^9 = gamma^1...gamma^8 anticommutes with gamma^1..gamma^8 => gamma^I Pi_pm gamma^I = Pi_mp,
      G_pm^R(w) = [w -/+ U - Sigma_pm^R(w)]^{-1},   Sigma_pm^{>,<} = lam_Y (G_mp^{>,<} * G_B^{>,<}).
    Uses exact bin-averaged spectral integration so narrow chiral quasiparticle poles (|Im Sigma| << dw
    at large U) maintain raw sum rule in [0.999, 1.001] without grid-alignment distortion.
    Returns intra-band 4-form bubble S_intra (exact zero 2PI ladder) and inter-band i*gamma^{123} bubble
    S_inter (nonzero ladder factor -2, vacuum-polarization peak at w ~ 2U).
    """
    beta = 1.0 / T
    m_BH, U_BH = solve_thermal_gap(D, lam, T)
    n_odd = n_grid + 1
    w = np.linspace(-w_max, w_max, n_odd)
    dw = float(w[1] - w[0])
    mid_idx = n_odd // 2
    fF = 1.0 / (np.exp(np.clip(beta * w, -500.0, 500.0)) + 1.0)
    lam_Y = (yukawa_prefactor ** 2) * D * lam

    gamma_B = gamma_B_ratio * m_BH
    rho_B_over_v = (1.0 / (2.0 * m_BH)) * (gamma_B / np.pi) * (
        4.0 * m_BH / (((w - m_BH) ** 2 + gamma_B ** 2) * ((w + m_BH) ** 2 + gamma_B ** 2))
    )
    bv = beta * w
    bf = np.empty_like(w)
    sm = np.abs(bv) < 1e-6
    bf[sm] = (1.0 / beta) * (1.0 + 0.5 * bv[sm])
    bf[~sm] = w[~sm] / (1.0 - np.exp(-np.clip(bv[~sm], -500.0, 500.0)))
    G_B_gt = 2.0 * np.pi * rho_B_over_v * bf
    G_B_lt = G_B_gt[::-1].copy()

    rho_p = (0.35 / np.pi) / ((w - U_probe) ** 2 + 0.35 ** 2)
    rho_p /= float(np.sum(rho_p) * dw)
    rho_m = (0.35 / np.pi) / ((w + U_probe) ** 2 + 0.35 ** 2)
    rho_m /= float(np.sum(rho_m) * dw)

    n_fft = 1 << int(math.ceil(math.log2(2 * n_odd)))
    def conv_exact(f, g):
        c = np.fft.irfft(np.fft.rfft(f, n=n_fft) * np.fft.rfft(g, n=n_fft), n=n_fft)[: 2 * n_odd - 1] * dw
        return c[mid_idx : mid_idx + n_odd]

    delta_conv = math.inf
    raw_rho_int_p = 1.0
    for _ in range(n_iter):
        Gp_gt = 2.0 * np.pi * (1.0 - fF) * rho_p
        Gp_lt = 2.0 * np.pi * fF * rho_p
        Gm_gt = 2.0 * np.pi * (1.0 - fF) * rho_m
        Gm_lt = 2.0 * np.pi * fF * rho_m
        Sp_gt = (lam_Y / (2.0 * np.pi)) * conv_exact(Gm_gt, G_B_gt)
        Sp_lt = (lam_Y / (2.0 * np.pi)) * conv_exact(Gm_lt, G_B_lt)
        Sm_gt = (lam_Y / (2.0 * np.pi)) * conv_exact(Gp_gt, G_B_gt)
        Sm_lt = (lam_Y / (2.0 * np.pi)) * conv_exact(Gp_lt, G_B_lt)
        Im_Sp = np.minimum(-0.5 * (Sp_gt + Sp_lt), -1e-12)
        Im_Sm = np.minimum(-0.5 * (Sm_gt + Sm_lt), -1e-12)
        Re_Sp = hilbert_transform_fft(Im_Sp, dw)
        Re_Sm = hilbert_transform_fft(Im_Sm, dw)
        rho_p_raw = _cell_averaged_spectral_density(dw, w - U_probe - Re_Sp, -Im_Sp)
        rho_m_raw = _cell_averaged_spectral_density(dw, w + U_probe - Re_Sm, -Im_Sm)
        raw_rho_int_p = float(np.sum(rho_p_raw) * dw)
        rho_p_new = rho_p_raw / raw_rho_int_p
        rho_m_new = rho_m_raw / float(np.sum(rho_m_raw) * dw)
        delta_conv = max(float(np.max(np.abs(rho_p_new - rho_p))), float(np.max(np.abs(rho_m_new - rho_m))))
        rho_p = 0.65 * rho_p + 0.35 * rho_p_new
        rho_m = 0.65 * rho_m + 0.35 * rho_m_new
        if delta_conv < 1e-9:
            break

    ph_sym_err = float(np.max(np.abs(rho_p - rho_m[::-1])))
    Gp_gt = 2.0 * np.pi * (1.0 - fF) * rho_p
    Gp_lt = 2.0 * np.pi * fF * rho_p
    Gm_gt = 2.0 * np.pi * (1.0 - fF) * rho_m
    Gm_lt = 2.0 * np.pi * fF * rho_m
    S_intra = np.maximum(0.5 * (1.0 / (2.0 * np.pi)) * (conv_exact(Gp_gt, Gp_lt[::-1]) + conv_exact(Gm_gt, Gm_lt[::-1])), 0.0)
    S_inter = np.maximum(0.5 * (1.0 / (2.0 * np.pi)) * (conv_exact(Gp_gt, Gm_lt[::-1]) + conv_exact(Gm_gt, Gp_lt[::-1])), 0.0)
    mid_in = (np.abs(beta * w) < 8.0) & (S_intra > 1e-8 * np.max(S_intra))
    kms_in = float(np.max(np.abs(S_intra[mid_in] - np.exp(beta * w[mid_in]) * S_intra[::-1][mid_in])
                          / (S_intra[mid_in] + 1e-30)))
    mid_ex = (np.abs(beta * w) < 8.0) & (S_inter > 1e-8 * np.max(S_inter))
    kms_ex = float(np.max(np.abs(S_inter[mid_ex] - np.exp(beta * w[mid_ex]) * S_inter[::-1][mid_ex])
                          / (S_inter[mid_ex] + 1e-30))) if np.any(mid_ex) else 0.0
    inter_peak_omega = float(w[int(np.argmax(S_inter))])
    return {
        "w": w, "dw": dw, "m_BH": m_BH, "U_BH": U_BH, "lam_Y": lam_Y,
        "S_intra": S_intra, "S_inter": S_inter,
        "S_int_intra": float(np.sum(S_intra) * dw / (2.0 * np.pi)),
        "S_int_inter": float(np.sum(S_inter) * dw / (2.0 * np.pi)),
        "inter_peak_omega": inter_peak_omega,
        "raw_rho_integral_p": raw_rho_int_p,
        "delta_conv": delta_conv, "ph_sym_err": ph_sym_err,
        "kms_err_intra": kms_in, "kms_err_inter": kms_ex,
    }


def compute_fv_matrices(w, dw, S_w, dt, k, g_coup=1.0):
    S_sym = 0.5 * (S_w + S_w[::-1])
    S_asym = 0.5 * (S_w - S_w[::-1])
    w_s1 = np.where(np.abs(w) < 1e-8, 1.0, w)
    F = np.where(np.abs(w) < 1e-8, dt * (1.0 - (w * dt) ** 2 / 24.0), 2.0 * np.sin(0.5 * w * dt) / w_s1)
    F2 = F ** 2
    w_s2 = np.where(np.abs(w) < 1e-6, 1.0, w)
    K_diag = np.where(np.abs(w) < 1e-6, -(dt ** 3) * w / 6.0, -(w * dt - np.sin(w * dt)) / (w_s2 ** 2))

    G_R = np.zeros((k, k))
    G_I = np.zeros((k, k))
    pref = (g_coup ** 2) * dw / (2.0 * np.pi)
    for a in range(k):
        for b in range(k):
            G_R[a, b] = pref * float(np.sum(S_sym * F2 * np.cos(w * (a - b) * dt)))
            if a > b:
                G_I[a, b] = pref * float(np.sum(S_asym * (-F2 * np.sin(w * (a - b) * dt))))
            elif a == b:
                G_I[a, b] = pref * float(np.sum(S_asym * K_diag))
    assert float(np.min(eigh(0.5 * (G_R + G_R.T), eigvals_only=True))) >= -1e-10
    return G_R, G_I


def build_fv_k_step_comb(G_R, G_I, k, omega_0=0.0, dt=0.6):
    n_paths = 1 << k
    spins = np.zeros((n_paths, k), dtype=float)
    for idx in range(n_paths):
        for a in range(k):
            spins[idx, a] = 1.0 if ((idx >> (k - 1 - a)) & 1) == 0 else -1.0
    d = spins[:, None, :] - spins[None, :, :]
    q_s = spins[:, None, :] + spins[None, :, :]
    real_exp = -0.5 * np.einsum("pqa,ab,pqb->pq", d, G_R, d)
    imag_exp = -np.einsum("pqa,ab,pqb->pq", d, G_I, q_s)
    free_ph = -0.5 * omega_0 * dt * np.sum(d, axis=2)
    FV = np.exp(real_exp + 1j * (imag_exp + free_ph))

    A_dict = {}
    for out_int in range(1 << k):
        seq = tuple((out_int >> (k - 1 - a)) & 1 for a in range(k))
        W_ket = np.ones(n_paths, dtype=float)
        for a in range(k - 1):
            W_ket *= 0.5 if seq[a] == 0 else 0.5 * spins[:, a] * spins[:, a + 1]
        W_fin = (0.5 * np.ones((n_paths, n_paths))
                 if seq[k - 1] == 0 else 0.5 * (spins[:, k - 1][:, None] * spins[:, k - 1][None, :]))
        M_pq = (W_ket[:, None] * W_ket[None, :]) * W_fin * FV
        A = np.zeros((2, 2), dtype=complex)
        for i0, sv in enumerate([1.0, -1.0]):
            mp = spins[:, 0] == sv
            for j0, svp in enumerate([1.0, -1.0]):
                mq = spins[:, 0] == svp
                A[j0, i0] = np.sum(M_pq[np.ix_(mp, mq)])
        A_dict[seq] = herm(A)
    assert float(np.linalg.norm(sum(A_dict.values()) - np.eye(2))) < 1e-12
    return A_dict


def eval_fv_floor_suite(A_dict, k, p_mins=(0.0, 1e-3, 1e-2, 0.1)):
    res = {}
    max_cert_gap = 0.0
    for pm in p_mins:
        dF = 0.0
        for x in [0, 1]:
            pref = (x,) * (k - 1)
            A_pref = A_dict[pref + (0,)] + A_dict[pref + (1,)]
            A_err = A_dict[pref + (1 - x,)]
            pr, du, rg = exact_2x2_floor_loewner_primal_dual(A_err, A_pref, pm)
            assert rg < 1e-7, f"Primal-dual gap too large: {rg}"
            max_cert_gap = max(max_cert_gap, rg)
            dF = max(dF, pr)
        res[pm] = dF
    return res, max_cert_gap


def finite_N_quantum_bosonic_sym_ed_correlator(N_c, lam_th=1.0, mu_mass=1.5, T=1.0, n_fock=6):
    """
    DETERMINISTIC FINITE-N QUANTUM GAUGED D=2 BOSONIC SU(2) YANG-MILLS BENCHMARK (ZERO random matrices):
    Consistent canonical normalization Tr(T^a T^b) = delta^{ab} (T^a = sigma^a / sqrt(2)):
      X_I = sum_{a=1}^3 X_{Ia} T^a,  [X_1, X_2] = i sqrt(2) (X_1 x X_2)_a T^a,
      H = (1/2) sum_{I=1}^2 sum_{a=1}^3 (Pi_{Ia}^2 + mu^2 X_{Ia}^2) + g^2 |X_1 x X_2|^2
        (matching -(g^2/4) sum_{I,J} Tr([X^I, X^J]^2) = -(g^2/2) Tr([X^1, X^2]^2) = +g^2 |X_1 x X_2|^2),
      O = Tr(X_1^2) = |X_1|^2.
    Rayleigh-Ritz projection: intermediate products C_a = (X_1 x X_2)_a are built on the extended
    Fock basis n_tot <= n_fock + 2 before forming P_{<= n_fock} (C^T C) P_{<= n_fock}, guaranteeing
    monotone variational convergence E_0(n_fock+2) <= E_0(n_fock).
    Exact SU(2) Gauss generators: L_a = -i sum_{I=1}^2 (a_I^dag x a_I)_a preserve n_tot identically,
    obeying [L_0, L_1] = i L_2 and [H, L_a] = 0 to machine precision (~1e-13).
    """
    assert N_c == 2
    g2 = lam_th / float(N_c)

    def enum_states(nmax):
        res = []
        def gen(idx, rem, cur):
            if idx == 6:
                res.append(tuple(cur))
                return
            for v in range(rem + 1):
                cur.append(v)
                gen(idx + 1, rem - v, cur)
                cur.pop()
        gen(0, nmax, [])
        return res

    st_cut = enum_states(n_fock)
    st_mid = enum_states(n_fock + 1)
    st_ext = enum_states(n_fock + 2)
    dim_c, dim_m, dim_e = len(st_cut), len(st_mid), len(st_ext)
    s2i_c = {s: i for i, s in enumerate(st_cut)}
    s2i_m = {s: i for i, s in enumerate(st_mid)}
    s2i_e = {s: i for i, s in enumerate(st_ext)}

    inv_rt = 1.0 / math.sqrt(2.0 * mu_mass)
    X_mc = [np.zeros((dim_m, dim_c), dtype=float) for _ in range(6)]
    for j, st in enumerate(st_cut):
        for m in range(6):
            n_m = st[m]
            if n_m > 0:
                s2 = list(st); s2[m] -= 1
                X_mc[m][s2i_m[tuple(s2)], j] = math.sqrt(n_m) * inv_rt
            s3 = list(st); s3[m] += 1
            X_mc[m][s2i_m[tuple(s3)], j] = math.sqrt(n_m + 1) * inv_rt

    X_em = [np.zeros((dim_e, dim_m), dtype=float) for _ in range(6)]
    for j, st in enumerate(st_mid):
        for m in range(6):
            n_m = st[m]
            if n_m > 0:
                s2 = list(st); s2[m] -= 1
                X_em[m][s2i_e[tuple(s2)], j] = math.sqrt(n_m) * inv_rt
            s3 = list(st); s3[m] += 1
            X_em[m][s2i_e[tuple(s3)], j] = math.sqrt(n_m + 1) * inv_rt

    # Exact Rayleigh-Ritz matrix elements of C_a = (X_1 x X_2)_a : cut -> ext
    C0 = X_em[1] @ X_mc[5] - X_em[2] @ X_mc[4]
    C1 = X_em[2] @ X_mc[3] - X_em[0] @ X_mc[5]
    C2 = X_em[0] @ X_mc[4] - X_em[1] @ X_mc[3]
    H0 = np.diag([mu_mass * (sum(st) + 3.0) for st in st_cut])
    H_cut = H0 + g2 * (C0.T @ C0 + C1.T @ C1 + C2.T @ C2)
    H_cut = 0.5 * (H_cut + H_cut.T)

    # Exact n_tot-preserving SU(2) Gauss generators L_a = -i sum_{I=1,2} (a_I^dag x a_I)_a
    L_ops = [np.zeros((dim_c, dim_c), dtype=complex) for _ in range(3)]
    pairs = [(1, 2, 0), (2, 0, 1), (0, 1, 2)]
    for i, st in enumerate(st_cut):
        for off in [0, 3]:
            for p, q, a_idx in pairs:
                if st[off + q] > 0:
                    s2 = list(st); s2[off + q] -= 1; s2[off + p] += 1
                    L_ops[a_idx][s2i_c[tuple(s2)], i] += -1j * math.sqrt(st[off + q] * (st[off + p] + 1))
                if st[off + p] > 0:
                    s2 = list(st); s2[off + p] -= 1; s2[off + q] += 1
                    L_ops[a_idx][s2i_c[tuple(s2)], i] += 1j * math.sqrt(st[off + p] * (st[off + q] + 1))

    su2_alg_err = float(np.linalg.norm(L_ops[0] @ L_ops[1] - L_ops[1] @ L_ops[0] - 1j * L_ops[2], ord="fro"))
    gauss_comm_err = max(float(np.linalg.norm(H_cut @ La - La @ H_cut, ord="fro")) for La in L_ops)
    assert su2_alg_err < 1e-12 and gauss_comm_err < 1e-12

    L_cas_raw = L_ops[0] @ L_ops[0] + L_ops[1] @ L_ops[1] + L_ops[2] @ L_ops[2]
    assert float(np.max(np.abs(np.imag(L_cas_raw)))) < 1e-13
    L_cas = 0.5 * (np.real(L_cas_raw) + np.real(L_cas_raw).T)
    # Use divide-and-conquer driver="evd" (avoids LAPACK MRRR "evr" loss of orthogonality on high-degeneracy Casimir)
    evL, vecL = eigh(L_cas, driver="evd")
    sing_mask = evL < 1e-9
    V_sing = vecL[:, sing_mask]
    dim_sing = int(np.sum(sing_mask))
    assert float(np.linalg.norm(V_sing.T @ V_sing - np.eye(dim_sing), ord="fro")) < 1e-12
    assert float(np.linalg.norm(L_cas @ V_sing, ord="fro")) < 1e-11
    H_sing = 0.5 * ((V_sing.T @ H_cut @ V_sing) + (V_sing.T @ H_cut @ V_sing).T)
    evH, vecH = eigh(H_sing, driver="evd")
    assert float(evH[0]) >= 3.0 * mu_mass - 1e-12  # V = g^2 |X_1 x X_2|^2 >= 0 => E_0 >= E_free,0 = 3*mu

    # Exact canonical gauge-invariant observable O = Tr(X_1^2) = |X_1|^2 via extended basis
    O_cut = X_mc[0].T @ X_mc[0] + X_mc[1].T @ X_mc[1] + X_mc[2].T @ X_mc[2]
    O_sing = vecH.T @ (V_sing.T @ O_cut @ V_sing) @ vecH
    beta = 1.0 / T
    boltz = np.exp(-beta * (evH - evH[0]))
    boltz /= np.sum(boltz)
    O_mean = float(np.real(np.sum(boltz * np.diag(O_sing))))
    O_conn = O_sing - O_mean * np.eye(dim_sing)
    weights = boltz[:, None] * (np.abs(O_conn) ** 2)
    dE_mat = evH[:, None] - evH[None, :]
    ts = np.linspace(0.0, 80.0, 801)
    C_t = np.array([np.sum(weights * np.exp(1j * dE_mat * t)) for t in ts])
    c0 = abs(C_t[0])
    late_rev = float(np.max(np.abs(C_t[ts >= 30.0]))) / c0
    very_late_rev = float(np.max(np.abs(C_t[ts >= 60.0]))) / c0
    return {
        "N_c": N_c, "mu_mass": mu_mass, "T": T, "n_fock": n_fock,
        "full_dim": dim_c, "singlet_dim": dim_sing, "E0": float(evH[0]),
        "su2_alg_err": su2_alg_err, "gauss_comm_err": gauss_comm_err,
        "top_singlet_boltz": float(boltz[-1]),
        "late_30_80_max_revival": late_rev,
        "late_60_80_max_revival": very_late_rev,
        "ts_sample": [float(t) for t in ts[::4]],
        "C_abs_norm_sample": [float(abs(c) / c0) for c in C_t[::4]],
    }


def run_N5():
    out = {
        "spin8_clifford_audit": {},
        "thermal_gap_scan": [],
        "closed_form_gff_audit": {},
        "thermal_oscillator_independent_check": {},
        "grid_convergence": {},
        "solver_convention_sensitivity": {},
        "sharp_vs_broadened_boson": {},
        "exact_floor_crossings": {},
        "ufloor_sensitivity_matrix": [],
        "bfss_dirac_mass_comparison": {},
        "cancellation_root_cause_audit": {},
        "separation_floor_sweep": [],
        "separation_floor_curve": [],
        "coupling_sensitivity": [],
        "memory_time_scan": [],
        "van_hove_markov_scan": [],
        "temperature_control": [],
        "markov_negative_control": [],
        "long_time_nonrecurrence": {},
        "sharp_boson_extended_diagnostic": {},
        "finite_N_quantile_scaling": [],
        "finite_N_quantum_su2_ed_n4": {},
        "finite_N_quantum_su2_ed": {},
    }

    # 0. Explicit 16x16 Spin(8) Clifford algebra audit for B = (N_BH d_s)^{-1/2} psi^dag Gamma psi
    I2 = np.eye(2, dtype=complex)
    sX = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
    sY = np.array([[0.0, -1j], [1j, 0.0]], dtype=complex)
    sZ = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)
    def kron4(a, b, c, d):
        return np.kron(np.kron(a, b), np.kron(c, d))
    gammas = [
        kron4(sX, I2, I2, I2), kron4(sY, I2, I2, I2),
        kron4(sZ, sX, I2, I2), kron4(sZ, sY, I2, I2),
        kron4(sZ, sZ, sX, I2), kron4(sZ, sZ, sY, I2),
        kron4(sZ, sZ, sZ, sX), kron4(sZ, sZ, sZ, sY),
    ]
    I16 = np.eye(16, dtype=complex)
    max_cliff_err = 0.0
    for i in range(8):
        assert float(np.linalg.norm(gammas[i] - gammas[i].conj().T)) < 1e-15
        for j in range(8):
            target = (2.0 * I16) if i == j else np.zeros((16, 16), dtype=complex)
            max_cliff_err = max(max_cliff_err, float(np.linalg.norm(gammas[i] @ gammas[j] + gammas[j] @ gammas[i] - target)))
    Gamma4 = gammas[0] @ gammas[1] @ gammas[2] @ gammas[3]
    gamma4_herm_err = float(np.linalg.norm(Gamma4 - Gamma4.conj().T))
    gamma4_sq_err = float(np.linalg.norm(Gamma4 @ Gamma4 - I16))
    gamma4_tr = float(abs(np.trace(Gamma4)))
    max_tr_gI = max(float(abs(np.trace(Gamma4 @ gI))) for gI in gammas)
    max_tr_gIgJ = max(float(abs(np.trace(Gamma4 @ gI @ gJ))) for gI in gammas for gJ in gammas)
    ladder_gamma4_norm = float(np.linalg.norm(sum(gI @ Gamma4 @ gI for gI in gammas)))
    ladder_Q_err = float(np.linalg.norm(sum(gI @ I16 @ gI for gI in gammas) - 8.0 * I16))
    # Chirality gamma^9 = gamma^1...gamma^8 and inter-band 3-form Gamma_inter = i gamma^1 gamma^2 gamma^3
    gamma9 = I16.copy()
    for gI in gammas:
        gamma9 = gamma9 @ gI
    gamma9_herm_err = float(np.linalg.norm(gamma9 - gamma9.conj().T))
    gamma9_sq_err = float(np.linalg.norm(gamma9 @ gamma9 - I16))
    gamma9_anticomm_err = max(float(np.linalg.norm(gI @ gamma9 + gamma9 @ gI)) for gI in gammas)
    gamma4_comm_gamma9_err = float(np.linalg.norm(Gamma4 @ gamma9 - gamma9 @ Gamma4))
    Gamma_inter = 1j * (gammas[0] @ gammas[1] @ gammas[2])
    ginter_herm_err = float(np.linalg.norm(Gamma_inter - Gamma_inter.conj().T))
    ginter_sq_err = float(np.linalg.norm(Gamma_inter @ Gamma_inter - I16))
    ginter_anticomm_g9_err = float(np.linalg.norm(Gamma_inter @ gamma9 + gamma9 @ Gamma_inter))
    ladder_ginter_plus2_err = float(np.linalg.norm(sum(gI @ Gamma_inter @ gI for gI in gammas) + 2.0 * Gamma_inter))
    assert gamma9_herm_err < 1e-14 and gamma9_sq_err < 1e-14 and gamma9_anticomm_err < 1e-14
    assert gamma4_comm_gamma9_err < 1e-14 and ginter_herm_err < 1e-14 and ginter_sq_err < 1e-14
    assert ginter_anticomm_g9_err < 1e-14 and ladder_ginter_plus2_err < 1e-14
    # Concrete N_BH=3 non-conservation commutator check on color x spin single-particle Hamiltonian
    # using center-of-mass-centered traceless su(3) adjoint matrices matching Eqs. (23)/(28)
    rng_c = np.random.default_rng(20261202)
    X_adj3 = []
    for _ in range(8):
        M3 = herm(rng_c.standard_normal((3, 3)) + 1j * rng_c.standard_normal((3, 3)))
        X_adj3.append(M3 - (np.trace(M3) / 3.0) * np.eye(3, dtype=complex))
    assert all(abs(np.trace(M3)) < 1e-14 and float(np.linalg.norm(M3 - M3.conj().T)) < 1e-14 for M3 in X_adj3)
    H_yuk_1p = 0.5 * sum(np.kron(X_adj3[i], gammas[i]) for i in range(8))
    B_1p = np.kron(np.eye(3, dtype=complex), Gamma4) / math.sqrt(3.0 * 16.0)
    Q_1p = np.kron(np.eye(3, dtype=complex), I16) / math.sqrt(3.0 * 16.0)
    comm_B_norm = float(np.linalg.norm(H_yuk_1p @ B_1p - B_1p @ H_yuk_1p, ord="fro"))
    comm_Q_norm = float(np.linalg.norm(H_yuk_1p @ Q_1p - Q_1p @ H_yuk_1p, ord="fro"))
    comm_B_exact = np.sum([np.kron(X_adj3[i], gammas[i] @ Gamma4) for i in range(4)], axis=0) / math.sqrt(3.0 * 16.0)
    comm_B_id_err = float(np.linalg.norm((H_yuk_1p @ B_1p - B_1p @ H_yuk_1p) - comm_B_exact, ord="fro"))
    assert max_cliff_err < 1e-14 and gamma4_herm_err < 1e-14 and gamma4_sq_err < 1e-14
    assert gamma4_tr < 1e-14 and max_tr_gI < 1e-14 and max_tr_gIgJ < 1e-14
    assert ladder_gamma4_norm < 1e-14 and ladder_Q_err < 1e-14
    assert comm_Q_norm < 1e-14 and comm_B_norm > 1.0 and comm_B_id_err < 1e-14
    out["spin8_clifford_audit"] = {
        "D_transverse": 8, "d_spin": 16,
        "max_clifford_anticomm_err": max_cliff_err,
        "gamma4_herm_err": gamma4_herm_err, "gamma4_sq_err": gamma4_sq_err,
        "gamma4_trace": gamma4_tr, "max_tr_Gamma_gI": max_tr_gI, "max_tr_Gamma_gIgJ": max_tr_gIgJ,
        "ladder_Gamma4_norm": ladder_gamma4_norm, "ladder_Q_minus_8I_err": ladder_Q_err,
        "gamma9_herm_err": gamma9_herm_err, "gamma9_sq_err": gamma9_sq_err,
        "gamma9_anticomm_err": gamma9_anticomm_err, "gamma4_comm_gamma9_err": gamma4_comm_gamma9_err,
        "gamma_inter_herm_err": ginter_herm_err, "gamma_inter_sq_err": ginter_sq_err,
        "gamma_inter_anticomm_gamma9_err": ginter_anticomm_g9_err,
        "ladder_Gamma_inter_plus_2Gamma_err": ladder_ginter_plus2_err,
        "comm_H_Q_norm": comm_Q_norm, "comm_H_B_norm": comm_B_norm, "comm_H_B_identity_err": comm_B_id_err,
    }

    # 1. Thermal gap scan across D in {3, 5, 8, 9} and T in [0.25, 2.5]
    for D_sc in [3, 5, 8, 9]:
        for T in [0.25, 0.5, 1.0, 1.5, 2.5]:
            mB, UB = solve_thermal_gap(D_sc, 1.0, T)
            out["thermal_gap_scan"].append({"D": D_sc, "T": T, "m_BH": mB, "U_BH": UB})

    # 2. Exact closed-form GFF k=2 theorem + pure KMS backaction test (g0 = 0.18)
    U_H = np.array([[1.0, 1.0], [1.0, -1.0]], dtype=complex) / math.sqrt(2.0)
    g0, g1, p0, p1 = 0.18, 0.14, 0.05, -0.09
    A_cb = build_fv_k_step_comb(np.array([[g0, g1], [g1, g0]]), np.array([[p0, 0.0], [p1, p0]]), 2, 0.0, 1.0)
    A_fr = build_fv_k_step_comb(np.diag([g0, g0]), np.diag([p0, p0]), 2, 0.0, 1.0)
    D1 = math.exp(-2.0 * g0)
    Dp, Dm = math.exp(-4.0 * (g0 + g1)), math.exp(-4.0 * (g0 - g1))
    a_pp = 0.25 * (1.0 + D1 - D1 * math.cos(4.0 * p1) - 0.5 * (Dp + Dm))
    a_mm = 0.25 * (1.0 - D1 - D1 * math.cos(4.0 * p1) + 0.5 * (Dp + Dm))
    err_cb = float(np.linalg.norm(U_H @ A_cb[(0, 1)] @ U_H - np.diag([a_pp, a_mm])))
    err_fr = float(np.linalg.norm(U_H @ A_fr[(0, 1)] @ U_H - 0.5 * (1.0 - D1) * np.diag([0.5 * (1.0 + D1), 0.5 * (1.0 - D1)])))
    assert err_cb < 1e-14 and err_fr < 1e-14
    A_kms_only = build_fv_k_step_comb(np.diag([g0, g0]), np.array([[p0, 0.0], [-0.15, p0]]), 2, 0.0, 1.0)
    ev_kms = np.real(np.diag(U_H @ A_kms_only[(0, 1)] @ U_H))
    p_plus, p_minus = 0.5 * (1.0 + D1), 0.5 * (1.0 - D1)
    assert ev_kms[0] > p_minus * p_plus and ev_kms[1] > p_minus ** 2
    out["closed_form_gff_audit"] = {
        "g0": g0, "g1_test": g1, "p1_test": p1,
        "err_cb": err_cb, "err_fr": err_fr,
        "pure_kms_p1_minus015_ratio_plus": float((ev_kms[0] / p_plus) / p_minus),
        "pure_kms_p1_minus015_ratio_minus": float((ev_kms[1] / p_minus) / p_minus),
    }

    # 2b. Independent single thermal-oscillator direct time-evolution verification of Eq. (32)
    # H = a^dag a + g sigma_z (a + a^dag), beta = ln(11), g = sqrt(0.075), dt = pi/2
    # => exact g0 = 0.18, g1 = 0, p1 = -0.15 (pure quantum KMS backaction realized microscopically!)
    beta_osc = math.log(11.0)
    g_osc = math.sqrt(0.075)
    dt_osc = 0.5 * math.pi
    osc_res = {}
    for n_cut in [20, 30]:
        a_op = np.zeros((n_cut, n_cut), dtype=complex)
        for n in range(1, n_cut):
            a_op[n - 1, n] = math.sqrt(n)
        n_op = a_op.conj().T @ a_op
        x_op = a_op + a_op.conj().T
        U_p = expm(-1j * dt_osc * (n_op + g_osc * x_op))
        U_m = expm(-1j * dt_osc * (n_op - g_osc * x_op))
        boltz_o = np.exp(-beta_osc * np.arange(n_cut, dtype=float))
        rho_o = np.diag(boltz_o / np.sum(boltz_o)).astype(complex)
        K_p = 0.5 * (U_p + U_m)
        K_m = 0.5 * (U_p - U_m)
        app_direct = float(np.real(np.trace((K_m @ K_p) @ rho_o @ (K_m @ K_p).conj().T)))
        amm_direct = float(np.real(np.trace((K_m @ K_m) @ rho_o @ (K_m @ K_m).conj().T)))
        g0_o, g1_o, p1_o = 0.18, 0.0, -0.15
        D1_o = math.exp(-2.0 * g0_o)
        app_eq = 0.25 * (1.0 + D1_o - D1_o * math.cos(4.0 * p1_o) - D1_o * D1_o)
        amm_eq = 0.25 * (1.0 - D1_o - D1_o * math.cos(4.0 * p1_o) + D1_o * D1_o)
        err_o = max(abs(app_direct - app_eq), abs(amm_direct - amm_eq))
        assert err_o < 1e-14
        osc_res[f"fock_{n_cut}"] = {
            "a_pp_direct": app_direct, "a_mm_direct": amm_direct,
            "a_pp_closed_form": app_eq, "a_mm_closed_form": amm_eq, "max_abs_err": err_o,
        }
    out["thermal_oscillator_independent_check"] = osc_res

    # 3. Grid-convergence audit & sharp (gamma_B=0, 500 iter -> <1e-9) vs broadened (gamma_B=0.15 m_BH)
    # Canonical D = 8 transverse SO(8) Yang-Mills-Yukawa planar 2PI thermal bath (lambda = 1, E_0 = lambda^{1/3} = 1)
    D, lam, T, dt = 8, 1.0, 1.5, 0.6
    g_canon = 1.0  # Dimensionless canonical coupling in H_int = g_c E_0 sigma_z (x) B, E_0 = lambda^{1/3} = 1
    m_BH, U_BH = solve_thermal_gap(D, lam, T)
    sol_coarse = solve_planar_2pi_sym(1.0 * U_BH, T, D=D, lam=lam, n_grid=2048, w_max=30.0, n_iter=200, gamma_B_ratio=0.15)
    sol_fine = solve_planar_2pi_sym(1.0 * U_BH, T, D=D, lam=lam, n_grid=4096, w_max=40.0, n_iter=200, gamma_B_ratio=0.15)
    sol_sharp = solve_planar_2pi_sym(1.0 * U_BH, T, D=D, lam=lam, n_grid=4096, w_max=40.0, n_iter=500, gamma_B_ratio=0.0)
    rel_Sint_diff = abs(sol_fine["S_int"] - sol_coarse["S_int"]) / sol_fine["S_int"]
    assert rel_Sint_diff < 1e-4 and sol_fine["kms_err"] < 1e-7 and sol_sharp["kms_err"] < 1e-5
    assert sol_fine["delta_conv"] < 1e-9 and sol_sharp["delta_conv"] < 1e-9
    out["grid_convergence"] = {
        "D": D, "m_BH": m_BH, "U_BH": U_BH,
        "S_int_coarse": sol_coarse["S_int"], "S_int_fine": sol_fine["S_int"],
        "rel_S_int_diff": rel_Sint_diff, "kms_err_fine": sol_fine["kms_err"],
        "delta_conv_fine": sol_fine["delta_conv"],
        "dw_fine": sol_fine["dw"],
        "t_grid_recurrence": float(2.0 * math.pi / sol_fine["dw"]),
    }

    # 3a. 2PI solver-convention sensitivity (init width 0.35 vs 1.0, Im_Sig floor -1e-12 vs -1e-14, raw sum rule)
    sol_w10 = solve_planar_2pi_sym(1.0 * U_BH, T, D=D, lam=lam, n_grid=4096, w_max=40.0, n_iter=200,
                                   gamma_B_ratio=0.15, init_width=1.0, im_floor=-1e-12)
    sol_fl14 = solve_planar_2pi_sym(1.0 * U_BH, T, D=D, lam=lam, n_grid=4096, w_max=40.0, n_iter=200,
                                    gamma_B_ratio=0.15, init_width=0.35, im_floor=-1e-14)
    rho_diff_w10 = float(np.max(np.abs(sol_w10["rho_psi"] - sol_fine["rho_psi"])))
    rho_diff_fl14 = float(np.max(np.abs(sol_fl14["rho_psi"] - sol_fine["rho_psi"])))
    assert rho_diff_w10 < 1e-8 and rho_diff_fl14 < 1e-12
    out["solver_convention_sensitivity"] = {
        "baseline_init_width": 0.35, "alt_init_width": 1.0,
        "baseline_im_floor": -1e-12, "alt_im_floor": -1e-14,
        "baseline_iters": sol_fine["iters_used"], "alt_init_iters": sol_w10["iters_used"],
        "baseline_raw_rho_integral": sol_fine["raw_rho_integral"],
        "baseline_raw_rho_sumrule_err": abs(1.0 - sol_fine["raw_rho_integral"]),
        "max_rho_diff_init_width_1p0": rho_diff_w10,
        "max_rho_diff_im_floor_1e14": rho_diff_fl14,
        "S_int_diff_init_width_1p0": abs(sol_w10["S_int"] - sol_fine["S_int"]),
    }

    # 3b. Exact root-finding for operational floor thresholds p_-(U_floor, T) = h (h in {1e-3, 1e-2})
    def p_minus_of_ratio(r_U_val):
        sol_r = solve_planar_2pi_sym(r_U_val * U_BH, T, D=D, lam=lam, n_grid=4096, w_max=40.0, n_iter=200, gamma_B_ratio=0.15)
        GR_r, _ = compute_fv_matrices(sol_r["w"], sol_r["dw"], sol_r["S_SYM"], dt, 2, g_coup=g_canon)
        return 0.5 * (1.0 - math.exp(-2.0 * float(GR_r[0, 0])))

    for h_thr, key_lbl in [(1e-3, "h_1e3"), (1e-2, "h_1e2")]:
        r_root = brentq(lambda r: p_minus_of_ratio(r) - h_thr, 1.0, 8.0, xtol=1e-6)
        out["exact_floor_crossings"][key_lbl] = {
            "h": h_thr, "U_floor_over_UBH": float(r_root), "U_floor": float(r_root * U_BH),
            "p_minus_at_root": float(p_minus_of_ratio(r_root)),
        }

    # 4. Canonical g_c = 1.0 U / U_BH(T) floor threshold sweep (BPS probe omega_0 = 0, k=2 & k=3)
    # Also cross-check primal-dual solver against exact closed-form R(h) on diagonal k=2!
    max_slemma_gap = 0.0
    max_closed_form_R_err = 0.0
    for r_U in [0.5, 1.0, 1.5, 2.5, 4.0, 6.0, 8.0]:
        U = r_U * U_BH
        sol = solve_planar_2pi_sym(U, T, D=D, lam=lam, gamma_B_ratio=0.15)
        assert sol["kms_err"] < 1e-5
        G_R3, G_I3 = compute_fv_matrices(sol["w"], sol["dw"], sol["S_SYM"], dt, 3, g_coup=g_canon)
        g0_u = float(G_R3[0, 0])
        g1_u = float(G_R3[0, 1])
        p1_u = float(G_I3[1, 0])
        D1_u = math.exp(-2.0 * g0_u)
        p_minus_u = -0.5 * math.expm1(-2.0 * g0_u)
        p_plus_u = 1.0 - p_minus_u
        kms_shift_u = 0.5 * D1_u * (math.sin(2.0 * p1_u) ** 2)
        corr_shift_u = 0.5 * (D1_u ** 2) * (math.sinh(2.0 * g1_u) ** 2)
        app_u = p_plus_u * p_minus_u + kms_shift_u - corr_shift_u
        amm_u = (p_minus_u ** 2) + kms_shift_u + corr_shift_u
        row = {
            "U_over_UBH": r_U, "U": U, "g_c": g_canon, "kms_err": sol["kms_err"], "S_int": sol["S_int"],
            "g0": g0_u, "g1": g1_u, "p1": p1_u, "p_minus": p_minus_u,
            "noise_ratio_sq": (g1_u / g0_u) ** 2, "kms_ratio_sq": (p1_u / g0_u) ** 2,
        }
        for k_s in [2, 3]:
            A_c = build_fv_k_step_comb(G_R3[:k_s, :k_s], G_I3[:k_s, :k_s], k_s, omega_0=0.0, dt=dt)
            A_f = build_fv_k_step_comb(np.diag(np.diag(G_R3[:k_s, :k_s])),
                                       np.diag(np.diag(G_I3[:k_s, :k_s])), k_s, omega_0=0.0, dt=dt)
            mc, gc = eval_fv_floor_suite(A_c, k_s)
            mf, gf = eval_fv_floor_suite(A_f, k_s)
            max_slemma_gap = max(max_slemma_gap, gc, gf)
            for pm, lbl in [(0.0, "unres"), (1e-3, "p1e3"), (1e-2, "p1e2"), (0.1, "p1e1")]:
                ratio_val = mc[pm] / max(mf[pm], 1e-300)
                row[f"k{k_s}_cb_{lbl}"] = mc[pm]
                row[f"k{k_s}_fr_{lbl}"] = mf[pm]
                row[f"k{k_s}_ratio_{lbl}"] = ratio_val
                if k_s == 2 and pm <= p_plus_u:
                    if pm <= p_minus_u:
                        R_exact = amm_u / (p_minus_u ** 2)
                    else:
                        R_exact = ((pm - p_minus_u) * app_u + (p_plus_u - pm) * amm_u) / (
                            (p_plus_u - p_minus_u) * pm * p_minus_u
                        )
                    max_closed_form_R_err = max(max_closed_form_R_err, abs(ratio_val - R_exact))
        out["separation_floor_sweep"].append(row)
    assert max_closed_form_R_err < 1e-6
    out["max_primal_dual_slemma_gap"] = max_slemma_gap
    out["max_closed_form_R_err"] = max_closed_form_R_err

    # 4-cancel. Root-cause audit of 2.31e-8 discrepancy at U = 8 U_BH (16-path catastrophic cancellation vs loewner_ratio)
    sol_8 = solve_planar_2pi_sym(8.0 * U_BH, T, D=D, lam=lam, gamma_B_ratio=0.15)
    GR8, GI8 = compute_fv_matrices(sol_8["w"], sol_8["dw"], sol_8["S_SYM"], dt, 2, g_coup=g_canon)
    g0_8, g1_8, p1_8 = float(GR8[0, 0]), float(GR8[0, 1]), float(GI8[1, 0])
    D1_8 = math.exp(-2.0 * g0_8)
    pm_8 = -0.5 * math.expm1(-2.0 * g0_8)
    pp_8 = 1.0 - pm_8
    kms_8 = 0.5 * D1_8 * (math.sin(2.0 * p1_8) ** 2)
    corr_8 = 0.5 * (D1_8 ** 2) * (math.sinh(2.0 * g1_8) ** 2)
    app_8 = pp_8 * pm_8 + kms_8 - corr_8
    amm_8 = (pm_8 ** 2) + kms_8 + corr_8
    R_ex_8 = amm_8 / (pm_8 ** 2)
    A16_c = build_fv_k_step_comb(GR8, GI8, 2, omega_0=0.0, dt=dt)
    A16_f = build_fv_k_step_comb(np.diag(np.diag(GR8)), np.diag(np.diag(GI8)), 2, omega_0=0.0, dt=dt)
    amm_16 = float(np.real((U_H @ A16_c[(0, 1)] @ U_H)[1, 1]))
    pm_16 = float(np.real((U_H @ (A16_c[(0, 0)] + A16_c[(0, 1)]) @ U_H)[1, 1]))
    mc16, _ = eval_fv_floor_suite(A16_c, 2, (0.0,))
    mf16, _ = eval_fv_floor_suite(A16_f, 2, (0.0,))
    Acf_c = {
        (0, 0): U_H @ np.diag([pp_8 - app_8, pm_8 - amm_8]) @ U_H,
        (0, 1): U_H @ np.diag([app_8, amm_8]) @ U_H,
        (1, 0): U_H @ np.diag([amm_8, app_8]) @ U_H,
        (1, 1): U_H @ np.diag([pm_8 - amm_8, pp_8 - app_8]) @ U_H,
    }
    Acf_f = {
        (0, 0): U_H @ np.diag([pp_8 ** 2, pm_8 * pp_8]) @ U_H,
        (0, 1): U_H @ np.diag([pp_8 * pm_8, pm_8 ** 2]) @ U_H,
        (1, 0): U_H @ np.diag([pm_8 ** 2, pp_8 * pm_8]) @ U_H,
        (1, 1): U_H @ np.diag([pm_8 * pp_8, pp_8 ** 2]) @ U_H,
    }
    mccf, _ = eval_fv_floor_suite(Acf_c, 2, (0.0,))
    mfcf, _ = eval_fv_floor_suite(Acf_f, 2, (0.0,))
    err_16path = abs(mc16[0.0] / mf16[0.0] - R_ex_8)
    err_loewner_only = abs(mccf[0.0] / mfcf[0.0] - R_ex_8)
    pred_cancel_err = abs(amm_16 - amm_8) / (pm_8 ** 2)
    assert err_loewner_only < 1e-11
    assert abs(err_16path - pred_cancel_err) / err_16path < 1e-3
    out["cancellation_root_cause_audit"] = {
        "U_over_UBH": 8.0, "p_minus": pm_8, "p_minus_sq": pm_8 ** 2,
        "a_mm_exact": amm_8, "a_mm_16path": amm_16,
        "abs_err_a_mm_16path": abs(amm_16 - amm_8),
        "abs_err_p_minus_16path": abs(pm_16 - pm_8),
        "ratio_err_16path": err_16path,
        "predicted_cancellation_err": pred_cancel_err,
        "ratio_err_cancellation_free_loewner": err_loewner_only,
    }

    # 4-sens. Sensitivity analysis matrix of U_floor / U_BH across gamma_B, dt, g_c, T
    sens_specs = [
        ("baseline", 0.15, 0.6, 1.0, 1.5),
        ("gamma_B_0p00", 0.00, 0.6, 1.0, 1.5),
        ("gamma_B_0p05", 0.05, 0.6, 1.0, 1.5),
        ("gamma_B_0p30", 0.30, 0.6, 1.0, 1.5),
        ("dt_0p3", 0.15, 0.3, 1.0, 1.5),
        ("dt_1p2", 0.15, 1.2, 1.0, 1.5),
        ("g_c_0p5", 0.15, 0.6, 0.5, 1.5),
        ("g_c_1p5", 0.15, 0.6, 1.5, 1.5),
        ("T_3p0", 0.15, 0.6, 1.0, 3.0),
    ]
    for lbl_s, gBr_s, dt_s, gc_s, T_s in sens_specs:
        if lbl_s == "baseline":
            out["ufloor_sensitivity_matrix"].append({
                "label": lbl_s, "gamma_B_over_mBH": gBr_s, "dt": dt_s, "g_c": gc_s, "T": T_s,
                "U_BH": U_BH,
                "U_floor_over_UBH_h1e2": out["exact_floor_crossings"]["h_1e2"]["U_floor_over_UBH"],
                "U_floor_over_UBH_h1e3": out["exact_floor_crossings"]["h_1e3"]["U_floor_over_UBH"],
            })
            continue
        _, UBH_s = solve_thermal_gap(D, lam, T_s)
        ni_s = 500 if gBr_s == 0.0 else 200
        def pm_s_fn(rU_v):
            sl = solve_planar_2pi_sym(rU_v * UBH_s, T_s, D=D, lam=lam, n_grid=4096, w_max=40.0,
                                      n_iter=ni_s, gamma_B_ratio=gBr_s)
            GRl, _ = compute_fv_matrices(sl["w"], sl["dw"], sl["S_SYM"], dt_s, 2, g_coup=gc_s)
            return -0.5 * math.expm1(-2.0 * float(GRl[0, 0]))
        roots_s = {}
        for h_t, hk in [(1e-2, "h1e2"), (1e-3, "h1e3")]:
            lo_r, hi_r = 0.05, 8.0
            while pm_s_fn(hi_r) > h_t and hi_r < 30.0:
                hi_r *= 1.5
            roots_s[hk] = float(brentq(lambda r: pm_s_fn(r) - h_t, lo_r, hi_r, xtol=1e-5))
        out["ufloor_sensitivity_matrix"].append({
            "label": lbl_s, "gamma_B_over_mBH": gBr_s, "dt": dt_s, "g_c": gc_s, "T": T_s,
            "U_BH": UBH_s,
            "U_floor_over_UBH_h1e2": roots_s["h1e2"],
            "U_floor_over_UBH_h1e3": roots_s["h1e3"],
        })

    # 4-dirac. Exact BFSS Eq. (17) off-diagonal Dirac-mass 2PI comparison at mu=0 half-filling
    #          (n_grid=8192, w_max=50.0, cell-averaged poles):
    #   H_Dirac^BFSS(U) = H_BH + U psi^dag gamma^9 psi + g sum_{I=1}^8 psi^dag gamma^I X^I_BH psi
    #   (chiral bands at +/- U, Dirac gap 2U, omega_F = omega_B = U = g*r, lam_Y^BFSS = D*lam = 8*lam),
    #   plus matched-Yukawa control (chiral bands at +/- U, lam_Y = (D/4)*lam = 2*lam matching Eq. (27)).
    # Compare intra-band 4-form Gamma=gamma^{1234} (exact zero 2PI ladder, O(e^{-beta U}) + subleading
    # O(lam_Y/(2U)^4) chirality-flip satellite) vs inter-band Gamma_inter=i*gamma^{123} (ladder factor -2,
    # O(1) vacuum-polarization peak at w ~ 2U => oscillatory O(U^{-2}) g0 envelope).
    def run_dirac_sweep(yukawa_pref):
        rows = []
        for rU_d in [0.5, 1.0, 2.5, 4.0, 6.0, 8.0]:
            U_d = rU_d * U_BH
            sd = solve_dirac_2pi_sym(
                U_d, T, D=D, lam=lam, n_grid=8192, w_max=50.0, n_iter=350,
                gamma_B_ratio=0.15, yukawa_prefactor=yukawa_pref
            )
            assert sd["delta_conv"] < 1e-9 and sd["ph_sym_err"] < 1e-11
            assert sd["kms_err_intra"] < 1e-5 and sd["kms_err_inter"] < 1e-5
            assert 0.999 <= sd["raw_rho_integral_p"] <= 1.001
            GR_in, GI_in = compute_fv_matrices(sd["w"], sd["dw"], sd["S_intra"], dt, 2, g_coup=g_canon)
            GR_ex, GI_ex = compute_fv_matrices(sd["w"], sd["dw"], sd["S_inter"], dt, 2, g_coup=g_canon)
            # Half the Dirac gap 2U is U, cleanly separating the w~0 intra-band peak from the w~2U+/-m_BH satellite
            S_in_low = np.where(np.abs(sd["w"]) < U_d, sd["S_intra"], 0.0)
            GR_in_low, _ = compute_fv_matrices(sd["w"], sd["dw"], S_in_low, dt, 2, g_coup=g_canon)
            g0_in, g1_in, p1_in = float(GR_in[0, 0]), float(GR_in[0, 1]), float(GI_in[1, 0])
            D1_in = math.exp(-2.0 * g0_in)
            pm_in = -0.5 * math.expm1(-2.0 * g0_in)
            pp_in = 1.0 - pm_in
            kms_in = 0.5 * D1_in * (math.sin(2.0 * p1_in) ** 2)
            corr_in = 0.5 * (D1_in ** 2) * (math.sinh(2.0 * g1_in) ** 2)
            app_in = pp_in * pm_in + kms_in - corr_in
            amm_in = (pm_in ** 2) + kms_in + corr_in
            def R_in_fn(h_v):
                if h_v <= pm_in:
                    return amm_in / (pm_in ** 2)
                return ((h_v - pm_in) * app_in + (pp_in - h_v) * amm_in) / ((pp_in - pm_in) * h_v * pm_in)
            g0_ex = float(GR_ex[0, 0])
            pm_ex = -0.5 * math.expm1(-2.0 * g0_ex)
            rows.append({
                "U_over_UBH": rU_d, "U": U_d, "dirac_gap_2U": 2.0 * U_d,
                "raw_rho_integral_p": sd["raw_rho_integral_p"],
                "delta_conv": sd["delta_conv"],
                "ph_sym_err": sd["ph_sym_err"],
                "kms_err_intra": sd["kms_err_intra"], "kms_err_inter": sd["kms_err_inter"],
                "S_int_intra": sd["S_int_intra"], "S_int_inter": sd["S_int_inter"],
                "inter_peak_omega": sd["inter_peak_omega"],
                "intra_g0": g0_in, "intra_g0_low_freq_share": float(GR_in_low[0, 0]) / g0_in,
                "intra_p_minus": pm_in,
                "intra_k2_ratio_unres": R_in_fn(0.0),
                "intra_k2_ratio_p1e3": R_in_fn(1e-3),
                "intra_k2_ratio_p1e2": R_in_fn(1e-2),
                "inter_g0": g0_ex, "inter_p_minus": pm_ex,
                "inter_g0_times_U2": g0_ex * (U_d ** 2),
                "inter_g0_times_4U2": g0_ex * ((2.0 * U_d) ** 2),
            })
        for idx_d in range(1, len(rows)):
            assert rows[idx_d]["S_int_intra"] < rows[idx_d - 1]["S_int_intra"]
        def pm_dirac_intra(rU_v):
            sd_r = solve_dirac_2pi_sym(
                rU_v * U_BH, T, D=D, lam=lam, n_grid=8192, w_max=50.0, n_iter=350,
                gamma_B_ratio=0.15, yukawa_prefactor=yukawa_pref
            )
            GR_r, _ = compute_fv_matrices(sd_r["w"], sd_r["dw"], sd_r["S_intra"], dt, 2, g_coup=g_canon)
            return -0.5 * math.expm1(-2.0 * float(GR_r[0, 0]))
        r_1e2_d = float(brentq(lambda r: pm_dirac_intra(r) - 1e-2, 1.0, 6.0, xtol=1e-5))
        r_1e3_d = float(brentq(lambda r: pm_dirac_intra(r) - 1e-3, 3.0, 8.5, xtol=1e-5))
        return {
            "yukawa_prefactor": yukawa_pref,
            "lam_Y": (yukawa_pref ** 2) * D * lam,
            "intra_U_floor_over_UBH_h1e2": r_1e2_d,
            "intra_U_floor_over_UBH_h1e3": r_1e3_d,
            "sweep": rows,
        }

    bfss_dirac = run_dirac_sweep(1.0)
    matched_dirac = run_dirac_sweep(0.5)

    # Extended large-U crossover audit for BFSS Dirac (w_max=100.0, n_grid=16384 at U/U_BH in {6, 8, 12, 16},
    # plus n_grid=32768 convergence check on U/U_BH in {12, 16} asserting < 0.2% relative difference in p_-)
    large_u_rows = []
    for rU_lu in [6.0, 8.0, 12.0, 16.0]:
        U_lu = rU_lu * U_BH
        sd_lu = solve_dirac_2pi_sym(
            U_lu, T, D=D, lam=lam, n_grid=16384, w_max=100.0, n_iter=350,
            gamma_B_ratio=0.15, yukawa_prefactor=1.0
        )
        assert sd_lu["delta_conv"] < 1e-9 and sd_lu["ph_sym_err"] < 1e-11
        assert 0.999 <= sd_lu["raw_rho_integral_p"] <= 1.001
        GR_lu, GI_lu = compute_fv_matrices(sd_lu["w"], sd_lu["dw"], sd_lu["S_intra"], dt, 2, g_coup=g_canon)
        S_lu_low = np.where(np.abs(sd_lu["w"]) < U_lu, sd_lu["S_intra"], 0.0)
        GR_lu_low, _ = compute_fv_matrices(sd_lu["w"], sd_lu["dw"], S_lu_low, dt, 2, g_coup=g_canon)
        g0_lu, g1_lu, p1_lu = float(GR_lu[0, 0]), float(GR_lu[0, 1]), float(GI_lu[1, 0])
        D1_lu = math.exp(-2.0 * g0_lu)
        pm_lu = -0.5 * math.expm1(-2.0 * g0_lu)
        kms_lu = 0.5 * D1_lu * (math.sin(2.0 * p1_lu) ** 2)
        corr_lu = 0.5 * (D1_lu ** 2) * (math.sinh(2.0 * g1_lu) ** 2)
        amm_lu = (pm_lu ** 2) + kms_lu + corr_lu
        large_u_rows.append({
            "U_over_UBH": rU_lu, "U": U_lu,
            "w_max": 100.0, "n_grid": 16384,
            "raw_rho_integral_p": sd_lu["raw_rho_integral_p"],
            "delta_conv": sd_lu["delta_conv"],
            "ph_sym_err": sd_lu["ph_sym_err"],
            "S_int_intra": sd_lu["S_int_intra"],
            "intra_g0": g0_lu,
            "intra_p_minus": pm_lu,
            "intra_p_minus_times_exp_betaU": pm_lu * math.exp(U_lu / T),
            "intra_g0_low_freq_share": float(GR_lu_low[0, 0]) / g0_lu,
            "intra_k2_ratio_unres": amm_lu / (pm_lu ** 2),
        })

    grid32k_checks = []
    for rU_chk in [12.0, 16.0]:
        U_chk = rU_chk * U_BH
        sd_32k = solve_dirac_2pi_sym(
            U_chk, T, D=D, lam=lam, n_grid=32768, w_max=100.0, n_iter=350,
            gamma_B_ratio=0.15, yukawa_prefactor=1.0
        )
        assert sd_32k["delta_conv"] < 1e-9 and sd_32k["ph_sym_err"] < 1e-11
        GR_32k, _ = compute_fv_matrices(sd_32k["w"], sd_32k["dw"], sd_32k["S_intra"], dt, 2, g_coup=g_canon)
        pm_32k = -0.5 * math.expm1(-2.0 * float(GR_32k[0, 0]))
        pm_16k = [r["intra_p_minus"] for r in large_u_rows if abs(r["U_over_UBH"] - rU_chk) < 1e-12][0]
        rel_diff_pm = abs(pm_32k - pm_16k) / pm_32k
        assert rel_diff_pm < 2e-3, f"Dirac 32k check failed at U/U_BH={rU_chk}: rel_diff={rel_diff_pm}"
        grid32k_checks.append({
            "U_over_UBH": rU_chk, "w_max": 100.0, "n_grid": 32768,
            "raw_rho_integral_p": sd_32k["raw_rho_integral_p"],
            "intra_p_minus_16384": pm_16k, "intra_p_minus_32768": pm_32k,
            "rel_diff_p_minus": rel_diff_pm,
        })

    out["bfss_dirac_mass_comparison"] = {
        "T": T, "U_BH": U_BH, "mu": 0.0, "n_grid": 8192, "w_max": 50.0, "gamma_B_over_mBH": 0.15,
        "lam_Y_bfss": bfss_dirac["lam_Y"],
        "intra_U_floor_over_UBH_h1e2": bfss_dirac["intra_U_floor_over_UBH_h1e2"],
        "intra_U_floor_over_UBH_h1e3": bfss_dirac["intra_U_floor_over_UBH_h1e3"],
        "inter_ladder_factor": -2.0,
        "sweep": bfss_dirac["sweep"],
        "matched_yukawa_control": matched_dirac,
        "large_U_crossover_wmax100": large_u_rows,
        "large_U_crossover_n32768_check": grid32k_checks,
    }

    # 4a. Dense exact-2PI plotting curve for Fig. 4(a) inserting exact root-found thresholds
    #     (keeps the 7 Table 2 scan points in separation_floor_sweep completely intact)
    sweep_by_rU = {row["U_over_UBH"]: row for row in out["separation_floor_sweep"]}
    r_1e2 = out["exact_floor_crossings"]["h_1e2"]["U_floor_over_UBH"]
    r_1e3 = out["exact_floor_crossings"]["h_1e3"]["U_floor_over_UBH"]
    r_curve_grid = sorted(set(
        list(sweep_by_rU.keys())
        + [2.0, 3.0, 3.35, 3.65, 4.5, 5.0, 5.5, 5.75, 6.5, 7.0, 7.5]
        + [r_1e2, r_1e3]
    ))
    for r_c in r_curve_grid:
        if r_c in sweep_by_rU:
            row_s = sweep_by_rU[r_c]
            out["separation_floor_curve"].append({
                "U_over_UBH": r_c,
                "is_table_point": True,
                "p_minus": row_s["p_minus"],
                "k2_ratio_unres": row_s["k2_ratio_unres"],
                "k2_ratio_p1e3": row_s["k2_ratio_p1e3"],
                "k2_ratio_p1e2": row_s["k2_ratio_p1e2"],
                "k2_ratio_p1e1": row_s["k2_ratio_p1e1"],
            })
        else:
            sol_c2 = solve_planar_2pi_sym(r_c * U_BH, T, D=D, lam=lam, gamma_B_ratio=0.15)
            assert sol_c2["delta_conv"] < 1e-9 and sol_c2["kms_err"] < 1e-5
            GR2, GI2 = compute_fv_matrices(sol_c2["w"], sol_c2["dw"], sol_c2["S_SYM"], dt, 2, g_coup=g_canon)
            g0_c = float(GR2[0, 0])
            g1_c = float(GR2[0, 1])
            p1_c = float(GI2[1, 0])
            D1_c = math.exp(-2.0 * g0_c)
            pm_c2 = -0.5 * math.expm1(-2.0 * g0_c)
            pp_c2 = 1.0 - pm_c2
            kms_c = 0.5 * D1_c * (math.sin(2.0 * p1_c) ** 2)
            corr_c = 0.5 * (D1_c ** 2) * (math.sinh(2.0 * g1_c) ** 2)
            app_c = pp_c2 * pm_c2 + kms_c - corr_c
            amm_c = (pm_c2 ** 2) + kms_c + corr_c

            def R_closed(h_val):
                if h_val <= pm_c2:
                    return amm_c / (pm_c2 ** 2)
                return ((h_val - pm_c2) * app_c + (pp_c2 - h_val) * amm_c) / (
                    (pp_c2 - pm_c2) * h_val * pm_c2
                )

            r_unr = R_closed(0.0)
            r_h1e3 = R_closed(1e-3)
            r_h1e2 = R_closed(1e-2)
            r_h1e1 = R_closed(0.1)
            if r_c == r_1e2:
                assert abs(r_h1e2 - r_unr) < 1e-6
            if r_c == r_1e3:
                assert abs(r_h1e3 - r_unr) < 1e-6
            out["separation_floor_curve"].append({
                "U_over_UBH": r_c,
                "is_table_point": False,
                "p_minus": pm_c2,
                "k2_ratio_unres": r_unr,
                "k2_ratio_p1e3": r_h1e3,
                "k2_ratio_p1e2": r_h1e2,
                "k2_ratio_p1e1": r_h1e1,
            })

    # 4b. Explicit coupling sensitivity at U = U_BH (g_c in {0.5, 1.0, 1.5})
    for gc_val in [0.5, 1.0, 1.5]:
        GR_s, GI_s = compute_fv_matrices(sol_fine["w"], sol_fine["dw"], sol_fine["S_SYM"], dt, 2, g_coup=gc_val)
        pm_s = 0.5 * (1.0 - math.exp(-2.0 * float(GR_s[0, 0])))
        mc, _ = eval_fv_floor_suite(build_fv_k_step_comb(GR_s, GI_s, 2, 0.0, dt), 2)
        mf, _ = eval_fv_floor_suite(build_fv_k_step_comb(np.diag(np.diag(GR_s)), np.diag(np.diag(GI_s)), 2, 0.0, dt), 2)
        out["coupling_sensitivity"].append({
            "g_c": gc_val, "g0": float(GR_s[0, 0]), "p_minus": pm_s,
            "k2_ratio_unres": mc[0.0] / mf[0.0],
            "k2_ratio_p1e3": mc[1e-3] / mf[1e-3],
            "k2_ratio_p1e2": mc[1e-2] / mf[1e-2],
            "k2_ratio_p1e1": mc[0.1] / mf[0.1],
        })

    # 5. Fixed-g_c = 1.0 memory-time scan at U = U_BH (k=2 vs k=3 sign reversal & dephasing saturation)
    for dt_s in [0.15, 0.3, 0.6, 1.0, 1.2, 1.8, 2.5, 4.0, 5.0]:
        G_R3, G_I3 = compute_fv_matrices(sol_fine["w"], sol_fine["dw"], sol_fine["S_SYM"], dt_s, 3, g_coup=g_canon)
        g0_s = float(G_R3[0, 0])
        D1_s = math.exp(-2.0 * g0_s)
        A2c = build_fv_k_step_comb(G_R3[:2, :2], G_I3[:2, :2], 2, 0.4, dt_s)
        A2f = build_fv_k_step_comb(np.diag(np.diag(G_R3[:2, :2])), np.diag(np.diag(G_I3[:2, :2])), 2, 0.4, dt_s)
        A3c = build_fv_k_step_comb(G_R3, G_I3, 3, 0.4, dt_s)
        A3f = build_fv_k_step_comb(np.diag(np.diag(G_R3)), np.diag(np.diag(G_I3)), 3, 0.4, dt_s)
        m2c, _ = eval_fv_floor_suite(A2c, 2, (1e-3,))
        m2f, _ = eval_fv_floor_suite(A2f, 2, (1e-3,))
        m3c, _ = eval_fv_floor_suite(A3c, 3, (1e-3,))
        m3f, _ = eval_fv_floor_suite(A3f, 3, (1e-3,))
        out["memory_time_scan"].append({
            "dt": dt_s, "g_c": g_canon, "g0": g0_s, "D1": D1_s,
            "k2_ratio_p1e3": m2c[1e-3] / m2f[1e-3],
            "k3_ratio_p1e3": m3c[1e-3] / m3f[1e-3],
            "G01_over_G00": float(abs(G_R3[0, 1] / g0_s)),
            "G02_over_G00": float(abs(G_R3[0, 2] / g0_s)),
        })

    # 5b. Van Hove weak-coupling Markovian decorrelation scan (fixed g0 = 0.25, D1 = 0.6065)
    for dt_v in [0.2, 0.6, 1.2, 2.5, 5.0, 10.0, 20.0]:
        GR0, GI0 = compute_fv_matrices(sol_fine["w"], sol_fine["dw"], sol_fine["S_SYM"], dt_v, 2, g_coup=1.0)
        scale = 0.25 / float(GR0[0, 0])
        GRv, GIv = GR0 * scale, GI0 * scale
        A2c = build_fv_k_step_comb(GRv, GIv, 2, 0.0, dt_v)
        A2f = build_fv_k_step_comb(np.diag(np.diag(GRv)), np.diag(np.diag(GIv)), 2, 0.0, dt_v)
        m2c, _ = eval_fv_floor_suite(A2c, 2, (1e-3,))
        m2f, _ = eval_fv_floor_suite(A2f, 2, (1e-3,))
        out["van_hove_markov_scan"].append({
            "dt": dt_v, "g_c_eff": math.sqrt(scale), "g0_fixed": 0.25,
            "D1_fixed": math.exp(-0.5),
            "G01_over_G00": float(abs(GRv[0, 1] / GRv[0, 0])),
            "k2_ratio_p1e3": m2c[1e-3] / m2f[1e-3],
        })

    # 6. Temperature control at fixed U = 3.0, g_c = 1.0 (serializing kms_err explicitly)
    for T_c in [0.25, 0.5, 0.75, 1.0, 1.5, 2.5]:
        _, U_c = solve_thermal_gap(D, lam, T_c)
        sol_c = solve_planar_2pi_sym(3.0, T_c, D=D, lam=lam, gamma_B_ratio=0.15)
        GRc, GIc = compute_fv_matrices(sol_c["w"], sol_c["dw"], sol_c["S_SYM"], dt, 2, g_coup=g_canon)
        pm_c = 0.5 * (1.0 - math.exp(-2.0 * float(GRc[0, 0])))
        mc, _ = eval_fv_floor_suite(build_fv_k_step_comb(GRc, GIc, 2, 0.0, dt), 2, (0.0, 1e-3, 1e-2))
        mf, _ = eval_fv_floor_suite(build_fv_k_step_comb(np.diag(np.diag(GRc)), np.diag(np.diag(GIc)), 2, 0.0, dt), 2, (0.0, 1e-3, 1e-2))
        out["temperature_control"].append({
            "T": T_c, "U_BH": U_c, "g_c": g_canon, "kms_err": sol_c["kms_err"], "p_minus": pm_c,
            "unres_ratio": mc[0.0] / mf[0.0],
            "p1e3_ratio": mc[1e-3] / mf[1e-3],
            "p1e2_ratio": mc[1e-2] / mf[1e-2],
        })

    # 7. Markovian white-noise negative control (S_white = 0.8 on |w| <= 40, g_c = 1.0, omega_0 = 0.4)
    S_white = np.ones_like(sol_fine["w"]) * 0.8
    for k_m in [2, 3]:
        GRw, GIw = compute_fv_matrices(sol_fine["w"], sol_fine["dw"], S_white, dt, k_m, g_coup=g_canon)
        mc, _ = eval_fv_floor_suite(build_fv_k_step_comb(GRw, GIw, k_m, 0.4, dt), k_m, (0.0, 1e-3))
        mf, _ = eval_fv_floor_suite(build_fv_k_step_comb(np.diag(np.diag(GRw)), np.diag(np.diag(GIw)), k_m, 0.4, dt), k_m, (0.0, 1e-3))
        assert abs(mc[1e-3] / mf[1e-3] - 1.0) < 5e-3
        out["markov_negative_control"].append({
            "k": k_m, "S_white": 0.8, "g_c": g_canon, "omega_0": 0.4, "w_max": 40.0,
            "unres_ratio": mc[0.0] / mf[0.0],
            "p1e3_ratio": mc[1e-3] / mf[1e-3],
            "offdiag_norm": float(np.linalg.norm(GRw - np.diag(np.diag(GRw)))),
        })

    # 8. Long-time non-recurrence (both gamma_B = 0.15 m_BH AND exact sharp gamma_B = 0)
    ts_80 = np.linspace(0.0, 80.0, 401)
    C_cont = np.array([np.sum(sol_fine["S_SYM"] * np.exp(-1j * sol_fine["w"] * t)) * sol_fine["dw"] / (2.0 * np.pi)
                       for t in ts_80])
    c0_cont = abs(C_cont[0])
    C_sharp = np.array([np.sum(sol_sharp["S_SYM"] * np.exp(-1j * sol_sharp["w"] * t)) * sol_sharp["dw"] / (2.0 * np.pi)
                        for t in ts_80])
    c0_sharp = abs(C_sharp[0])
    out["long_time_nonrecurrence"] = {
        "max_0_5": float(np.max(np.abs(C_cont[(ts_80 >= 0) & (ts_80 <= 5)]))) / c0_cont,
        "max_10_20": float(np.max(np.abs(C_cont[(ts_80 >= 10) & (ts_80 <= 20)]))) / c0_cont,
        "max_30_50": float(np.max(np.abs(C_cont[(ts_80 >= 30) & (ts_80 <= 50)]))) / c0_cont,
        "max_60_80": float(np.max(np.abs(C_cont[(ts_80 >= 60) & (ts_80 <= 80)]))) / c0_cont,
        "ts_sample": [float(t) for t in ts_80[::2]],
        "C_abs_norm_sample": [float(abs(c) / c0_cont) for c in C_cont[::2]],
    }
    GR_sh, _ = compute_fv_matrices(sol_sharp["w"], sol_sharp["dw"], sol_sharp["S_SYM"], dt, 2, g_coup=g_canon)
    GR_br, _ = compute_fv_matrices(sol_fine["w"], sol_fine["dw"], sol_fine["S_SYM"], dt, 2, g_coup=g_canon)
    out["sharp_vs_broadened_boson"] = {
        "S_int_sharp": sol_sharp["S_int"], "S_int_broadened": sol_fine["S_int"],
        "kms_err_sharp": sol_sharp["kms_err"], "kms_err_broadened": sol_fine["kms_err"],
        "delta_conv_sharp": sol_sharp["delta_conv"], "delta_conv_broadened": sol_fine["delta_conv"],
        "g0_sharp": float(GR_sh[0, 0]), "g0_broadened": float(GR_br[0, 0]),
        "sharp_max_30_50": float(np.max(np.abs(C_sharp[(ts_80 >= 30) & (ts_80 <= 50)]))) / c0_sharp,
        "sharp_max_60_80": float(np.max(np.abs(C_sharp[(ts_80 >= 60) & (ts_80 <= 80)]))) / c0_sharp,
        "C_sharp_abs_norm_sample": [float(abs(c) / c0_sharp) for c in C_sharp[::2]],
    }
    assert out["long_time_nonrecurrence"]["max_60_80"] < 1e-4
    assert out["sharp_vs_broadened_boson"]["sharp_max_60_80"] < 5e-3

    # 8b. Frequency-grid refinement sensitivity for late-time [60, 80] decay (sharp gamma_B=0 & broadened)
    #     PLUS extended-time [0, 200] diagnostic on n = 65,536 (inspecting miniband structure & Im_Sig clip)
    ts_60_80 = ts_80[(ts_80 >= 60.0) & (ts_80 <= 80.0)]
    sharp_refinement = []
    sol_sharp_65536 = None
    for n_ref in [4096, 8192, 16384, 32768, 65536]:
        sol_ref = sol_sharp if n_ref == 4096 else solve_planar_2pi_sym(
            1.0 * U_BH, T, D=D, lam=lam, n_grid=n_ref, w_max=40.0, n_iter=600, gamma_B_ratio=0.0
        )
        assert sol_ref["delta_conv"] < 1e-9
        if n_ref == 65536:
            sol_sharp_65536 = sol_ref
        c0_ref = float(np.sum(sol_ref["S_SYM"]) * sol_ref["dw"] / (2.0 * np.pi))
        c_late = np.array([
            np.sum(sol_ref["S_SYM"] * np.exp(-1j * sol_ref["w"] * t)) * sol_ref["dw"] / (2.0 * np.pi)
            for t in ts_60_80
        ])
        sharp_refinement.append({
            "n_grid": n_ref,
            "w_max": 40.0,
            "dw": sol_ref["dw"],
            "t_grid_recurrence": float(2.0 * math.pi / sol_ref["dw"]),
            "delta_conv": sol_ref["delta_conv"],
            "kms_err": sol_ref["kms_err"],
            "max_60_80": float(np.max(np.abs(c_late))) / c0_ref,
        })
    sol_br_8192 = solve_planar_2pi_sym(
        1.0 * U_BH, T, D=D, lam=lam, n_grid=8192, w_max=40.0, n_iter=200, gamma_B_ratio=0.15
    )
    assert sol_br_8192["delta_conv"] < 1e-9 and sol_br_8192["kms_err"] < 1e-7
    c0_br8 = float(np.sum(sol_br_8192["S_SYM"]) * sol_br_8192["dw"] / (2.0 * np.pi))
    c_late_br8 = np.array([
        np.sum(sol_br_8192["S_SYM"] * np.exp(-1j * sol_br_8192["w"] * t)) * sol_br_8192["dw"] / (2.0 * np.pi)
        for t in ts_60_80
    ])
    out["sharp_boson_grid_refinement"] = {
        "sharp_gammaB0": sharp_refinement,
        "broadened_n4096_max_60_80": out["long_time_nonrecurrence"]["max_60_80"],
        "broadened_n8192_max_60_80": float(np.max(np.abs(c_late_br8))) / c0_br8,
        "broadened_n8192_delta_conv": sol_br_8192["delta_conv"],
    }

    # 8c. Extended-time [0, 200] sharp-boson diagnostic on n = 65,536 (im_floor -1e-12 vs -1e-14)
    sol_sharp_65536_fl14 = solve_planar_2pi_sym(
        1.0 * U_BH, T, D=D, lam=lam, n_grid=65536, w_max=40.0, n_iter=600, gamma_B_ratio=0.0, im_floor=-1e-14
    )
    assert sol_sharp_65536_fl14["delta_conv"] < 1e-9
    ts_200 = np.linspace(0.0, 200.0, 401)  # step 0.5 for fast, smooth extended-time trace
    w65 = sol_sharp_65536["w"]
    dw65 = sol_sharp_65536["dw"]
    S65 = sol_sharp_65536["S_SYM"]
    c0_65 = float(np.sum(S65) * dw65 / (2.0 * np.pi))
    C65_200 = np.array([np.sum(S65 * np.exp(-1j * w65 * t)) * dw65 / (2.0 * np.pi) for t in ts_200])
    S65_14 = sol_sharp_65536_fl14["S_SYM"]
    c0_65_14 = float(np.sum(S65_14) * dw65 / (2.0 * np.pi))
    C65_14_late = np.array([
        np.sum(S65_14 * np.exp(-1j * w65 * t)) * dw65 / (2.0 * np.pi)
        for t in ts_200[ts_200 >= 60.0]
    ])
    # Also broadened on [0, 200] (well inside t_grid = 321.70 on n=4096, use n=8192 t_grid=643.4)
    Cbr_200 = np.array([
        np.sum(sol_br_8192["S_SYM"] * np.exp(-1j * sol_br_8192["w"] * t)) * sol_br_8192["dw"] / (2.0 * np.pi)
        for t in ts_200
    ])
    # Detect continuous polaron minibands (rho_psi > 1e-4)
    rho65 = sol_sharp_65536["rho_psi"]
    sup65 = rho65 > 1e-4
    edg65 = np.diff(sup65.astype(int))
    mb_starts = w65[np.where(edg65 == 1)[0] + 1]
    mb_ends = w65[np.where(edg65 == -1)[0]]
    minibands = [[float(a), float(b), float(b - a)] for a, b in zip(mb_starts, mb_ends)]
    clipped_wt_12 = float(np.sum(rho65[sol_sharp_65536["Im_Sig_raw"] > -1e-12]) * dw65)
    clipped_wt_14 = float(np.sum(sol_sharp_65536_fl14["rho_psi"][sol_sharp_65536_fl14["Im_Sig_raw"] > -1e-14]) * dw65)
    ts_late = ts_200[ts_200 >= 60.0]
    out["sharp_boson_extended_diagnostic"] = {
        "n_grid": 65536, "t_grid_recurrence": float(2.0 * math.pi / dw65),
        "raw_rho_integral": sol_sharp_65536["raw_rho_integral"],
        "max_rho_psi": float(np.max(rho65)),
        "max_abs_drho_dw": float(np.max(np.abs(np.diff(rho65) / dw65))),
        "max_abs_dS_dw": float(np.max(np.abs(np.diff(S65) / dw65))),
        "clipped_weight_im1e12": clipped_wt_12,
        "clipped_weight_im1e14": clipped_wt_14,
        "miniband_intervals_rho_gt_1e4": minibands,
        "max_60_80_im1e12": float(np.max(np.abs(C65_200[(ts_200 >= 60.0) & (ts_200 <= 80.0)]))) / c0_65,
        "max_100_140_im1e12": float(np.max(np.abs(C65_200[(ts_200 >= 100.0) & (ts_200 <= 140.0)]))) / c0_65,
        "max_160_200_im1e12": float(np.max(np.abs(C65_200[(ts_200 >= 160.0) & (ts_200 <= 200.0)]))) / c0_65,
        "max_60_80_im1e14": float(np.max(np.abs(C65_14_late[(ts_late >= 60.0) & (ts_late <= 80.0)]))) / c0_65_14,
        "max_100_140_im1e14": float(np.max(np.abs(C65_14_late[(ts_late >= 100.0) & (ts_late <= 140.0)]))) / c0_65_14,
        "max_160_200_im1e14": float(np.max(np.abs(C65_14_late[(ts_late >= 160.0) & (ts_late <= 200.0)]))) / c0_65_14,
        "max_diff_im1e12_vs_im1e14_on_60_200": float(np.max(np.abs(np.abs(C65_200[ts_200 >= 60.0]) / c0_65 - np.abs(C65_14_late) / c0_65_14))),
        "ts_200_sample": [float(t) for t in ts_200[::2]],
        "C_sharp_65536_abs_norm_200": [float(abs(c) / c0_65) for c in C65_200[::2]],
        "C_broadened_8192_abs_norm_200": [float(abs(c) / c0_br8) for c in Cbr_200[::2]],
    }
    assert out["sharp_boson_extended_diagnostic"]["max_diff_im1e12_vs_im1e14_on_60_200"] < 1e-10
    assert out["sharp_boson_extended_diagnostic"]["max_160_200_im1e12"] < 1e-4

    cdf = np.cumsum(sol_fine["S_SYM"]) * sol_fine["dw"]
    cdf /= cdf[-1]
    for N_eff in [2, 4, 8, 16]:
        M_m = N_eff ** 2
        w_d = np.interp((np.arange(M_m) + 0.5) / M_m, cdf, sol_fine["w"])
        C_d = np.array([np.mean(np.exp(-1j * w_d * t)) for t in ts_80])
        C_d_200 = np.array([np.mean(np.exp(-1j * w_d * t)) for t in ts_200[::2]]) if N_eff in [2, 4] else []
        late = ts_80 >= 30.0
        out["finite_N_quantile_scaling"].append({
            "N_BH": N_eff, "M_modes": M_m,
            "late_30_80_max": float(np.max(np.abs(C_d[late]))),
            "C_abs_sample": [float(abs(c)) for c in C_d[::2]] if N_eff in [2, 4] else [],
            "C_abs_sample_200": [float(abs(c)) for c in C_d_200] if N_eff in [2, 4] else [],
        })

    # Rayleigh-Ritz exact-L_a quantum SU(2) bosonic YM singlet ED convergence check (n_fock = 4 -> 6)
    ed4 = finite_N_quantum_bosonic_sym_ed_correlator(N_c=2, lam_th=1.0, mu_mass=1.5, T=1.0, n_fock=4)
    ed6 = finite_N_quantum_bosonic_sym_ed_correlator(N_c=2, lam_th=1.0, mu_mass=1.5, T=1.0, n_fock=6)
    assert ed6["E0"] <= ed4["E0"] + 1e-12  # True Rayleigh-Ritz variational monotonicity!
    assert ed6["late_60_80_max_revival"] > 0.5
    out["finite_N_quantum_su2_ed_n4"] = {
        "n_fock": ed4["n_fock"], "full_dim": ed4["full_dim"], "singlet_dim": ed4["singlet_dim"],
        "E0": ed4["E0"], "su2_alg_err": ed4["su2_alg_err"], "gauss_comm_err": ed4["gauss_comm_err"],
        "late_30_80_max_revival": ed4["late_30_80_max_revival"],
        "late_60_80_max_revival": ed4["late_60_80_max_revival"],
    }
    out["finite_N_quantum_su2_ed"] = ed6

    return out


# =============================================================================
# Publication-Grade Multi-Panel Vector PDF Figures (4 Figures)
# =============================================================================
def generate_figures(data, fig_dir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 9.5,
        "axes.labelsize": 10,
        "axes.titlesize": 10.5,
        "legend.fontsize": 8.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "lines.linewidth": 1.8,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "savefig.bbox": "tight",
    })
    fig_dir = Path(fig_dir)
    fig_dir.mkdir(parents=True, exist_ok=True)

    # --- Figure 1: Axis 1 (Type I/II/III Relative CPL & Modular Trade-off) ---
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 3.8))
    # (a) T1: Infinite-dim faithful shift & Type II_1 MASA diffeo vs finite truncation
    ax = axes[0]
    ks = [r["k"] for r in data["N1"]["shift_counterexample"]]
    sums = [r["sum"] for r in data["N1"]["shift_counterexample"]]
    ex_sums = [r["exact_value_sum"] for r in data["N1"]["shift_counterexample"]]
    ax.semilogy(ks, sums, "o", color="#1b4f72", markersize=5.5, label=r"Properly infinite shift ($\delta_F+\delta_B$)")
    ax.semilogy(ks, ex_sums, "--", color="#2e86c1", label=r"Exact value $2/(2^k+1)$")
    ax.axhline(1.0, color="#b03a2e", linestyle=":", linewidth=2.0, label=r"Finite-truncation floor $\delta_F+\delta_B\geq 1$")
    ax.set_xlabel(r"Shift parameter $k$")
    ax.set_ylabel(r"Bidirectional sum $\delta_F + \delta_B$")
    ax.set_title(r"(a) Faithful, $\chi_{\{1\}}=0$ Counterexample")
    ax.legend(loc="lower left", frameon=True, framealpha=0.92)

    # (b) T2: Uniform modular-CPL trade-off vs M
    ax = axes[1]
    Ms = sorted(set(r["M"] for r in data["N2"]["weyl_tradeoff"]))
    mins = [min(r["min_sum"] for r in data["N2"]["weyl_tradeoff"] if r["M"] == m) for m in Ms]
    maxs = [max(r["max_sum"] for r in data["N2"]["weyl_tradeoff"] if r["M"] == m) for m in Ms]
    exb = [1.0 - 1.0 / m for m in Ms]
    ax.plot(Ms, exb, "s-", color="#922b21", label=r"Exact bound $1 - 1/M$")
    ax.plot(Ms, mins, "o", color="#117a65", markersize=8, fillstyle="none", markeredgewidth=2, label="Observed min (350 trials)")
    ax.fill_between(Ms, mins, maxs, color="#76d7c4", alpha=0.25, label="Random trial envelope")
    ax.set_xlabel(r"Number of outcomes $M$")
    ax.set_ylabel(r"$\Delta_{\mathrm{mod}}(\mathcal{I}) + \delta_F(\mathcal{I})$")
    ax.set_title(r"(b) Weyl-Group Analog of Uniform Trade-Off")
    ax.set_xticks(Ms)
    ax.set_ylim(0.4, 2.05)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    # (c) T2: Predual state-stationarity collapse vs uniform op-norm persistence
    ax = axes[2]
    dEs = [r["dE"] for r in data["N2"]["predual_vs_opnorm"]]
    dKMS = [r["delta_KMS_predual"] for r in data["N2"]["predual_vs_opnorm"]]
    dMod = [r["Delta_mod_opnorm"] for r in data["N2"]["predual_vs_opnorm"]]
    ax.loglog(dEs, dMod, "s-", color="#922b21", label=r"Uniform $\sup_t\|\sigma_t^\varphi(P)-P\|_{\mathrm{op}}$")
    ax.loglog(dEs, dKMS, "o-", color="#1f618d", label=r"Predual $\|\varphi\circ\Phi^*-\varphi\|_{\mathcal{M}_*}$")
    ax.set_xlabel(r"Modular splitting $\Delta E$")
    ax.set_ylabel("Norm defect")
    ax.set_title(r"(c) Predual Collapse vs. Op-Norm Floor")
    ax.invert_xaxis()
    ax.legend(loc="lower left", frameon=True, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig1_typeIII_rcpl_modular.pdf")
    plt.close(fig)

    # --- Figure 2: Axis 1 Part 2 (Multi-Step Combs & Continuous-Time QND) ---
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 3.8))
    # (a) K=3, 4 delay-line hierarchy
    ax = axes[0]
    ks3 = [2, 3]
    d3_bf = [r["dF_cb"] for r in data["N3"]["delay3_backflow"]]
    d3_dp = [r["dF_cb"] for r in data["N3"]["delay3_depolarizing_suppression"]]
    ks4 = [2, 3, 4]
    d4_bf = [r["dF_cb"] for r in data["N3"]["delay4_backflow"]]
    ax.plot(ks3, d3_bf, "o-", color="#922b21", label=r"$K=3$ backflow ($0\to 1$)")
    ax.plot(ks3, d3_dp, "s--", color="#1b4f72", label=r"$K=3$ $\mathcal{U}_{\mathrm{dep}}$ ($0.5\to 0$)")
    ax.plot(ks4, d4_bf, "^-.", color="#b9770e", label=r"$K=4$ backflow ($0,0\to 1$)")
    ax.set_xlabel(r"Comb length $k$")
    ax.set_ylabel(r"Retained-bath forward defect $\delta_F^{(k),\mathrm{comb}}$")
    ax.set_title(r"(a) Strict $K$-Step Delay-Line Hierarchy")
    ax.set_xticks([2, 3, 4])
    ax.set_ylim(-0.08, 1.42)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    # (b) Thermal Gibbs K=3 telescoping bound & memory revival
    ax = axes[1]
    k_th = [r["k"] for r in data["N3"]["delay3_thermal_heisenberg"]]
    dB_fr = [r["dB_fr"] for r in data["N3"]["delay3_thermal_heisenberg"]]
    dB_cb = [r["dB_cb"] for r in data["N3"]["delay3_thermal_heisenberg"]]
    lb_fr = [r["telescoping_fresh_lb"] for r in data["N3"]["delay3_thermal_heisenberg"]]
    lb_cb = [r["telescoping_comb_lb"] for r in data["N3"]["delay3_thermal_heisenberg"]]
    mu_B = [r["mu_rel_B"] for r in data["N3"]["delay3_thermal_heisenberg"]]
    ax.plot(k_th, dB_fr, "o-", color="#1f618d", label=r"$\delta_B^{(k),\mathrm{fresh}}$")
    ax.plot(k_th, lb_fr, "o--", color="#5dade2", label=r"Bound $1-\bar{m}_x^{k-2}m_x$")
    ax.plot(k_th, dB_cb, "s-", color="#922b21", label=r"$\delta_B^{(k),\mathrm{comb}}$")
    ax.plot(k_th, lb_cb, "s--", color="#e67e22", label="Mem.-cond. bound")
    ax.plot(k_th, mu_B, "^:", color="#1e8449", label=r"Memory $\mu_{\mathrm{rel}}^{(k,B)}$")
    ax.set_xlabel(r"Comb length $k$")
    ax.set_ylabel("Backward defect / memory")
    ax.set_title(r"(b) Thermal Gibbs $K=3$ Revival")
    ax.set_xticks(k_th)
    ax.set_ylim(-0.08, 2.08)
    ax.legend(loc="upper left", fontsize=7.8, frameon=True, framealpha=0.92)

    # (c) Continuous-time QND vs retained-trajectory & reset non-Markovian OU
    ax = axes[2]
    qnd_plot = data["N3"]["continuous_time_qnd"]
    Ts = [r["T"] for r in qnd_plot]
    unr = [r["unrestricted_sum"] for r in qnd_plot]
    fm = [r["floor_reg_Markov"] for r in qnd_plot]
    fou_ret = [r["floor_reg_OU_retained"] for r in qnd_plot]
    fou_rst = [r["floor_reg_OU_reset"] for r in qnd_plot]
    ax.semilogy(Ts, unr, "k--", label=r"Unrestricted $\delta_F+\delta_B\geq 1$")
    ax.semilogy(Ts, fou_rst, "^:", color="#d35400", label=r"Reset OU $=$ var.-matched white")
    ax.semilogy(Ts, fou_ret, "s-", color="#b03a2e", label=r"Retained OU ($\tau_c=10$, joint)")
    ax.semilogy(Ts, fm, "o-", color="#117a65", label=r"Lower-var. Markov QND ($\gamma=1$)")
    ax.set_xlabel(r"Coarse-graining window $T$")
    ax.set_ylabel("Relative defect")
    ax.set_title("(c) Continuous-Time QND vs. Colored OU")
    ax.set_ylim(1e-5, 3.2)
    ax.legend(loc="lower right", fontsize=7.0, frameon=True, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig2_multistep_continuous_comb.pdf")
    plt.close(fig)

    # --- Figure 3: Axis 2 Part 1 (Covariant Riesz P_O & U(5) Bosonic YM Backreaction) ---
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 3.8))
    # (a) Four Born-Huang scaling families: O(Delta^{-2}), O(Delta^{-3/2}), O(Delta^{-1}), and O(1) -> 5/4
    ax = axes[0]
    gaps = [r["Delta_gap"] for r in data["N4"]["fuzzy_sphere_born_huang"]]
    Vg = [r["V_geom_exact"] for r in data["N4"]["fuzzy_sphere_born_huang"]]
    c_as = data["N4"]["fuzzy_sphere_asymptote"]["c_exact_gap_to_zero"]
    g32 = [r["Delta_gap"] for r in data["N4"]["intermediate_3_2_counterexample"]]
    V32 = [r["V_geom_analytic"] for r in data["N4"]["intermediate_3_2_counterexample"]]
    inv_gaps = [r["Delta_gap"] for r in data["N4"]["antipodal_inv_gap_counterexample"]]
    inv_Vg = [r["V_geom_analytic"] for r in data["N4"]["antipodal_inv_gap_counterexample"]]
    ap_gaps = [r["Delta_gap"] for r in data["N4"]["antipodal_counterexample"]]
    ap_Vg = [r["V_geom_analytic"] for r in data["N4"]["antipodal_counterexample"]]
    ax.loglog(gaps, Vg, "o-", color="#1b4f72", label=r"Fuzzy ($j{=}1,N{=}4$): $O(\Delta_{\mathrm{gap}}^{-2})$")
    ref_g = np.array(gaps)
    ax.loglog(ref_g, c_as / (ref_g ** 2), "--", color="#b03a2e", label=r"Asymptote $c\,\Delta_{\mathrm{gap}}^{-2}$")
    ax.loglog(g32, V32, "D-", color="#6c3483", markersize=4.5, label=r"Antipodal $N{=}3$: $\sim 2\sqrt{2}\,\Delta_{\mathrm{gap}}^{-3/2}$")
    ax.loglog(inv_gaps, inv_Vg, "^-", color="#b9770e", label=r"Antipodal $N{=}3$: $1+\Delta_{\mathrm{gap}}^{-1}$")
    ax.loglog(ap_gaps, ap_Vg, "s-", color="#117a65", label=r"Antipodal $N{=}3$: $O(1)\to 5/4$")
    ax.set_xlabel(r"Riesz spectral gap $\Delta_{\mathrm{gap}}(X)$")
    ax.set_ylabel("Born–Huang potential " + r"$\Delta V_{\mathrm{geom}}$")
    ax.set_title(r"(a) Four Born–Huang Scaling Families")
    ax.set_ylim(3e-2, 4e8)
    ax.invert_xaxis()
    ax.legend(loc="upper left", fontsize=6.4, frameon=True, framealpha=0.94)

    # (b) Real-time U(5) bosonic Yang-Mills infall: r_probe, R_BH_intr, Delta_gap (dense per-step extrema)
    traj = data["N4"]["yoshida_u5_backreaction"]["trajectory"]
    ts_y = [p["t"] for p in traj]
    ax = axes[1]
    ax.plot(ts_y, [p["r_probe"] for p in traj], "-", color="#1b4f72", linewidth=1.5, label=r"$r_{\mathrm{probe}}(t)$")
    ax.plot(ts_y, [p["R_BH_intr"] for p in traj], "--", color="#b9770e", linewidth=1.5, label=r"$R_{\mathrm{BH}}^{\mathrm{intr}}(t)$")
    ax.plot(ts_y, [p["Delta_gap"] / 2.0 for p in traj], ":", color="#922b21", linewidth=1.8, label=r"$\Delta_{\mathrm{gap}}(t)/2$")
    ax.set_xlabel(r"Time $t$")
    ax.set_ylabel("Scale / half-gap")
    ax.set_title(r"(b) $U(5)$ Bosonic YM Backreaction")
    ax.set_ylim(-0.22, 5.25)
    ax.legend(loc="upper right", fontsize=8.0, frameon=True, framealpha=0.92)

    # (c) Real-time string surge, BFG mismatch spike, and intrinsic multi-matrix Gram drop
    ax = axes[2]
    ax.plot(ts_y, [p["W_norm"] for p in traj], "-", color="#117a65", linewidth=1.4, label=r"Off-diag. $\|W(t)\|_F$")
    ax.plot(ts_y, [p["B_riesz_norm"] for p in traj], "--", color="#922b21", linewidth=1.4, label=r"BFG mismatch $\|\mathcal{B}_{\mathrm{Riesz}}\|_F$")
    ax.plot(ts_y, [p["lambda_min_G_intr"] for p in traj], "-.", color="#6c3483", linewidth=1.5, label=r"Gram $\lambda_{\min}(G_{\mathrm{intr}})$")
    ax.set_xlabel(r"Time $t$")
    ax.set_ylabel("Gauge-invariant norm / eigval")
    ax.set_title(r"(c) String Surge, BFG Spike & Gram Drop")
    ax.set_ylim(-0.08, 1.95)
    ax.legend(loc="upper right", fontsize=8.0, frameon=True, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig3_covariant_riesz_backreaction.pdf")
    plt.close(fig)

    # --- Figure 4: Axis 2 Part 2 (Large-N D=8 YM-Yukawa 2PI Bath & Floor Threshold) ---
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 3.8))
    # (a) Floor threshold vs U / U_BH(T) at canonical g_c = 1.0 (dense exact-2PI curve with exact threshold kinks)
    sw_curve = data["N5"]["separation_floor_curve"]
    u_r = [r["U_over_UBH"] for r in sw_curve]
    table_idxs = [i for i, r in enumerate(sw_curve) if r["is_table_point"]]
    cr = data["N5"]["exact_floor_crossings"]
    ax = axes[0]
    ax.plot(u_r, [r["k2_ratio_unres"] for r in sw_curve], "k--", zorder=4, label="Unrestricted")
    ax.plot(u_r, [r["k2_ratio_p1e3"] for r in sw_curve], "o-", markevery=table_idxs, color="#922b21", zorder=3, label=r"$p_{\min}=10^{-3}$")
    ax.plot(u_r, [r["k2_ratio_p1e2"] for r in sw_curve], "s-", markevery=table_idxs, color="#1b4f72", zorder=3, label=r"$p_{\min}=10^{-2}$")
    ax.plot(u_r, [r["k2_ratio_p1e1"] for r in sw_curve], "^-", markevery=table_idxs, color="#117a65", zorder=3, label=r"$p_{\min}=10^{-1}$")
    ax.axvline(cr["h_1e3"]["U_floor_over_UBH"], color="#922b21", linestyle=":", linewidth=1.1, alpha=0.8)
    ax.axvline(cr["h_1e2"]["U_floor_over_UBH"], color="#1b4f72", linestyle=":", linewidth=1.1, alpha=0.8)
    ax.axhline(1.0, color="gray", linestyle=":", linewidth=1.2)
    ax.set_xlabel(r"Separation ratio $U / U_{\mathrm{BH}}(T)$")
    ax.set_ylabel(r"2-step comb/fresh ratio")
    ax.set_title(r"(a) Floor Threshold ($D=8, T=1.5, g_c=1$)")
    ax.set_ylim(0.92, 2.95)
    ax.legend(loc="upper right", ncol=2, fontsize=7.4, frameon=True, framealpha=0.92)

    # (b) k=2 vs k=3 sign reversal (fixed g_c=1) contrasted with Van Hove fixed-g0=0.25 scan
    mt = data["N5"]["memory_time_scan"]
    vh = [r for r in data["N5"]["van_hove_markov_scan"] if r["dt"] <= 5.05]
    dts = [r["dt"] for r in mt]
    ax = axes[1]
    ax.plot(dts, [r["k2_ratio_p1e3"] for r in mt], "o-", color="#922b21", label=r"$k=2$ (fixed $g_c=1$)")
    ax.plot(dts, [r["k3_ratio_p1e3"] for r in mt], "s-", color="#1b4f72", label=r"$k=3$ (fixed $g_c=1$)")
    ax.plot([r["dt"] for r in vh], [r["k2_ratio_p1e3"] for r in vh], "^--", color="#117a65",
            label=r"Van Hove $k=2$ ($g_0=0.25$)")
    ax.axhline(1.0, color="black", linestyle=":", linewidth=1.3, label="Unseparated (1.0)")
    ax.set_xlabel(r"Step interval $\Delta t$")
    ax.set_ylabel(r"Floor-regularized comb/fresh ratio")
    ax.set_title(r"(b) Sign Reversal & Dephasing vs. Van Hove")
    ax.set_ylim(0.80, 3.1)
    ax.legend(loc="upper right", fontsize=7.6, frameon=True, framealpha=0.92)

    # (c) Extended-time [0, 200] planar 2PI decay (broadened n=8192 & sharp n=65536) vs discrete quantile spectra
    #     (unconverged D=2 SU(2) ED is de-emphasized and reported strictly as a qualitative contrast in Appendix A.2)
    ax = axes[2]
    ext = data["N5"]["sharp_boson_extended_diagnostic"]
    q2 = data["N5"]["finite_N_quantile_scaling"][0]
    q4 = data["N5"]["finite_N_quantile_scaling"][1]
    t200 = ext["ts_200_sample"]
    ax.semilogy(t200, np.maximum(ext["C_broadened_8192_abs_norm_200"], 1e-7), "-", color="#117a65",
                linewidth=2.0, label=r"2PI ($\gamma_B=0.15 m_{\mathrm{BH}}$, $n{=}8192$)")
    ax.semilogy(t200, np.maximum(ext["C_sharp_65536_abs_norm_200"], 1e-7), "-", color="#1b4f72",
                linewidth=1.5, label=r"2PI ($\gamma_B=0$, $n{=}65536$)")
    ax.semilogy(t200, np.maximum(q2["C_abs_sample_200"], 1e-7), "--", color="#b9770e",
                alpha=0.80, linewidth=1.1, label=r"Quantile $N_{\mathrm{BH}}=2$")
    ax.semilogy(t200, np.maximum(q4["C_abs_sample_200"], 1e-7), ":", color="#922b21",
                alpha=0.80, linewidth=1.1, label=r"Quantile $N_{\mathrm{BH}}=4$")
    ax.set_xlabel(r"Real time $t$")
    ax.set_ylabel(r"Normalized $|C(t)| / C(0)$")
    ax.set_title(r"(c) Extended Planar 2PI Decay vs. Discrete Modes")
    ax.set_ylim(5e-7, 2.5)
    ax.legend(loc="lower left", fontsize=6.9, frameon=True, framealpha=0.94)

    fig.tight_layout()
    fig.savefig(fig_dir / "fig4_largeN_sym_bath_floor.pdf")
    plt.close(fig)


def count_numeric_fields(obj):
    if isinstance(obj, bool):
        return 0
    if isinstance(obj, (int, float)):
        return 1
    if isinstance(obj, list):
        return sum(count_numeric_fields(x) for x in obj)
    if isinstance(obj, dict):
        return sum(count_numeric_fields(v) for v in obj.values())
    return 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--no-figures", action="store_true")
    args = parser.parse_args()

    root = Path(__file__).resolve().parent.parent
    docs_dir = root / "docs"
    docs_dir.mkdir(parents=True, exist_ok=True)
    fig_dir = root / "paper" / "figures"

    results = {
        "metadata": {
            "python_version": platform.python_version(),
            "numpy_version": np.__version__,
            "platform": platform.platform(),
            "random_matrix_physical_baths": 0,
        },
        "N1": run_N1(),
        "N2": run_N2(),
        "N3": run_N3(),
        "N4": run_N4(),
        "N5": run_N5(),
    }
    n_fields = sum(count_numeric_fields(results[m]) for m in ("N1", "N2", "N3", "N4", "N5"))
    results["metadata"]["serialized_numeric_fields"] = n_fields

    json_path = docs_dir / "numerical_verification.json"
    raw = json.dumps(results, indent=2, sort_keys=True, allow_nan=False)
    with open(json_path, "w", encoding="utf-8", newline="\n") as f:
        f.write(raw + "\n")
    sha = hashlib.sha256(json_path.read_bytes()).hexdigest()

    if not args.no_figures:
        generate_figures(results, fig_dir)

    print(f"VERIFICATION_SUITE_OK: fields={n_fields}, json_sha256={sha}")
    print(f"  N4 U(5) YM: max_dE={results['N4']['yoshida_u5_backreaction']['dt_005_max_dE']:.2e}, "
          f"max_Gauss={results['N4']['yoshida_u5_backreaction']['max_Gauss']:.2e}, "
          f"min_gap={results['N4']['yoshida_u5_backreaction']['min_Delta_gap']:.4f}")
    print(f"  N5 2PI YMY: grid_diff={results['N5']['grid_convergence']['rel_S_int_diff']:.2e}, "
          f"max_slemma_gap={results['N5']['max_primal_dual_slemma_gap']:.2e}, "
          f"SU2_ED_singlet_dim={results['N5']['finite_N_quantum_su2_ed']['singlet_dim']}, "
          f"SU2_ED_revival_60_80={results['N5']['finite_N_quantum_su2_ed']['late_60_80_max_revival']:.4f}, "
          f"2PI_decay_60_80={results['N5']['long_time_nonrecurrence']['max_60_80']:.2e}")


if __name__ == "__main__":
    main()
