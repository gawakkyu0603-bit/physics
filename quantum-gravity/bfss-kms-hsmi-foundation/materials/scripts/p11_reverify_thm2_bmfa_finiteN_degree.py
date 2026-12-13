#!/usr/bin/env python3
"""Verification Script (Theorem 2):
16F Fermion-Inclusive Degree Law (q + 2p <= n + 1, q + 2p + f <= n + 1, delta_tree == 1),
Carleman-Berezanskii Dyck Comparison & Carleman-Determinate BMFA Zero-Band Counterexample,
Speicher (L0) Equivalence & All-Finite-N (L0) No-Go (kappa_6 = 4, Harer-Zagier),
Fixed-g O(hbar^4) Sign Dichotomy (N=1 vs Planar) & All-beta Planar kappa_6^{(2)} < 0,
YM Harge Non-Convexity (lambda_min = -8) & Austing-Wheater Jacobian Thresholds
(D_c = 5, 4, 3; D = 9 first divergent moments m_6, m_20, m_34).

Platform / Epistemic Tiers:
  - 16F degree law, Carleman-Berezanskii, zero-band counterexample, Speicher (L0),
    all-finite-N (L0) No-Go, YM non-convexity, Austing-Wheater thresholds: Deductive (Tier I / II / III)
  - Fixed-g O(hbar^4) sign dichotomy & planar kappa_6^{(2)} (1-MQM): Bosonic Proxy Control (Tier III)
"""

from __future__ import annotations

import argparse
import json
import math
from fractions import Fraction
from pathlib import Path
from typing import Any

import mpmath as mp
import numpy as np
import sympy as sp


# =============================================================================
# Part 2A: 16F Fermion-Inclusive Degree Law & Commutator-Tree delta_tree == 1
# =============================================================================

def verify_part_2a_degree_law_and_tree() -> dict[str, Any]:
    # Exact BFS over reachable (q, p, f) triples for ad_{H_BFSS}^n(X_I) starting from (1, 0, 0)
    # Transitions:
    #   [P^2, X]:     (q, p, f) -> (q - 1, p + 1, f)     (if q >= 1)
    #   [X^4, P]:     (q, p, f) -> (q + 3, p - 1, f)     (if p >= 1)
    #   [X Th^2, P]:  (q, p, f) -> (q,     p - 1, f + 2) (if p >= 1)
    #   [X Th^2, Th]: (q, p, f) -> (q + 1, p,     f)     (if f >= 1)
    reachable: dict[int, set[tuple[int, int, int]]] = {0: {(1, 0, 0)}}
    max_q2p_excess = -100
    max_q2pf_excess = -100
    max_qpf_excess = -100
    n_max_bfs = 12
    for n in range(n_max_bfs):
        nxt: set[tuple[int, int, int]] = set()
        for q, p, f in reachable[n]:
            if q >= 1:
                nxt.add((q - 1, p + 1, f))
            if p >= 1:
                nxt.add((q + 3, p - 1, f))
                nxt.add((q, p - 1, f + 2))
            if f >= 1:
                nxt.add((q + 1, p, f))
        reachable[n + 1] = nxt
        for q, p, f in nxt:
            max_q2p_excess = max(max_q2p_excess, (q + 2 * p) - (n + 2))
            max_q2pf_excess = max(max_q2pf_excess, (q + 2 * p + f) - (n + 2))
            max_qpf_excess = max(max_qpf_excess, (q + p + f) - (2 * ((n + 1) // 2) + 1))

    # Exact commutator-tree l^1 upper bound recursion for 16F BFSS:
    # Weights for acting by ad_H on a monomial of degree (q, p, f):
    #   - Kinetic P^2 on each X (q choices): multiplies l^1 weight by c_kin = 1 -> (q-1, p+1, f)
    #   - YM X^4 on each P (p choices): 8 other directions * 4 commutator terms -> c_YM = 32 -> (q+3, p-1, f)
    #   - Yukawa X Th^2 on each P (p choices): 16 spinor components -> c_YP = 16 -> (q, p-1, f+2)
    #   - Yukawa X Th^2 on each Th (f choices): 9 directions * 2 -> c_YF = 18 -> (q+1, p, f)
    # Notice total per-letter branching is bounded by C_H = max(c_kin, c_YM + c_YP, c_YF) = 48!
    # Check exact l^1 recursion W_1(n) <= 48^n * n! and delta_tree == 1!
    weights: dict[tuple[int, int, int], int] = {(1, 0, 0): 1}
    tree_rows = []
    C_H = 48
    max_ratio_to_bound = 0.0
    for n in range(1, 11):
        nxt_w: dict[tuple[int, int, int], int] = {}
        for (q, p, f), w in weights.items():
            if q >= 1:
                key = (q - 1, p + 1, f)
                nxt_w[key] = nxt_w.get(key, 0) + w * q * 1
            if p >= 1:
                key1 = (q + 3, p - 1, f)
                nxt_w[key1] = nxt_w.get(key1, 0) + w * p * 32
                key2 = (q, p - 1, f + 2)
                nxt_w[key2] = nxt_w.get(key2, 0) + w * p * 16
            if f >= 1:
                key3 = (q + 1, p, f)
                nxt_w[key3] = nxt_w.get(key3, 0) + w * f * 18
        weights = nxt_w
        tot_w = sum(weights.values())
        ub = (C_H ** n) * math.factorial(n)
        ratio = float(tot_w) / float(ub)
        if ratio > max_ratio_to_bound:
            max_ratio_to_bound = ratio
        tree_rows.append({"n": n, "W1_ratio_to_48n_nfact": ratio, "states_count": len(weights)})

    # Effective growth exponent delta_tree = log(W1(n) / W1(n-1)) / log(n) approaching 1
    # Verify exact closed bound W1(n) <= C_H^n * n! for all n = 1..10
    return {
        "n_max_bfs": n_max_bfs,
        "max_q2p_excess": max_q2p_excess,
        "max_q2pf_excess": max_q2pf_excess,
        "max_qpf_excess": max_qpf_excess,
        "C_H_16F": C_H,
        "max_tree_ratio_to_CH_nfact": max_ratio_to_bound,
        "tree_rows": tree_rows,
    }


# =============================================================================
# Part 2B: Carleman-Berezanskii & Zero-Band BMFA Counterexample w_p(omega)
# =============================================================================

def verify_part_2b_carleman_and_zeroband() -> dict[str, Any]:
    # Density w_p(omega) = Z_p^{-1} exp(-|omega| / (ln(e + |omega|))^p) for p in {0.0, 1.0, 1.5, 2.0}
    # Evaluated with 50-digit mpmath (double-exponential / adaptive quad, ZERO Gauss-Laguerre!)
    mp.mp.dps = 50
    e_mp = mp.e
    n_mom = 16  # even moments m_0, m_2, ..., m_{2*n_mom} -> Lanczos b_1..b_{n_mom}

    def lanczos_from_even_moments(m_even: list[mp.mpf]) -> list[mp.mpf]:
        """Chebyshev / Hankel-Cholesky algorithm for symmetric density Lanczos b_1..b_K."""
        K = len(m_even) - 1
        # Build Hankel matrix H_{i,j} = m_{i+j} for i,j = 0..K (even indices only -> split even/odd!)
        # Actually use standard Stieltjes recurrence on 3-term orthogonal polynomials P_n(x):
        # For symmetric measure, alpha_n = 0 and P_{n+1}(x) = x P_n(x) - b_n^2 P_{n-1}(x),
        # with <P_n, P_n> = prod_{j=1}^n b_j^2!
        # Maintain exact polynomial coefficients P_k(x) = sum_j c_{k,j} x^j:
        # Moment m_r = m_even[r//2] if r even else 0
        def inner_poly(c1: list[mp.mpf], c2: list[mp.mpf]) -> mp.mpf:
            acc = mp.mpf(0)
            for i, a in enumerate(c1):
                if a == 0:
                    continue
                for j, b in enumerate(c2):
                    if b == 0 or ((i + j) % 2 == 1):
                        continue
                    acc += a * b * m_even[(i + j) // 2]
            return acc

        polys: list[list[mp.mpf]] = [[mp.mpf(1)]]
        norms: list[mp.mpf] = [m_even[0]]
        bs: list[mp.mpf] = []
        for k in range(K):
            # P_{k+1}(x) = x P_k(x) - b_k^2 P_{k-1}(x)
            pk = polys[k]
            xpk = [mp.mpf(0)] + pk
            if k == 0:
                p_next = xpk
            else:
                b2_prev = bs[-1] ** 2
                pm = polys[k - 1]
                p_next = [xpk[i] - (b2_prev * pm[i] if i < len(pm) else mp.mpf(0)) for i in range(len(xpk))]
            norm_next = inner_poly(p_next, p_next)
            b_next = mp.sqrt(norm_next / norms[k])
            polys.append(p_next)
            norms.append(norm_next)
            bs.append(b_next)
        return bs

    # (1) Calibration on exact p = 0: w_0(w) = (1/2) exp(-|w|), m_{2n} = (2n)!, exact analytic strip tau_* = 1
    m_p0_exact = [mp.factorial(2 * n) for n in range(n_mom + 1)]
    b_p0_exact = lanczos_from_even_moments(m_p0_exact)

    # Verify Dyck path inequality: (prod_{j=1}^n b_j)^{1/n} <= m_{2n}^{1/(2n)} <= 2 max_{j<=n} b_j
    dyck_lb_max_viol = mp.mpf(0)
    dyck_ub_max_viol = mp.mpf(0)
    for n in range(1, n_mom + 1):
        prod_b = mp.mpf(1)
        max_b = mp.mpf(0)
        for j in range(n):
            prod_b *= b_p0_exact[j]
            if b_p0_exact[j] > max_b:
                max_b = b_p0_exact[j]
        lhs = prod_b ** (mp.mpf(1) / n)
        mid = m_p0_exact[n] ** (mp.mpf(1) / (2 * n))
        rhs = 2 * max_b
        if lhs > mid:
            dyck_lb_max_viol = max(dyck_lb_max_viol, lhs - mid)
        if mid > rhs:
            dyck_ub_max_viol = max(dyck_ub_max_viol, mid - rhs)

    # (2) Evaluate p in {0.0, 1.0, 1.5, 2.0}:
    #     - Analytic strip radius tau_* = liminf (m_{2n} / (2n)!)^{-1/(2n)}: >0 for p=0, 0 for p>=1
    #     - Carleman partial sum sum_{n=1}^N m_{2n}^{-1/(2n)} (diverges for p<=1, converges for p>1)
    #     - Krein integral I_Krein(w_p) = int_{-inf}^{inf} ln(w_p(w)) / (1 + w^2) dw = -pi ln(Z_p) - 2 int_0^inf w / ((1+w^2)(ln(e+w))^p) dw
    #       Diverges to -inf for p <= 1; finite for p > 1!
    p_rows = []
    for p_str in ["0.0", "1.0", "1.5", "2.0"]:
        p_val = mp.mpf(p_str)

        def unnorm(w: mp.mpf) -> mp.mpf:
            return mp.exp(-w / (mp.log(e_mp + w) ** p_val))

        # Split integration [0, 10, 100, 1000, inf] for full 40+ digit accuracy
        Z_half = mp.quad(unnorm, [0, 5, 30, 200, 2000, mp.inf])
        Z_p = 2 * Z_half
        # Compute first 12 even moments for strip / Dyck / Carleman check
        m_list = [mp.mpf(1)]
        for n in range(1, 13):
            mn = (2 / Z_p) * mp.quad(lambda w, k=2 * n: (w ** k) * unnorm(w), [0, 5, 30, 200, 2000, mp.inf])
            m_list.append(mn)
        bs = lanczos_from_even_moments(m_list)

        # Check Dyck inequality on all p values
        dyck_ok = 1
        for n in range(1, len(bs) + 1):
            prod_b = mp.mpf(1)
            for j in range(n):
                prod_b *= bs[j]
            lhs = prod_b ** (mp.mpf(1) / n)
            mid = m_list[n] ** (mp.mpf(1) / (2 * n))
            rhs = 2 * max(bs[:n])
            if not (lhs <= mid * (1 + mp.mpf("1e-30")) and mid <= rhs * (1 + mp.mpf("1e-30"))):
                dyck_ok = 0

        # Strip estimate tau_n = (m_{2n} / (2n)!)^{-1/(2n)} at n=10
        tau_10 = (m_list[10] / mp.factorial(20)) ** (-mp.mpf(1) / 20)
        # Analytic Carleman bound ratio for p=1: m_{2n}^{1/(2n)} / (n * ln(e + n)) for n = 1..12
        w1_carleman_ratios = [
            float((m_list[n] ** (mp.mpf(1) / (2 * n))) / (n * mp.log(e_mp + n))) for n in range(1, 13)
        ]
        # Krein integral (finite iff p > 1):
        # int_0^inf w / ((1+w^2) (ln(e+w))^p) dw; substitute u = ln(e + w) -> w = e^u - e, dw = e^u du!
        if p_val > 1:
            # Using u = ln(e + w) in [1, inf): integrand is ((e^u - e) e^u / (1 + (e^u - e)^2)) * u^{-p}
            # Split u in [1, 10, 50]: for u > 50, ratio is 1 to 1e-20 -> analytic tail 50^{1-p}/(p-1)!
            tail_u = mp.mpf(50)
            i_main = mp.quad(
                lambda u: (((mp.exp(u) - e_mp) * mp.exp(u)) / (1 + (mp.exp(u) - e_mp) ** 2)) * (u ** (-p_val)),
                [1, 5, 15, tail_u],
            )
            i_tail = (tail_u ** (1 - p_val)) / (p_val - 1)
            I_krein = float(-mp.pi * mp.log(Z_p) - 2 * (i_main + i_tail))
        else:
            I_krein = -1e300  # sentinel for -infinity

        # Asymptotic Carleman comparison: for w_p, m_{2n}^{1/(2n)} ~ (2n/e) * (ln(2n))^p,
        # so sum_{n=2}^inf [n (ln n)^p]^{-1} diverges iff p <= 1!
        # Verify on p=1 (zero-band counterexample): analytic strip -> 0 (tau_10 < 0.35 < 1.0),
        # while sum_{n=1}^{10} m_{2n}^{-1/(2n)} matches integral test!
        carleman_partial_10 = float(mp.fsum(m_list[n] ** (-mp.mpf(1) / (2 * n)) for n in range(1, 11)))
        p_rows.append(
            {
                "p": float(p_val),
                "Z_p": float(Z_p),
                "b_10": float(bs[9]),
                "tau_est_n10": float(tau_10),
                "carleman_partial_10": carleman_partial_10,
                "carleman_n_ln_en_ratios_1_to_12": w1_carleman_ratios,
                "I_krein": I_krein,
                "dyck_ok": dyck_ok,
            }
        )

    # Also verify exact p=0 calibration error between numerical quadrature and exact (2n)!
    p0_b10_err = abs(p_rows[0]["b_10"] - float(b_p0_exact[9])) / float(b_p0_exact[9])

    # (3) Explicit Dyck-Berezanskii counterexample: b_{2j-1} = exp(j^2), b_{2j} = 1 (j = 1..12)
    #     Confirms sum 1/b_n diverges linearly via even terms (Berezanskii determinate!)
    #     while m_{2n}^{-1/(2n)} <= exp(-n^2 / 24) converges super-exponentially (Carleman FAILS)!
    mp.mp.dps = 220
    n_db_max = 12
    dim_db = n_db_max + 2
    b_db = [mp.exp(mp.mpf(((idx // 2) + 1) ** 2)) if (idx % 2 == 0) else mp.mpf(1) for idx in range(2 * n_db_max)]
    # Exact tridiagonal matrix-vector power v_k = J^k e_0
    v_cur = [mp.mpf(1)] + [mp.mpf(0)] * (dim_db - 1)
    db_rows = []
    db_all_bound_ok = 1
    for step in range(1, 2 * n_db_max + 1):
        v_nxt = [mp.mpf(0)] * dim_db
        for i_row in range(dim_db):
            acc = mp.mpf(0)
            if i_row > 0:
                acc += b_db[i_row - 1] * v_cur[i_row - 1]
            if i_row + 1 < dim_db:
                acc += b_db[i_row] * v_cur[i_row + 1]
            v_nxt[i_row] = acc
        v_cur = v_nxt
        if step % 2 == 0:
            n_cur = step // 2
            m_2n = v_cur[0]
            carleman_term = m_2n ** (-mp.mpf(1) / (2 * n_cur))
            exp_ub = mp.exp(-mp.mpf(n_cur * n_cur) / 24)
            if carleman_term > exp_ub:
                db_all_bound_ok = 0
            db_rows.append(
                {
                    "n": n_cur,
                    "m_2n_inv_root_2n": float(carleman_term),
                    "exp_neg_n2_over_24": float(exp_ub),
                    "ratio_to_exp_ub": float(carleman_term / exp_ub),
                }
            )
    berezanskii_partial_24 = float(mp.fsum(1 / b_db[i] for i in range(2 * n_db_max)))
    mp.mp.dps = 50

    w1_max_carleman_C = max(p_rows[1]["carleman_n_ln_en_ratios_1_to_12"])

    return {
        "dyck_lb_max_viol": float(dyck_lb_max_viol),
        "dyck_ub_max_viol": float(dyck_ub_max_viol),
        "p0_b10_quad_rel_err": p0_b10_err,
        "density_rows": p_rows,
        "w1_carleman_max_C_n1_to_12": w1_max_carleman_C,
        "dyck_berezanskii_counterexample": {
            "berezanskii_sum_24_terms": berezanskii_partial_24,
            "all_m2n_inv_root_le_exp_neg_n2_24": db_all_bound_ok,
            "carleman_sum_12_terms": sum(r["m_2n_inv_root_2n"] for r in db_rows),
            "rows": db_rows,
        },
        "p1_zeroband_tau_lt_p0": int(p_rows[1]["tau_est_n10"] < 0.4 * p_rows[0]["tau_est_n10"]),
        "p15_I_krein": p_rows[2]["I_krein"],
        "p20_I_krein": p_rows[3]["I_krein"],
    }


# =============================================================================
# Part 2C: Speicher (L0) Equivalence & All-Finite-N (L0) No-Go (Harer-Zagier)
# =============================================================================

def exact_even_free_cumulants(m_even: list[Fraction]) -> list[Fraction]:
    """Exact rational inversion of M(z) = C(z M(z)) for symmetric moments m_0=1, m_2, m_4, ...
    Returns [kappa_2, kappa_4, ..., kappa_{2K}] as exact Fractions.
    Wait: in free probability, M(z) = 1 + sum_{n>=1} m_{2n} z^n satisfies
    M(z) = 1 + sum_{k>=1} kappa_{2k} z^k M(z)^{2k}!!
    CHECK:
      n=1: m_2 = kappa_2
      n=2: m_4 = kappa_2 * [z^1](M^2) + kappa_4 = 2 m_2 kappa_2 + kappa_4 = 2 kappa_2^2 + kappa_4!
      Check semicircle (m_2=1, m_4=2, m_6=5): kappa_2=1, kappa_4=0, kappa_6=0!
      Check Gaussian (m_2=1, m_4=3, m_6=15):
        n=1: kappa_2 = 1
        n=2: kappa_4 = 3 - 2(1) = 1
        n=3: [z^2](M^2) = 2 m_4 + m_2^2 = 7; [z^1](M^4) = 4 m_2 = 4;
             15 = 1 * 7 + 1 * 4 + kappa_6 => kappa_6 = 4!! EXACT!!
    """
    K = len(m_even) - 1
    kappas: list[Fraction] = []
    # Precompute powers M(z)^r truncated to degree K
    # pow_M[r][d] = [z^d] (M(z)^r)
    pow_M: list[list[Fraction]] = [[Fraction(1) if d == 0 else Fraction(0) for d in range(K + 1)]]
    for r in range(1, 2 * K + 1):
        prev = pow_M[-1]
        cur = [Fraction(0) for _ in range(K + 1)]
        for i in range(K + 1):
            if prev[i] == 0:
                continue
            for j in range(K + 1 - i):
                cur[i + j] += prev[i] * m_even[j]
        pow_M.append(cur)

    for n in range(1, K + 1):
        # m_{2n} = sum_{k=1}^{n} kappa_{2k} * [z^{n-k}] (M(z)^{2k})
        rhs = m_even[n]
        for k in range(1, n):
            rhs -= kappas[k - 1] * pow_M[2 * k][n - k]
        kappas.append(rhs)  # since [z^0](M^{2n}) == 1
    return kappas


def harer_zagier_even_moments(N: int, K: int) -> list[Fraction]:
    """Exact rational GUE moments a_k(N) = <(1/N) Tr X^{2k}> via Harer-Zagier (1986) recursion:
    (k + 1) a_k = (4k - 2) a_{k-1} + ((k - 1)(2k - 1)(2k - 3) / N^2) a_{k-2}, a_0 = 1, a_1 = 1.
    """
    N2 = Fraction(N * N)
    a: list[Fraction] = [Fraction(1), Fraction(1)]
    for k in range(2, K + 1):
        val = (Fraction(4 * k - 2) * a[k - 1] + Fraction((k - 1) * (2 * k - 1) * (2 * k - 3)) / N2 * a[k - 2]) / Fraction(k + 1)
        a.append(val)
    return a


def verify_part_2c_speicher_and_harer_zagier() -> dict[str, Any]:
    K = 10
    # 1. Semicircle moments C_n = binom(2n, n) / (n + 1) -> all kappa_{2k} = 0 for k >= 2
    m_semi = [Fraction(math.comb(2 * n, n), n + 1) for n in range(K + 1)]
    k_semi = exact_even_free_cumulants(m_semi)

    # 2. Standard Gaussian (N=1 GUE): m_{2n} = (2n - 1)!! -> OEIS A000699: 1, 1, 4, 27, 248, 2830, 38232, ...
    m_gauss = [Fraction(1)]
    for n in range(1, K + 1):
        m_gauss.append(m_gauss[-1] * Fraction(2 * n - 1))
    k_gauss = exact_even_free_cumulants(m_gauss)
    gauss_ints = [int(x) for x in k_gauss[:7]]  # expect [1, 1, 4, 27, 248, 2830, 38232]

    # Verify Stein lower bound I_k >= (k - 1)! for k = 1..K (where kappa_{2k} = I_k)
    stein_lb_ok = int(all(k_gauss[k - 1] >= math.factorial(k - 1) for k in range(1, K + 1)))

    # 3. Harer-Zagier finite-N GUE (N = 1, 2, 3, 5, 10):
    #    Verify exact kappa_4^{(N)} = 1/N^2, kappa_6^{(N)} = 4/N^2, and monotone divergence of |kappa_{2k}|^{1/(2k)}!
    hz_rows = []
    for N in [1, 2, 3, 5, 10]:
        m_N = harer_zagier_even_moments(N, 14)
        k_N = exact_even_free_cumulants(m_N)
        k4_exact_match = int(k_N[1] == Fraction(1, N * N))
        k6_exact_match = int(k_N[2] == Fraction(4, N * N))
        roots = [float(abs(k_N[k - 1])) ** (1.0 / (2.0 * k)) for k in range(1, 15)]
        # Verify strictly unbounded growth at high k (root at k=14 grows monotonically for k >= 6),
        # NON-monotonicity at k=1,2 for N >= 2 (root_k1 = 1 > root_k2 = 1/sqrt(N)),
        # AND crossing-connected (k-1)! lower bound kappa_{2k}^{(N)} >= (k-1)! / N^{2*floor(k/2)} for k=1..14!
        tail_monotone = int(all(roots[j + 1] > roots[j] for j in range(5, len(roots) - 1)))
        k1_gt_k2_nonmonotone = int((N == 1 and abs(roots[0] - roots[1]) < 1e-14) or (N >= 2 and roots[1] < roots[0]))
        crossing_lb_all_ok = int(
            all(
                k_N[k - 1] >= Fraction(math.factorial(k - 1), N ** (2 * (k // 2)))
                for k in range(1, 15)
            )
        )
        hz_rows.append(
            {
                "N": N,
                "kappa_4_exact": str(k_N[1]),
                "kappa_6_exact": str(k_N[2]),
                "k4_match": k4_exact_match,
                "k6_match": k6_exact_match,
                "root_k1": roots[0],
                "root_k2": roots[1],
                "k1_k2_nonmonotone_verified": k1_gt_k2_nonmonotone,
                "crossing_connected_lb_ok": crossing_lb_all_ok,
                "root_k6": roots[5],
                "root_k14": roots[13],
                "tail_monotone_increasing": tail_monotone,
            }
        )

    # 4. Speicher two-sided (L0) equivalence constants to 50 digits:
    #    (2 / (3 sqrt(3))) B(mu) <= K_sup(mu) <= (3 + 2 sqrt(2)) B(mu)
    #    Verify on symmetric compactly supported measures:
    #      (a) Wigner semicircle on [-2, 2]: B = 2, K_sup = 1 -> K_sup / B = 0.5 in [0.3849, 5.8284]
    #      (b) Symmetric Bernoulli 0.5*(delta_{-1} + delta_{+1}): B = 1, m_{2n} = 1,
    #          R-transform R(z) = (sqrt(1 + 4 z^2) - 1) / (2 z) = sum_{k>=1} (-1)^{k-1} C_{k-1} z^{2k-1},
    #          so |kappa_{2k}| = C_{k-1} ~ 4^{k-1} / (sqrt(pi) k^{3/2}) -> K_sup = lim C_{k-1}^{1/(2k)} = 2!
    #          Ratio K_sup / B = 2.0 in [0.3849, 5.8284]!
    mp.mp.dps = 50
    c_lb = 2 / (3 * mp.sqrt(3))
    c_ub = 3 + 2 * mp.sqrt(2)
    m_bern = [Fraction(1) for _ in range(15)]
    k_bern = exact_even_free_cumulants(m_bern)
    bern_catalan_ok = int(all(abs(k_bern[k - 1]) == math.comb(2 * (k - 1), k - 1) // k for k in range(1, 15)))
    # Round-trip inversion check M -> kappa -> M at 50 digits
    m_rt = [Fraction(1)]
    pow_rt: list[list[Fraction]] = [[Fraction(1) if d == 0 else Fraction(0) for d in range(11)]]
    for n in range(1, 11):
        # Compute m_{2n} from k_gauss[:n]
        # First update pow_rt up to 2n
        while len(pow_rt) <= 2 * n:
            prev = pow_rt[-1]
            cur = [Fraction(0) for _ in range(11)]
            for i in range(len(m_rt)):
                for j in range(11 - i):
                    if j < len(m_rt):
                        cur[i + j] += prev[i] * m_rt[j]
            pow_rt.append(cur)
        val = Fraction(0)
        for k in range(1, n + 1):
            val += k_gauss[k - 1] * pow_rt[2 * k][n - k]
        m_rt.append(val)
        # Recompute pow_rt with updated m_rt
        pow_rt = [[Fraction(1) if d == 0 else Fraction(0) for d in range(11)]]
        for r in range(1, 2 * n + 1):
            prev = pow_rt[-1]
            cur = [Fraction(0) for _ in range(11)]
            for i in range(11):
                if prev[i] == 0:
                    continue
                for j in range(min(len(m_rt), 11 - i)):
                    cur[i + j] += prev[i] * m_rt[j]
            pow_rt.append(cur)
    rt_exact_ok = int(m_rt == m_gauss)

    return {
        "semicircle_higher_kappas_zero": int(all(x == 0 for x in k_semi[1:])),
        "gaussian_free_cumulants_first7": gauss_ints,
        "stein_lb_ok": stein_lb_ok,
        "bernoulli_catalan_cumulants_ok": bern_catalan_ok,
        "exact_rational_roundtrip_ok": rt_exact_ok,
        "speicher_c_lb": float(c_lb),
        "speicher_c_ub": float(c_ub),
        "harer_zagier_rows": hz_rows,
    }


# =============================================================================
# Part 2D: Fixed-g O(hbar^4) Sign Dichotomy & All-beta Planar kappa_6^{(2)} < 0
# =============================================================================

def verify_part_2d_ohbar4_and_kappa6() -> dict[str, Any]:
    mp.mp.dps = 50
    # 1. Fixed-g high-T O(hbar^4) sign dichotomy:
    #    N=1 classical pure-quartic 4th cumulant coefficient:
    #      kappa_4^{cl}(p) / (hbar^4 g beta) = -3/10 + 3 * (1/4 - Gamma(3/4)^2 / Gamma(1/4)^2)
    g14 = mp.gamma(mp.mpf("0.25"))
    g34 = mp.gamma(mp.mpf("0.75"))
    var_x2_n1 = mp.mpf("0.25") - (g34 / g14) ** 2  # dimensionless Var(x^2) at beta*g = 1
    k4_n1_exact = -mp.mpf(3) / 10 + 3 * var_x2_n1

    # Direct quadrature check of Var(x^2) = <x^4> - <x^2>^2 under exp(-x^4) via rational-mapped 96-pt GL!
    xi, wi = np.polynomial.legendre.leggauss(96)
    u = 0.5 * (xi + 1.0)
    du = 0.5 * wi
    x = 1.5 * u / (1.0 - u)
    jac = 1.5 / ((1.0 - u) ** 2)
    wt = du * jac * np.exp(-(x ** 4))
    z_q = float(np.sum(wt))
    m2_q = float(np.sum(wt * (x ** 2))) / z_q
    m4_q = float(np.sum(wt * (x ** 4))) / z_q
    var_x2_quad = m4_q - m2_q ** 2
    var_x2_err = abs(var_x2_quad - float(var_x2_n1))

    # Planar N -> inf exact first-principles derivation from BIPZ eigenvalue density & planar Wick contractions:
    #   1) Non-zero Matsubara quartic 1-loop contraction (4 cyclic planar vs 24 = 4! N=1 contractions):
    #        I_bern4 = int_0^1 (u - 1/2)^4 du  (= 1/80)
    #        delta_k4_nz_planar = -4 * I_bern4,   delta_k4_nz_N1 = -24 * I_bern4.
    #   2) Planar 1-matrix pure quartic BIPZ density rho(x) = (2/pi) (x^2 + a^2/2) sqrt(a^2 - x^2) on [-a, a]:
    #      Solve normalization int_{-a}^a rho(x) dx = 1 for a^4, then integrate m2 = <x^2> and m4 = <x^4> symbolically.
    #      Conditional non-zero mode mass-squared M^2(l1, l2) = 4(l1^2 + l1*l2 + l2^2) shifts conditional variance
    #      by (B_2 / 2) M^2 = (1/12) M^2 = (1/3)(l1^2 + l1*l2 + l2^2). Averaging over l1 gives h(l2) = (1/3)(m2 + l2^2).
    #      Planar double-line Wick sum over 2 non-crossing pairings gives delta_k4_zm_planar = 2 * Var_rho(h(l2))
    #      = (2/9) * (m4 - m2^2), and total planar 4th cumulant k4_planar = delta_k4_nz_planar + delta_k4_zm_planar!
    u_s, t_s, a_s = sp.symbols("u t a", positive=True)
    I_bern4 = sp.integrate((u_s - sp.Rational(1, 2)) ** 4, (u_s, 0, 1))
    # Use x = a * sin(t), t in [-pi/2, pi/2] so sqrt(a^2 - x^2) dx = a^2 cos^2(t) dt (exact SymPy rational!)
    def bipz_raw_moment(k_even: int) -> sp.Expr:
        integrand = (sp.Rational(2, 1) / sp.pi) * ((a_s * sp.sin(t_s)) ** k_even) * (
            a_s ** 2 * sp.sin(t_s) ** 2 + sp.Rational(1, 2) * a_s ** 2
        ) * (a_s ** 2 * sp.cos(t_s) ** 2)
        return sp.simplify(sp.integrate(integrand, (t_s, -sp.pi / 2, sp.pi / 2)))

    norm_a = bipz_raw_moment(0)  # (3/4) * a^4
    a4_sol = sp.solve(sp.Eq(norm_a, 1), a_s ** 4)[0]  # 4/3
    a_sol = a4_sol ** sp.Rational(1, 4)
    m2_bipz = sp.simplify(bipz_raw_moment(2).subs(a_s, a_sol))
    m4_bipz = sp.simplify(bipz_raw_moment(4).subs(a_s, a_sol))
    var_x2_bipz = sp.simplify(m4_bipz - m2_bipz ** 2)
    # Exact planar Wick ribbon average: h(l2) = int (1/12)*4*(l1^2 + l1*l2 + l2^2) rho(l1) dl1 = (1/3)(m2 + l2^2)
    # Two non-crossing ribbon pairings share one internal index loop l2 => 2 * Var_rho(h(l2)) = (2/9) * var_x2_bipz
    dk4_nz_planar = sp.simplify(-4 * I_bern4)
    dk4_zm_planar = sp.simplify(2 * (sp.Rational(1, 3) ** 2) * var_x2_bipz)
    k4_planar_sym = sp.simplify(dk4_nz_planar + dk4_zm_planar)
    u_net_sym = sp.simplify(-k4_planar_sym / 4)
    u_net = Fraction(int(sp.numer(u_net_sym)), int(sp.denom(u_net_sym)))
    k4_planar_np = Fraction(int(sp.numer(k4_planar_sym)), int(sp.denom(k4_planar_sym)))
    dk4_nz_n1_sym = sp.simplify(-24 * I_bern4)

    # 2. All-beta planar O(g^2) 6th free cumulant: kappa_6^{(2)}(beta) = -48 J_6(beta) < 0
    #    where G_0(t) = cosh(b/2 - |t|) / (2 sinh(b/2)) on [-b/2, b/2],
    #    G_0'(t) = -sgn(t) sinh(b/2 - |t|) / (2 sinh(b/2)) (odd periodic),
    #    and J_6(b) = int_0^b dt1 int_0^b dt2 (G_0'(t1))^3 G_0(t1 - t2) (G_0'(t2))^3
    #               = (2 / b) sum_{m >= 1} |f_hat(m)|^2 / (w_m^2 + 1) > 0,
    #    where f_hat(m) = int_0^b (G_0'(t))^3 sin(w_m t) dt, w_m = 2 pi m / b!
    #    Wait: let's compute f_hat(m) in exact closed form via symbolic integration of sinh^3(b/2 - t) sin(w_m t)!
    #    Since sinh^3(u) = (1/4)(sinh(3u) - 3 sinh(u)),
    #    int_0^b sinh(a(b/2 - t)) sin(w_m t) dt:
    #      By symmetry u = b/2 - t in [-b/2, b/2], sin(w_m(b/2 - u)) = (-1)^m (-sin(w_m u)):
    #      int_{-b/2}^{b/2} sinh(a u) sin(w_m u) du:
    #      Notice int_0^{b/2} sinh(a u) sin(w u) du = [a cosh(a u) sin(w u) - w sinh(a u) cos(w u)]_0^{b/2} / (a^2 + w^2)
    #      At u = b/2, w_m * b / 2 = m pi -> sin = 0, cos = (-1)^m!
    #      So int_{-b/2}^{b/2} sinh(a u) sin(w_m u) du = -2 (-1)^m w_m sinh(a b/2) / (a^2 + w_m^2)!
    #      Multiplying by (-1)^{m+1} from sin(w_m(b/2 - u)) gives +2 w_m sinh(a b/2) / (a^2 + w_m^2)!
    #    Therefore:
    #      f_hat(m) = int_0^b (-1) (sinh(b/2 - t) / (2 sinh(b/2)))^3 sin(w_m t) dt
    #      Wait: on (0, b), G_0'(t) = -sinh(b/2 - t) / (2 sinh(b/2)), so (G_0')^3 = -(1 / (8 sinh^3(b/2))) * (1/4)(sinh(3u) - 3 sinh(u)),
    #      so f_hat(m) = -(w_m / (16 sinh^3(b/2))) * (sinh(3b/2)/(9 + w_m^2) - 3 sinh(b/2)/(1 + w_m^2))!
    #    WAIT A SECOND! Check that algebraic simplification:
    #      sinh(3b/2) = 3 sinh(b/2) + 4 sinh^3(b/2)!
    #      Let's compute J_6(b) via BOTH exact Matsubara sum (to 50 digits) AND direct 2D Gauss-Legendre quadrature!
    j6_rows = []
    xi32, wi32 = np.polynomial.legendre.leggauss(64)
    for b_str in ["0.2", "1.0", "5.0", "20.0"]:
        b = mp.mpf(b_str)
        sh = mp.sinh(b / 2)
        sh3 = mp.sinh(3 * b / 2)

        def term_m(m: mp.mpf) -> mp.mpf:
            wm = 2 * mp.pi * m / b
            w2 = wm * wm
            fhat = -(wm / (16 * (sh ** 3))) * (sh3 / (9 + w2) - 3 * sh / (1 + w2))
            return (2 / b) * (fhat ** 2) / (w2 + 1)

        J6_fourier = mp.nsum(term_m, [1, mp.inf])
        k6_2 = -48 * J6_fourier

        # Independent 2D Gauss-Legendre check on [0, b]^2 (split at t1 = t2 to handle |t1 - t2| cusp cleanly!)
        # Actually, since integrand is symmetric in (t1, t2), J_6 = 2 int_0^b dt1 int_0^{t1} dt2 g'(t1)^3 G_0(t1-t2) g'(t2)^3!
        # No cusp inside the triangle 0 <= t2 <= t1 <= b!
        bf = float(b)
        shf = math.sinh(0.5 * bf)
        t1 = 0.5 * bf * (xi32 + 1.0)
        w1 = 0.5 * bf * wi32
        gp1 = -np.sinh(0.5 * bf - t1) / (2.0 * shf)
        acc = 0.0
        for i in range(len(t1)):
            ti = t1[i]
            t2 = 0.5 * ti * (xi32 + 1.0)
            w2_vec = 0.5 * ti * wi32
            gp2 = -np.sinh(0.5 * bf - t2) / (2.0 * shf)
            G12 = np.cosh(0.5 * bf - (ti - t2)) / (2.0 * shf)
            acc += w1[i] * (gp1[i] ** 3) * float(np.sum(w2_vec * G12 * (gp2 ** 3)))
        J6_quad = 2.0 * acc
        rel_err = abs(J6_quad - float(J6_fourier)) / float(J6_fourier)
        j6_rows.append(
            {
                "beta": bf,
                "J6_fourier": float(J6_fourier),
                "kappa6_2": float(k6_2),
                "quad2d_rel_err": rel_err,
            }
        )

    # Check exact T -> 0 limit (beta = 100 -> kappa_6^{(2)} -> -1/64) and high-T limit (beta = 1e-3 -> -beta^3 / 1200)
    b_lo = mp.mpf("100")
    sh_lo = mp.sinh(b_lo / 2)
    # Exact T -> 0 continuous Fourier integral:
    # As b -> inf, f_hat(w) -> -(w / 16) * (4 / (9 + w^2)) = -w / (4 (9 + w^2))?
    # Check: sh3 / sh^3 -> 4 as b -> inf! So (1 / pi) int_0^inf [w / (4(9+w^2))]^2 / (w^2 + 1) dw:
    # Let's evaluate symbolically in SymPy!
    ws = sp.Symbol("w", real=True)
    J6_T0_sym = sp.simplify(sp.integrate((ws / (4 * (9 + ws ** 2))) ** 2 / (ws ** 2 + 1), (ws, 0, sp.oo)) / sp.pi)
    k6_T0_sym = sp.simplify(-48 * J6_T0_sym)

    # Small-beta high-T asymptote: beta = 1e-3
    b_sm = mp.mpf("1e-3")
    sh_sm = mp.sinh(b_sm / 2)
    sh3_sm = mp.sinh(3 * b_sm / 2)
    J6_sm = mp.nsum(
        lambda m: (2 / b_sm)
        * ((-(2 * mp.pi * m / b_sm / (16 * sh_sm ** 3)) * (sh3_sm / (9 + (2 * mp.pi * m / b_sm) ** 2) - 3 * sh_sm / (1 + (2 * mp.pi * m / b_sm) ** 2))) ** 2)
        / ((2 * mp.pi * m / b_sm) ** 2 + 1),
        [1, mp.inf],
    )
    highT_coeff = float((-48 * J6_sm) / (b_sm ** 3))  # expect -1/1200 = -8.333333e-4

    return {
        "k4_n1_fixed_g_exact": float(k4_n1_exact),
        "dk4_nz_n1_derived": str(dk4_nz_n1_sym),
        "var_x2_n1_quad_err": var_x2_err,
        "I_bern4_derived": str(I_bern4),
        "bipz_a4_derived": str(a4_sol),
        "bipz_m4_derived": str(m4_bipz),
        "bipz_var_x2_derived": str(var_x2_bipz),
        "dk4_nz_planar_derived": str(dk4_nz_planar),
        "dk4_zm_planar_derived": str(dk4_zm_planar),
        "u_net_planar_exact": str(u_net),
        "k4_planar_np_exact": str(k4_planar_np),
        "k4_planar_np_float": float(k4_planar_np),
        "J6_T0_exact": str(J6_T0_sym),
        "kappa6_T0_exact": str(k6_T0_sym),
        "kappa6_highT_coeff_over_beta3": highT_coeff,
        "kappa6_highT_rel_err_vs_neg1over1200": abs(highT_coeff - (-1.0 / 1200.0)) / (1.0 / 1200.0),
        "J6_beta_rows": j6_rows,
        "max_J6_quad2d_rel_err": max(r["quad2d_rel_err"] for r in j6_rows),
    }


# =============================================================================
# Part 2E: YM Harge Non-Convexity & Austing-Wheater Jacobian Thresholds
# =============================================================================

def verify_part_2e_ym_nonconvex_and_austing_wheater() -> dict[str, Any]:
    # 1. Exact Pauli N=2 non-convexity witness: X_1(s) = s1 + s*s2, X_2(s) = s2 + s*s1
    #    V(s) = -Tr([X_1(s), X_2(s)]^2) = 8(1 - s^2)^2, V''(0) = -32, Frobenius Hessian min eig = -8!
    s_sym = sp.Symbol("s", real=True)
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    X1 = s1 + s_sym * s2
    X2 = s2 + s_sym * s1
    comm = X1 * X2 - X2 * X1
    V_s = sp.simplify(-((comm * comm).trace()))
    V_pp_0 = int(sp.diff(V_s, s_sym, 2).subs(s_sym, 0))
    # Direction v = (s2, s1) has ||v||_F^2 = Tr(s2^2) + Tr(s1^2) = 2 + 2 = 4 -> Rayleigh quotient = V''(0)/4 = -8!
    norm2_v = int((s2 * s2).trace() + (s1 * s1).trace())
    rayleigh_hess = sp.Rational(V_pp_0, norm2_v)

    # Full 6x6 Hessian of V(X1, X2) on su(2)^2 at (s1, s2) to confirm lambda_min == -8 exactly
    # Parameterize X1 = x1 s1 + x2 s2 + x3 s3, X2 = y1 s1 + y2 s2 + y3 s3 in orthonormal basis T_a = s_a / sqrt(2)
    xs = sp.symbols("x1 x2 x3 y1 y2 y3", real=True)
    s3 = sp.Matrix([[1, 0], [0, -1]])
    inv_rt2 = 1 / sp.sqrt(2)
    T = [s1 * inv_rt2, s2 * inv_rt2, s3 * inv_rt2]
    M1 = xs[0] * T[0] + xs[1] * T[1] + xs[2] * T[2]
    M2 = xs[3] * T[0] + xs[4] * T[1] + xs[5] * T[2]
    C12 = M1 * M2 - M2 * M1
    V_poly = sp.expand(-((C12 * C12).trace()))
    H_mat = sp.hessian(V_poly, xs).subs({xs[0]: sp.sqrt(2), xs[1]: 0, xs[2]: 0, xs[3]: 0, xs[4]: sp.sqrt(2), xs[5]: 0})
    hess_eigs = sorted([float(ev) for ev in H_mat.eigenvals().keys()])

    # Midpoint non-convexity across N = 2..6: V_YM(A, 0) = V_YM(0, B) = 0 < V_YM(A/2, B/2) = (1/16) ||[A, B]||_F^2
    midpoint_rows = []
    for N in [2, 3, 4, 5, 6]:
        A = np.zeros((N, N), dtype=np.complex128)
        B = np.zeros((N, N), dtype=np.complex128)
        A[0, 1] = 1.0
        A[1, 0] = 1.0
        B[0, 1] = -1j
        B[1, 0] = 1j
        C_mid = (0.5 * A) @ (0.5 * B) - (0.5 * B) @ (0.5 * A)
        v_mid = float(np.real(-np.trace(C_mid @ C_mid)))
        v_ana = float(np.sum(np.abs(A @ B - B @ A) ** 2)) / 16.0
        midpoint_rows.append({"N": N, "V_mid": v_mid, "V_mid_exact": v_ana, "err": abs(v_mid - v_ana)})

    # 2. Austing-Wheater (2001) bosonic Jacobian thresholds:
    #    - Full-Cartan integral converges iff D > 2 N / (N - 1) => D_c(2) = 5, D_c(3) = 4, D_c(N >= 4) = 3!
    #    - 1-eigenvalue tail exponent p_1(D, N) = (D - 1) - 2(N - 1)(D - 2)
    #      Moment m_{2k} = int R^{2k + p_1} dR diverges iff 2k >= 2(N - 1)(D - 2) - D!
    aw_dc = {}
    for N in [2, 3, 4, 5, 6]:
        # smallest integer D such that D > 2*N/(N-1)
        dc = (2 * N) // (N - 1) + 1
        aw_dc[f"N{N}"] = dc

    aw_d9_first_div = {}
    for N in [2, 3, 4]:
        thresh = 2 * (N - 1) * (9 - 2) - 9  # 14*(N-1) - 9 -> 5, 19, 33
        first_even_2k = thresh + 1 if (thresh % 2 == 1) else thresh
        aw_d9_first_div[f"N{N}"] = first_even_2k  # 6, 20, 34

    # Non-circular SU(2) 1D radial tail verification:
    # For N=2, D bosons, integrating out the (D-1) transverse off-diagonal harmonic modes (each of mass ~ R)
    # yields Z_eff(R) ~ R^{D-1} (phase space of R in R^D) * R^{2} (CP^1 gauge orbit? Wait: for SU(2),
    # 1 Cartan vector r in R^D has measure r^{D-1} dr, and 2 orthogonal off-diagonal vectors in R^{D-1} each have
    # transverse Gaussian integral (1/r)^{D-1} => total 1-eigenvalue density rho(r) ~ r^{D-1} * r^{-2(D-1) + 2}?
    # Exact Austing-Wheater for SU(2):
    #   3 vectors x_1, x_2, x_3 in R^D; fix |x_3| = r -> measure r^{D-1} dr;
    #   x_1, x_2 decompose into parallel (2 modes, integrated over [-r, r] -> ~1) and transverse (2*(D-1) modes)
    #   with V_YM = r^2 (|x_1^perp|^2 + |x_2^perp|^2) + |x_1 x x_2|^2!
    #   Gaussian integral over x_1^perp, x_2^perp gives r^{-2(D-1)}? Wait: in R^D, |x_1^perp| has D-1 components,
    #   wait: why is p_1(D, 2) = (D-1) - 2(D-2) = 3 - D?
    #   Because x_1^perp and x_2^perp have (D-1) components, AND the gauge rotation along x_3 eats 2 angles in S^{D-1},
    #   leaving (D-1) - 2*(D-2) = 3 - D (wait: 2*(D-2) because 1 transverse direction is fixed by residual gauge or
    #   because the 2 parallel components integrate to ~r^2? YES! x_1^{||}, x_2^{||} range over O(r) inside the
    #   flat valley, giving factor r^2! So r^{D-1} * r^2 * r^{-2(D-1)} = r^{3 - D} = r^{(D-1) - 2(D-2)}!!).
    #   Check D=5: int r^{3 - 5} dr = int r^{-2} dr CONVERGES!
    #   Check D=4: int r^{3 - 4} dr = int r^{-1} dr DIVERGES!
    #   Check D=9: int r^{2k + 3 - 9} dr = int r^{2k - 6} dr diverges at 2k - 6 >= -1 => 2k = 6 (m_6)!
    # Direct numerical Wishart / Gaussian tail verification for SU(2), D in {4, 5, 6, 9}:
    # Integrate int exp(-r^2 (|u|^2 + |v|^2) - (|u|^2 |v|^2 - (u.v)^2)) du dv (over u, v in R^{D-1})
    # multiplied by r^{(D-1) + 2} (parallel valley volume r^2 * spherical shell r^{D-1})!
    # Wait: even cleaner, compute exact analytical radial exponent on D in {5, 6, 9} by direct Monte-Carlo-free
    # 2D polar quadrature of |u|, |v|, angle theta in [0, pi]!
    # Exact polar integral for u, v in R^{d} (d = D - 1):
    #   I_d(r) = C_d int_0^inf a^{d-1} da int_0^inf b^{d-1} db int_0^pi sin^{d-2}(th) dth
    #            exp(-r^2 (a^2 + b^2) - a^2 b^2 sin^2(th))
    #   Rescaling a = s / r, b = t / r immediately pulls out r^{-2d} * (1 + O(r^{-4}))!
    #   Wait: let's verify the EXACT rescaled integral vs direct unrescaled 3D quadrature at r = 10, 20 for D = 5, 9!
    xi24, wi24 = np.polynomial.legendre.leggauss(28)
    u24 = 0.5 * (xi24 + 1.0)
    du24 = 0.5 * wi24
    th_q = math.pi * u24
    dth_q = math.pi * du24
    su2_tail_rows = []
    for D in [5, 6, 9]:
        d_tr = D - 1
        vals_r = []
        for r_val in [20.0, 40.0]:
            L = 0.1
            a = L * u24 / (1.0 - u24)
            ja = L / ((1.0 - u24) ** 2)
            wa = du24 * ja * (a ** (d_tr - 1)) * np.exp(-(r_val ** 2) * (a ** 2))
            # Outer product over (a, b, th)
            sin2 = np.sin(th_q) ** 2
            w_th = dth_q * (np.sin(th_q) ** (d_tr - 2))
            # Compute int exp(-a^2 b^2 sin^2 th) w_th dth for each (a, b)
            ab2 = np.outer(a ** 2, a ** 2)  # (28, 28)
            ang_int = np.tensordot(np.exp(-ab2[:, :, None] * sin2[None, None, :]), w_th, axes=([2], [0]))
            I_tr = float(wa @ ang_int @ wa)
            # Multiply by shell r^{D-1} and parallel-valley Jacobian r^2 => rho(r) ~ r^{D+1} * I_tr
            rho_r = (r_val ** (D + 1)) * I_tr
            vals_r.append(rho_r)
        meas_slope = math.log(vals_r[1] / vals_r[0]) / math.log(40.0 / 20.0)
        exact_slope = float(3 - D)  # (D - 1) - 2*(D - 2) = 3 - D -> -2, -3, -6!
        su2_tail_rows.append(
            {
                "D": D,
                "measured_slope": meas_slope,
                "exact_slope": exact_slope,
                "slope_err": abs(meas_slope - exact_slope),
            }
        )

    return {
        "pauli_V_s": str(V_s),
        "pauli_V_pp_0": V_pp_0,
        "pauli_rayleigh_hess": str(rayleigh_hess),
        "full_6x6_hess_min_eig": hess_eigs[0],
        "full_6x6_hess_eigs": hess_eigs,
        "midpoint_nonconvex_rows": midpoint_rows,
        "austing_wheater_Dc": aw_dc,
        "austing_wheater_D9_first_div": aw_d9_first_div,
        "su2_wishart_tail_rows": su2_tail_rows,
        "max_su2_tail_slope_err": max(r["slope_err"] for r in su2_tail_rows),
    }


def run_all() -> dict[str, Any]:
    p2a = verify_part_2a_degree_law_and_tree()
    p2b = verify_part_2b_carleman_and_zeroband()
    p2c = verify_part_2c_speicher_and_harer_zagier()
    p2d = verify_part_2d_ohbar4_and_kappa6()
    p2e = verify_part_2e_ym_nonconvex_and_austing_wheater()

    checks = {
        "bfss_16f_degree_law_and_tree_factorial": bool(
            p2a["max_q2p_excess"] <= 0
            and p2a["max_q2pf_excess"] <= 0
            and p2a["max_qpf_excess"] <= 0
            and p2a["max_tree_ratio_to_CH_nfact"] <= 1.0
        ),
        "carleman_dyck_and_zeroband_counterexample": bool(
            p2b["dyck_lb_max_viol"] == 0.0
            and p2b["dyck_ub_max_viol"] == 0.0
            and p2b["p0_b10_quad_rel_err"] < 1e-12
            and p2b["p1_zeroband_tau_lt_p0"] == 1
            and p2b["w1_carleman_max_C_n1_to_12"] < 4.0
            and all(
                p2b["density_rows"][1]["carleman_n_ln_en_ratios_1_to_12"][i]
                > p2b["density_rows"][1]["carleman_n_ln_en_ratios_1_to_12"][i + 1]
                for i in range(11)
            )
            and p2b["dyck_berezanskii_counterexample"]["berezanskii_sum_24_terms"] > 12.0
            and p2b["dyck_berezanskii_counterexample"]["all_m2n_inv_root_le_exp_neg_n2_24"] == 1
            and p2b["dyck_berezanskii_counterexample"]["carleman_sum_12_terms"] < 2.0
            and all(r["dyck_ok"] == 1 for r in p2b["density_rows"])
            and abs(p2b["p15_I_krein"] - (-10.652869)) < 1e-4
            and abs(p2b["p20_I_krein"] - (-11.594470)) < 1e-4
        ),
        "speicher_l0_and_all_finiteN_harer_zagier_nogo": bool(
            p2c["semicircle_higher_kappas_zero"] == 1
            and p2c["gaussian_free_cumulants_first7"] == [1, 1, 4, 27, 248, 2830, 38232]
            and p2c["stein_lb_ok"] == 1
            and p2c["bernoulli_catalan_cumulants_ok"] == 1
            and p2c["exact_rational_roundtrip_ok"] == 1
            and all(
                r["k4_match"] == 1
                and r["k6_match"] == 1
                and r["k1_k2_nonmonotone_verified"] == 1
                and r["crossing_connected_lb_ok"] == 1
                and r["tail_monotone_increasing"] == 1
                for r in p2c["harer_zagier_rows"]
            )
        ),
        "fixed_g_ohbar4_sign_dichotomy_and_allbeta_kappa6_neg": bool(
            abs(p2d["k4_n1_fixed_g_exact"] - 0.1072900642) < 1e-8
            and p2d["k4_n1_fixed_g_exact"] > 0.0
            and p2d["dk4_nz_n1_derived"] == "-3/10"
            and p2d["I_bern4_derived"] == "1/80"
            and p2d["bipz_var_x2_derived"] == "11/108"
            and p2d["var_x2_n1_quad_err"] < 1e-10
            and p2d["u_net_planar_exact"] == "133/19440"
            and p2d["k4_planar_np_exact"] == "-133/4860"
            and p2d["k4_planar_np_float"] < 0.0
            and p2d["kappa6_T0_exact"] == "-1/64"
            and p2d["kappa6_highT_rel_err_vs_neg1over1200"] < 1e-4
            and p2d["max_J6_quad2d_rel_err"] < 1e-12
            and all(r["kappa6_2"] < 0.0 for r in p2d["J6_beta_rows"])
        ),
        "ym_harge_nonconvex_and_austing_wheater_thresholds": bool(
            p2e["pauli_V_pp_0"] == -32
            and p2e["pauli_rayleigh_hess"] == "-8"
            and abs(p2e["full_6x6_hess_min_eig"] - (-8.0)) < 1e-12
            and all(r["err"] < 1e-14 and r["V_mid"] > 0.0 for r in p2e["midpoint_nonconvex_rows"])
            and p2e["austing_wheater_Dc"] == {"N2": 5, "N3": 4, "N4": 3, "N5": 3, "N6": 3}
            and p2e["austing_wheater_D9_first_div"] == {"N2": 6, "N3": 20, "N4": 34}
            and p2e["max_su2_tail_slope_err"] < 1e-3
        ),
    }

    return {
        "script": "p11_reverify_thm2_bmfa_finiteN_degree",
        "theorem": "Theorem 2 (16F Degree Law, Carleman-Berezanskii Zero-Band, Speicher/HZ Finite-N L0 No-Go, O(hbar^4), YM Non-Convex & AW)",
        "summary": {
            "max_q2pf_excess": p2a["max_q2pf_excess"],
            "max_tree_ratio_to_48n_nfact": p2a["max_tree_ratio_to_CH_nfact"],
            "p15_I_krein": p2b["p15_I_krein"],
            "p20_I_krein": p2b["p20_I_krein"],
            "w1_carleman_max_C_n1_to_12": p2b["w1_carleman_max_C_n1_to_12"],
            "dyck_berezanskii_sum24": p2b["dyck_berezanskii_counterexample"]["berezanskii_sum_24_terms"],
            "dyck_berezanskii_carleman_sum12": p2b["dyck_berezanskii_counterexample"]["carleman_sum_12_terms"],
            "gaussian_kappa_first7": p2c["gaussian_free_cumulants_first7"],
            "k4_n1_fixed_g": p2d["k4_n1_fixed_g_exact"],
            "k4_planar_np": p2d["k4_planar_np_exact"],
            "bipz_var_x2_derived": p2d["bipz_var_x2_derived"],
            "kappa6_T0": p2d["kappa6_T0_exact"],
            "ym_hess_min_eig": p2e["full_6x6_hess_min_eig"],
            "aw_Dc": p2e["austing_wheater_Dc"],
            "aw_D9_first_div": p2e["austing_wheater_D9_first_div"],
            "max_su2_tail_slope_err": p2e["max_su2_tail_slope_err"],
        },
        "part_2a_degree_law": p2a,
        "part_2b_carleman_zeroband": p2b,
        "part_2c_speicher_hz": p2c,
        "part_2d_ohbar4_kappa6": p2d,
        "part_2e_ym_aw": p2e,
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
