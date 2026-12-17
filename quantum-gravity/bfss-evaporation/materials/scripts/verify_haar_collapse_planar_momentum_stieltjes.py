#!/usr/bin/env python3
"""
verify_haar_collapse_planar_momentum_stieltjes.py

Independent deterministic verification of:
  1. Super-exponential SU(N) Haar collapse no-go: exact rational Weyl/Fourier values
     c_2, c_3, c_4, 2D periodic quadrature cross-check of c_3 (< 1e-15), unconditional
     all-N bound c_N <= (1/N!)(4*8^8/9^9)^(N(N-1)/2) (gamma_lb = 0.87659725), and
     deterministic Newton Coulomb-gas saddle (M = 40, 80, 160, 240 + Richardson)
     yielding gamma_* = 1.48805(1) vs O(1) 10-loop EFT phase scaling.
  2. Uniform-in-holonomy Gaussian planar momentum boundedness across confined (u_1 = 0),
     critical (u_1 = 0.5), GWW deconfined (u_1 = 0.75, 0.90, 0.99), and delta-deconfined
     (u_1 = 1) holonomies (free Omega = 0.01 and self-consistent massless 9D YM thermal mass),
     paired with the non-Gaussian refutation experiment:
       (a) exact 1D quartic anharmonic oscillator H = 0.5 P^2 + X^4 at beta = 4,
       (b) exact diagonalization of interacting D=2 bosonic SU(2) Yang-Mills MQM
           (singlet u_1 = 0 vs ungauged u_1 = 1 across Omega = 0.5, 0.2, 0.05),
       (c) deterministic seeded Rao-Blackwellized Euclidean HMC of interacting D=2
           bosonic SU(N) Yang-Mills (N = 2, 4, 6, 8 at u_1 = 0.75, 1.0) with jackknife SEs.
  3. Collective-bath Stieltjes non-uniqueness (3 distinct baths reproducing G_T(s),
     2c_1 = 1, 2c_3 = a(h+1) to < 1e-12 while giving E_bath(T) ~ T^p for p in {2.0, 2.8, 4.6}),
     parameter-free IR ratio R_123(T) -> (2^(2*alpha)-1)/(3^(2*alpha)-1), UV divergence
     of c_5 ~ Lambda^(1 - alpha) for all 0 < alpha < 1, and BOTH compact-cutoff K_L and
     unbounded-support logarithmic pushforward phi_L(y) = L ln(1 + y/L) families
     (proving finite c_5 requires UV tail integrability, not compact frequency support).

Strict hygiene: stdout only, zero disk writes, single-threaded deterministic,
zero warnings under `python3 -u -B -W error`.
"""
import os
for _k in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "BLIS_NUM_THREADS",
):
    os.environ[_k] = "1"

from fractions import Fraction
import json
import math
import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.special import gamma as gamma_fn, zeta as zeta_fn


# ============================================================================
# Part 1: Super-Exponential SU(N) Haar Collapse No-Go & Exact Rational Proofs
# ============================================================================

def _frac_floor_grid(r, digits=35):
    scale = 10 ** digits
    return Fraction((r.numerator * scale) // r.denominator, scale)


def _frac_ceil_grid(r, digits=35):
    scale = 10 ** digits
    return Fraction(-((-r.numerator * scale) // r.denominator), scale)


def _fmt_frac_dec(r, digits=20, mode="floor"):
    scale = 10 ** digits
    if mode == "floor":
        val = (r.numerator * scale) // r.denominator
    elif mode == "ceil":
        val = -((-r.numerator * scale) // r.denominator)
    else:
        raise ValueError(f"Unsupported rounding mode: {mode}")
    sign = "-" if val < 0 else ""
    aval = abs(val)
    ip, fp = divmod(aval, scale)
    out = f"{sign}{ip}.{fp:0{digits}d}"
    if mode == "floor":
        assert Fraction(out) <= r
    else:
        assert Fraction(out) >= r
    return out


def _fmt_frac_sci_ub(r, digits=3):
    """Exact pure-Fraction upward-rounded scientific notation string (guarantees Fraction(out) >= r)."""
    assert r > 0 and digits >= 0
    exp = int(math.floor(math.log10(float(r))))
    while r < Fraction(10) ** exp:
        exp -= 1
    while r >= Fraction(10) ** (exp + 1):
        exp += 1
    scaled = r * (Fraction(10) ** (digits - exp))
    m_int = -((-scaled.numerator) // scaled.denominator)
    limit = 10 ** (digits + 1)
    if m_int >= limit:
        exp += 1
        scaled = r * (Fraction(10) ** (digits - exp))
        m_int = -((-scaled.numerator) // scaled.denominator)
    if digits == 0:
        mant = f"{m_int}"
    else:
        s_m = str(m_int).rjust(digits + 1, "0")
        mant = f"{s_m[0]}.{s_m[1:]}"
    out = f"{mant}e{exp:+03d}"
    assert Fraction(out) >= r
    return out


def _frac_to_float_lo(r):
    f_v = float(r)
    if Fraction(f_v) > r:
        f_v = math.nextafter(f_v, -math.inf)
    assert Fraction(f_v) <= r
    return f_v


def _frac_to_float_hi(r):
    f_v = float(r)
    if Fraction(f_v) < r:
        f_v = math.nextafter(f_v, math.inf)
    assert Fraction(f_v) >= r
    return f_v


def _frac_atan_bounds(x, n_terms=32):
    assert 0 < x <= 1 and n_terms >= 2
    x2 = x * x
    xp = x
    acc = Fraction(0)
    prev = Fraction(0)
    for k in range(n_terms):
        term = xp / (2 * k + 1)
        prev = acc
        acc = (acc + term) if (k % 2 == 0) else (acc - term)
        xp *= x2
    return (min(prev, acc), max(prev, acc))


def _frac_pi_bounds(digits=45):
    a_lo, a_hi = _frac_atan_bounds(Fraction(1, 5), 36)
    b_lo, b_hi = _frac_atan_bounds(Fraction(1, 239), 16)
    lo = 4 * (4 * a_lo - b_hi)
    hi = 4 * (4 * a_hi - b_lo)
    return _frac_floor_grid(lo, digits), _frac_ceil_grid(hi, digits)


def _frac_ln_bounds(r, n_terms=45, digits=40):
    assert r > 0
    exp2 = 0
    s_val = r
    while s_val > Fraction(4, 3):
        s_val /= 2
        exp2 += 1
    while s_val < Fraction(2, 3):
        s_val *= 2
        exp2 -= 1

    def _ln_near1(val, nt):
        if val == 1:
            return Fraction(0), Fraction(0)
        z = (val - 1) / (val + 1)
        az = abs(z)
        z2 = z * z
        zp = z
        acc = Fraction(0)
        for m in range(nt):
            acc += zp / (2 * m + 1)
            zp *= z2
        rem = 2 * (az ** (2 * nt + 1)) / ((2 * nt + 1) * (1 - z2))
        base = 2 * acc
        if z > 0:
            return base, base + rem
        return base - rem, base

    ln2_lo, ln2_hi = _ln_near1(Fraction(2), 55)
    lns_lo, lns_hi = _ln_near1(s_val, n_terms)
    if exp2 >= 0:
        lo = exp2 * ln2_lo + lns_lo
        hi = exp2 * ln2_hi + lns_hi
    else:
        lo = exp2 * ln2_hi + lns_lo
        hi = exp2 * ln2_lo + lns_hi
    return _frac_floor_grid(lo, digits), _frac_ceil_grid(hi, digits)


def _frac_arcsin_bounds(x, n_terms=35, digits=40):
    assert 0 <= x < 1
    x2 = x * x
    acc = Fraction(0)
    c_k = Fraction(1)
    xp = x
    for k in range(n_terms):
        acc += c_k * xp / (2 * k + 1)
        c_k = c_k * (2 * k + 1) / (2 * k + 2)
        xp *= x2
    rem = c_k * xp / ((2 * n_terms + 1) * (1 - x2))
    return _frac_floor_grid(acc, digits), _frac_ceil_grid(acc + rem, digits)


def _frac_exp_bounds(x, n_terms=45, digits=35):
    assert x >= 0
    x_lo = _frac_floor_grid(x, digits)
    x_hi = _frac_ceil_grid(x, digits)

    def _exp_pair(xv):
        acc = Fraction(0)
        term = Fraction(1)
        for k in range(n_terms):
            acc += term
            term = term * xv / (k + 1)
        assert xv < n_terms + 1
        rem_ub = term / (1 - xv / (n_terms + 1))
        return acc, acc + rem_ub

    lo, _ = _exp_pair(x_lo)
    _, hi = _exp_pair(x_hi)
    return _frac_floor_grid(lo, digits), _frac_ceil_grid(hi, digits)


def _frac_exp_signed_bounds(x, n_terms=55, digits=40):
    if x >= 0:
        return _frac_exp_bounds(x, n_terms, digits)
    lo_pos, hi_pos = _frac_exp_bounds(-x, n_terms, digits + 6)
    return _frac_floor_grid(Fraction(1) / hi_pos, digits), _frac_ceil_grid(Fraction(1) / lo_pos, digits)


def _frac_log10_bounds(x, digits=25):
    assert x > 0
    exp10 = 0
    y_val = x
    while y_val >= 10:
        y_val /= 10
        exp10 += 1
    while y_val < 1:
        y_val *= 10
        exp10 -= 1
    lny_lo, lny_hi = _frac_ln_bounds(y_val, 45, digits + 6)
    ln10_lo, ln10_hi = _frac_ln_bounds(Fraction(10), 45, digits + 6)
    lo = Fraction(exp10) + lny_lo / ln10_hi
    hi = Fraction(exp10) + lny_hi / ln10_lo
    return _frac_floor_grid(lo, digits), _frac_ceil_grid(hi, digits)


def _compute_exact_v_reg_ak(k_max):
    """Exact rational Taylor coefficients a_k of V(t) + 2 ln|t| = sum_{k>=1} a_k t^{2k}."""
    s_ser = [Fraction((-1) ** m, (4 ** m) * math.factorial(2 * m + 1)) for m in range(k_max + 1)]
    c_ser = [Fraction((-1) ** m, (4 ** m) * math.factorial(2 * m)) for m in range(k_max + 1)]
    beta_ser = [Fraction(0)] * (k_max + 1)
    beta_ser[0] = Fraction(1)
    for m in range(1, k_max + 1):
        beta_ser[m] = c_ser[m] - sum(beta_ser[j] * s_ser[m - j] for j in range(m))
    tau_ser = [Fraction(0)] * k_max
    for m in range(k_max):
        tau_ser[m] = s_ser[m] - sum(tau_ser[j] * c_ser[m - j] for j in range(m))
    ak_list = [Fraction(0)] * (k_max + 1)
    for k in range(1, k_max + 1):
        ak_list[k] = (2 * tau_ser[k - 1] - beta_ser[k]) / k
        assert 0 < ak_list[k] <= Fraction(32, k * (9 ** k))
    assert ak_list[1] == Fraction(25, 12)
    assert ak_list[2] == Fraction(121, 1440)
    return ak_list


def _hermite_pair_moments(n_col, k_max, d_val):
    """Exact rational GUE/Hermite pair-difference moments E_d[S_{2k}] for k = 0..k_max
    via the exact integer Hermite multiplication recurrence X H_j = H_{j+1} + j H_{j-1}."""
    max_r = 2 * k_max
    max_col = n_col + max_r
    c_cur = [[0] * (max_col + 1) for _ in range(n_col)]
    for i in range(n_col):
        c_cur[i][i] = 1
    sub_mats = []
    traces = []
    for r in range(max_r + 1):
        sub_mats.append([[c_cur[i][j] for j in range(n_col)] for i in range(n_col)])
        traces.append(sum(c_cur[i][i] for i in range(n_col)))
        if r < max_r:
            c_nxt = [[0] * (max_col + 1) for _ in range(n_col)]
            for i in range(n_col):
                row = c_cur[i]
                nxt = c_nxt[i]
                lim = min(i + r + 1, max_col)
                for m in range(lim + 1):
                    v_acc = 0
                    if m > 0:
                        v_acc += row[m - 1]
                    if m + 1 <= max_col:
                        v_acc += (m + 1) * row[m + 1]
                    nxt[m] = v_acc
            c_cur = c_nxt
    moms = []
    scale_base = 2 * d_val * n_col
    scale_pow = Fraction(1)
    for k in range(k_max + 1):
        w_k = 0
        two_k = 2 * k
        for r in range(two_k + 1):
            s_idx = two_k - r
            exch = 0
            sr = sub_mats[r]
            ss = sub_mats[s_idx]
            for i in range(n_col):
                for j in range(n_col):
                    exch += sr[j][i] * ss[i][j]
            term = math.comb(two_k, r) * (traces[r] * traces[s_idx] - exch)
            if r % 2 == 0:
                w_k += term
            else:
                w_k -= term
        assert w_k % 2 == 0
        moms.append(Fraction(w_k // 2) / scale_pow)
        scale_pow *= scale_base
    return moms


def _solve_cheb_m16_mp60(ak_list, m_deg=16, k_ord=103):
    """Deterministically solve the m=16 Chebyshev T_{2j+1} zeroing system at 60-digit mpmath
    precision via the secant method on the linear c_1..c_16 system; returns exact finite-decimal
    strings (b_str, c_strs) that are then certified 100% in pure fractions.Fraction."""
    with mp.workdps(60):
        ak_mp = [mp.mpf(x.numerator) / mp.mpf(x.denominator) for x in ak_list[: k_ord + 1]]
        mu_basis = []
        for j_idx in range(m_deg + 1):
            row = []
            for r_idx in range(k_ord):
                v_a = math.comb(2 * r_idx, r_idx - j_idx) if r_idx >= j_idx else 0
                v_b = math.comb(2 * r_idx, r_idx - j_idx - 1) if r_idx >= j_idx + 1 else 0
                row.append(mp.mpf(v_a - v_b) / mp.mpf(1 << (2 * r_idx)))
            mu_basis.append(row)

        comb_2k1 = [[math.comb(2 * k - 1, 2 * r) for r in range(k)] for k in range(k_ord + 1)]
        cheb_w = [
            [
                mp.mpf(math.comb(2 * s + 1, s - ell)) / mp.mpf(1 << (2 * s)) if s >= ell else mp.mpf(0)
                for s in range(k_ord)
            ]
            for ell in range(m_deg + 1)
        ]

        def _solve_c_given_b(b_val):
            b2_v = b_val * b_val
            b2k_v = [mp.mpf(1)] * (k_ord + 1)
            for k in range(1, k_ord + 1):
                b2k_v[k] = b2k_v[k - 1] * b2_v
            c_lr = [[mp.mpf(0)] * k_ord for _ in range(m_deg + 1)]
            for k in range(1, k_ord + 1):
                pref = mp.mpf(2 * k) * ak_mp[k] * b2k_v[k]
                c2k_row = comb_2k1[k]
                for r in range(k):
                    s_idx = k - 1 - r
                    val = pref * c2k_row[r]
                    for ell in range(min(s_idx, m_deg) + 1):
                        c_lr[ell][r] += val * cheb_w[ell][s_idx]
            mat_a = mp.matrix(m_deg, m_deg)
            rhs_v = mp.matrix(m_deg, 1)
            t0_coeffs = [mp.mpf(0)] * (m_deg + 1)
            for j_idx in range(m_deg + 1):
                m_row = mu_basis[j_idx]
                acc_0 = sum(c_lr[0][r] * m_row[r] for r in range(k_ord))
                if j_idx == 0:
                    acc_0 -= mp.mpf(4)
                t0_coeffs[j_idx] = acc_0
            for ell in range(1, m_deg + 1):
                c_row = c_lr[ell]
                rhs_v[ell - 1] = -sum(c_row[r] * mu_basis[0][r] for r in range(k_ord))
                for j_idx in range(1, m_deg + 1):
                    entry = sum(c_row[r] * mu_basis[j_idx][r] for r in range(k_ord))
                    if j_idx == ell:
                        entry -= mp.mpf(4)
                    mat_a[ell - 1, j_idx - 1] = entry
            c_sol = mp.lu_solve(mat_a, rhs_v)
            t0_res = t0_coeffs[0] + sum(t0_coeffs[j_idx] * c_sol[j_idx - 1] for j_idx in range(1, m_deg + 1))
            return t0_res, [mp.mpf(1)] + [c_sol[j_idx - 1] for j_idx in range(1, m_deg + 1)]

        b_prev, b_curr = mp.mpf("0.9226"), mp.mpf("0.9227")
        f_prev, _ = _solve_c_given_b(b_prev)
        f_curr, c_curr = _solve_c_given_b(b_curr)
        for _ in range(14):
            if abs(f_curr) < mp.mpf("1e-55"):
                break
            b_next = b_curr - f_curr * (b_curr - b_prev) / (f_curr - f_prev)
            b_prev, f_prev = b_curr, f_curr
            b_curr = b_next
            f_curr, c_curr = _solve_c_given_b(b_curr)
        assert abs(f_curr) < mp.mpf("1e-50")
        b_str = mp.nstr(b_curr, 32)
        c_strs = [mp.nstr(val, 32) for val in c_curr[1:]]
    return b_str, c_strs


def _certify_m16_k103_pure_fraction(b_str, c_strs, ak_103, pi_lo, m_deg=16, k_ord=103):
    """100% pure fractions.Fraction + integer-combinatorics certificate at m=16, K=103
    for BOTH endpoint b_* (20+ digits) and global minimum gamma (40+ digits)."""
    b_f = Fraction(b_str)
    c_f = [Fraction(1)] + [Fraction(s) for s in c_strs]
    assert len(c_f) == m_deg + 1

    pos_sum = sum((2 * j + 1) * abs(c_f[j]) for j in range(1, m_deg + 1))
    assert pos_sum < 1
    assert 0 < b_f and 2 * b_f < pi_lo

    d_f = [Fraction(0)] * (m_deg + 2)
    for j in range(m_deg + 2):
        cj = c_f[j] if j <= m_deg else Fraction(0)
        cjm = c_f[j - 1] if j >= 1 else Fraction(0)
        d_f[j] = cj - cjm
    assert sum(d_f) == 0 and d_f[0] == 1

    mu_ev = []
    for k in range(k_ord + 1):
        acc = Fraction(0)
        for j in range(min(k, m_deg + 1) + 1):
            acc += d_f[j] * math.comb(2 * k, k - j)
        mu_ev.append(acc / (1 << (2 * k)))
    assert mu_ev[0] == 1

    pair_m = []
    for k in range(k_ord + 1):
        acc = Fraction(0)
        for r in range(k + 1):
            acc += math.comb(2 * k, 2 * r) * mu_ev[r] * mu_ev[k - r]
        pair_m.append(acc)

    # Exact 75-term arctanh enclosure for ln(2/b) with positive tail 2 z^{151} / (151 (1 - z^2))
    z_b = (2 - b_f) / (2 + b_f)
    assert 0 < z_b < 1
    z_b2 = z_b * z_b
    zp = z_b
    ln_2_b_lo = Fraction(0)
    for m in range(75):
        ln_2_b_lo += 2 * zp / (2 * m + 1)
        zp *= z_b2
    r_ln_ub = 2 * (z_b ** 151) / (151 * (1 - z_b2))

    e_log_diag = sum((d_f[j] ** 2) / (4 * j) for j in range(1, m_deg + 2))
    b2 = b_f * b_f
    q_b = (2 * b_f / 3) ** 2
    assert q_b < 1

    e_reg = Fraction(0)
    b2k = Fraction(1)
    for k in range(1, k_ord + 1):
        b2k *= b2
        e_reg += ak_103[k] * b2k * pair_m[k]
    e_trunc = ln_2_b_lo + e_log_diag + e_reg / 2
    r_e_ub = 16 * (q_b ** (k_ord + 1)) / ((k_ord + 1) * (1 - q_b))

    p_odd = [Fraction(0)] * k_ord
    b2k = Fraction(1)
    for k in range(1, k_ord + 1):
        b2k *= b2
        pref = 2 * k * ak_103[k] * b2k
        for r in range(k):
            p_odd[k - 1 - r] += pref * math.comb(2 * k - 1, 2 * r) * mu_ev[r]

    t_odd = [Fraction(0)] * k_ord
    for m in range(m_deg + 1):
        t_odd[m] -= 4 * c_f[m]
    for s_idx in range(k_ord):
        ps = p_odd[s_idx] / (1 << (2 * s_idx))
        for m in range(s_idx + 1):
            t_odd[m] += ps * math.comb(2 * s_idx + 1, s_idx - m)

    l_odd = sum(abs(v) for v in t_odd)
    tail_g_num = 32 * (q_b ** (k_ord + 1)) / (1 - q_b)
    h_ub = (l_odd + tail_g_num) / b_f
    assert Fraction(2890, 10 ** 27) < h_ub < Fraction(2891, 10 ** 27)
    g_lo = e_trunc - (h_ub * h_ub) / 9
    g_hi = e_trunc + r_e_ub + r_ln_ub

    # Endpoint stability: |b - b_*| <= 2 H / 9 < 6 H / a_1 (strict inequality for H > 0)
    db_ub_max = Fraction(2, 9) * h_ub
    db_ub = 6 * h_ub / ak_103[1]
    assert db_ub_max < db_ub
    b_lo = b_f - db_ub
    b_hi = b_f + db_ub
    b_lo_max = b_f - db_ub_max
    b_hi_max = b_f + db_ub_max

    # Sharpened pure-Fraction certificate on the SAME fixed (m=16, K=103) rational trial:
    # (1) Exact strong convexity V''(t) = (1/2)/z + 4/(1-z) >= (1/sqrt(2)+2)^2 = 9/2 + 2*sqrt(2) > m_0 = 18321/2500
    #     certified purely rationally via m_0 > 9/2 and (m_0 - 9/2)^2 < 8;
    # (2) Exact L^2(rho) force residual S = int P(x)^2 tilde_rho(x) dx using A_j = int T_{2j} tilde_rho dx
    #     (A_0 = 1, A_j = d_j/2 for 1 <= j <= m+1, 0 for j > m+1) and D = (S + 2 L R_D + R_D^2)/b^2;
    # (3) Two-point distance-moment energy tail w_K = 4^{-K} E[(X-Y)^{2K}] giving R_E^{sharp} = w_K * R_E.
    m0_sharp = Fraction(18321, 2500)
    assert m0_sharp > Fraction(9, 2) and (m0_sharp - Fraction(9, 2)) ** 2 < 8

    a_cheb = [Fraction(1)] + [d_f[j] / 2 for j in range(1, m_deg + 2)]
    s_l2 = Fraction(0)
    for i_idx in range(k_ord):
        ti = t_odd[i_idx]
        if ti == 0:
            continue
        for j_idx in range(k_ord):
            tj = t_odd[j_idx]
            if tj == 0:
                continue
            d_ij = abs(i_idx - j_idx)
            s_ij = i_idx + j_idx + 1
            c_ij = (a_cheb[d_ij] if d_ij <= m_deg + 1 else Fraction(0)) + (
                a_cheb[s_ij] if s_ij <= m_deg + 1 else Fraction(0)
            )
            if c_ij != 0:
                s_l2 += ti * tj * c_ij
    s_l2 /= 2
    assert s_l2 >= 0
    d_l2_ub = (s_l2 + 2 * l_odd * tail_g_num + tail_g_num * tail_g_num) / b2
    assert Fraction(0) <= d_l2_ub <= h_ub * h_ub

    w_k_moment = pair_m[k_ord] / (1 << (2 * k_ord))
    assert Fraction(0) < w_k_moment < Fraction(1)
    r_e_sharp_ub = w_k_moment * r_e_ub
    assert Fraction(0) < r_e_sharp_ub < r_e_ub

    db_ub_sharp = h_ub / m0_sharp
    assert db_ub_sharp < db_ub_max
    b_lo_sharp = b_f - db_ub_sharp
    b_hi_sharp = b_f + db_ub_sharp
    g_lo_sharp = e_trunc - d_l2_ub / (2 * m0_sharp)
    g_hi_sharp = e_trunc + r_e_sharp_ub + r_ln_ub
    assert b_lo_max < b_lo_sharp < b_hi_sharp < b_hi_max
    assert g_lo < g_lo_sharp < g_hi_sharp < g_hi
    gamma_width_sharp = g_hi_sharp - g_lo_sharp
    b_width_sharp = b_hi_sharp - b_lo_sharp
    gamma_improve_factor_int = (g_hi - g_lo) // gamma_width_sharp
    assert gamma_improve_factor_int >= 12194
    assert gamma_width_sharp < Fraction(2539, 10 ** 52)
    assert b_width_sharp < Fraction(7888, 10 ** 28)

    b_lo_sharp_str28 = _fmt_frac_dec(b_lo_sharp, 28, "floor")
    b_hi_sharp_str28 = _fmt_frac_dec(b_hi_sharp, 28, "ceil")
    g_lo_sharp_str51 = _fmt_frac_dec(g_lo_sharp, 51, "floor")
    g_hi_sharp_str51 = _fmt_frac_dec(g_hi_sharp, 51, "ceil")
    assert Fraction(b_lo_sharp_str28) <= b_lo_sharp < b_hi_sharp <= Fraction(b_hi_sharp_str28)
    assert Fraction(g_lo_sharp_str51) <= g_lo_sharp < g_hi_sharp <= Fraction(g_hi_sharp_str51)

    assert Fraction(92261297242248514362, 10 ** 20) < b_lo < b_hi < Fraction(92261297242248514363, 10 ** 20)
    assert Fraction(92261297242248514362265016, 10 ** 26) <= b_lo_max < b_hi_max <= Fraction(92261297242248514362265145, 10 ** 26)
    assert Fraction(1284, 10 ** 27) < (b_hi_max - b_lo_max) < Fraction(1285, 10 ** 27)
    assert Fraction(9226125, 10 ** 7) < b_lo < b_hi < Fraction(9226135, 10 ** 7)
    assert Fraction(148805668417420638762407051, 10 ** 26) < g_lo < g_hi < Fraction(148805668417420638762407052, 10 ** 26)
    assert Fraction(14880565, 10 ** 7) < g_lo < g_hi < Fraction(14880575, 10 ** 7)
    assert g_hi - g_lo < Fraction(1, 10 ** 44)

    b_lo_int22 = (b_lo.numerator * (10 ** 22)) // b_lo.denominator
    b_hi_int22 = -((-b_hi.numerator * (10 ** 22)) // b_hi.denominator)
    assert Fraction(b_lo_int22, 10 ** 22) <= b_lo < b_hi <= Fraction(b_hi_int22, 10 ** 22)

    g_lo_int45 = (g_lo.numerator * (10 ** 45)) // g_lo.denominator
    g_hi_int45 = -((-g_hi.numerator * (10 ** 45)) // g_hi.denominator)
    assert Fraction(g_lo_int45, 10 ** 45) <= g_lo < g_hi <= Fraction(g_hi_int45, 10 ** 45)

    # Pure-Fraction verification of the arcsine-scaling counterexample showing why the naive tangent
    # inequality fails on arbitrary finite-energy measures without C^{0,alpha} zero-extended regularity:
    # X = (1/4) cos(Theta), nu_0 = Law(X), nu_1 = Law(2X), D = X - Y.
    ak_32 = ak_103
    ln2_lo = Fraction(0)
    pow3 = Fraction(3)
    for m_ln in range(40):
        ln2_lo += Fraction(2, 2 * m_ln + 1) / pow3
        pow3 *= 9
    ln2_rem_ub = Fraction(2, 81) / pow3 / Fraction(8, 9)
    ln2_hi = ln2_lo + ln2_rem_ub
    lhs_trunc = Fraction(0)
    rhs_trunc = Fraction(9, 128)
    for k_ce in range(1, 33):
        ed2k = Fraction(
            sum(
                math.comb(2 * k_ce, 2 * r_ce) * math.comb(2 * r_ce, r_ce) * math.comb(2 * (k_ce - r_ce), k_ce - r_ce)
                for r_ce in range(k_ce + 1)
            ),
            64 ** k_ce,
        )
        lhs_trunc += ak_32[k_ce] * ((4 ** k_ce) - 1) * ed2k / 2
        rhs_trunc += k_ce * ak_32[k_ce] * ed2k
    lhs_tail_ub = Fraction(16, 33 * (9 ** 33)) / Fraction(8, 9)
    rhs_tail_ub = Fraction(32, 36 ** 33) / Fraction(35, 36)
    ce_lhs_lo = -ln2_hi + lhs_trunc
    ce_lhs_hi = -ln2_lo + lhs_trunc + lhs_tail_ub
    ce_rhs_lo = rhs_trunc
    ce_rhs_hi = rhs_trunc + rhs_tail_ub
    assert Fraction(-492011360049, 10 ** 12) <= ce_lhs_lo < ce_lhs_hi <= Fraction(-492011360048, 10 ** 12)
    assert Fraction(202023869022, 10 ** 12) <= ce_rhs_lo < ce_rhs_hi <= Fraction(202023869023, 10 ** 12)
    assert ce_lhs_hi < 0 < ce_rhs_lo

    return {
        "m_deg": m_deg,
        "K_ord": k_ord,
        "candidate_b_str": b_str,
        "positivity_sum_float": _frac_to_float_hi(pos_sum),
        "H_ub_float": _frac_to_float_hi(h_ub),
        "H_ub_sci3": _fmt_frac_sci_ub(h_ub, 3),
        "H_sq_over_9_float": _frac_to_float_hi((h_ub * h_ub) / 9),
        "R_E_ub_float": _frac_to_float_hi(r_e_ub),
        "R_E_ub_sci3": _fmt_frac_sci_ub(r_e_ub, 3),
        "R_ln_ub_float": _frac_to_float_hi(r_ln_ub),
        "R_ln_ub_sci3": _fmt_frac_sci_ub(r_ln_ub, 3),
        "b_lo_frac": b_lo,
        "b_hi_frac": b_hi,
        "gamma_lo_frac": g_lo,
        "gamma_hi_frac": g_hi,
        "b_lo_str20": _fmt_frac_dec(b_lo, 20, "floor"),
        "b_hi_str20": _fmt_frac_dec(b_hi, 20, "ceil"),
        "b_lo_str22": _fmt_frac_dec(b_lo, 22, "floor"),
        "b_hi_str22": _fmt_frac_dec(b_hi, 22, "ceil"),
        "b_lo_max_str26": _fmt_frac_dec(b_lo_max, 26, "floor"),
        "b_hi_max_str26": _fmt_frac_dec(b_hi_max, 26, "ceil"),
        "b_max_width_pre_round_ub_float": _frac_to_float_hi(b_hi_max - b_lo_max),
        "b_max_width_pre_round_ub_sci3": _fmt_frac_sci_ub(b_hi_max - b_lo_max, 3),
        "b_floor_int_1e22": str(b_lo_int22),
        "b_ceil_int_1e22": str(b_hi_int22),
        "b_width_pre_round_ub_float": _frac_to_float_hi(b_hi - b_lo),
        "b_width_pre_round_ub_sci3": _fmt_frac_sci_ub(b_hi - b_lo, 3),
        "b_rounded_6dp": "0.922613",
        "gamma_lo_str26": _fmt_frac_dec(g_lo, 26, "floor"),
        "gamma_hi_str26": _fmt_frac_dec(g_hi, 26, "ceil"),
        "gamma_lo_str45": _fmt_frac_dec(g_lo, 45, "floor"),
        "gamma_hi_str45": _fmt_frac_dec(g_hi, 45, "ceil"),
        "gamma_floor_int_1e45": str(g_lo_int45),
        "gamma_ceil_int_1e45": str(g_hi_int45),
        "gamma_width_pre_round_ub_float": _frac_to_float_hi(g_hi - g_lo),
        "gamma_width_pre_round_ub_sci3": _fmt_frac_sci_ub(g_hi - g_lo, 3),
        "gamma_rounded_6dp": "1.488057",
        "m0_sharp_exact": str(m0_sharp),
        "D_l2_ub_float": _frac_to_float_hi(d_l2_ub),
        "D_l2_ub_sci8": _fmt_frac_sci_ub(d_l2_ub, 8),
        "w_K_moment_lo_str14": _fmt_frac_dec(w_k_moment, 14, "floor"),
        "w_K_moment_hi_str14": _fmt_frac_dec(w_k_moment, 14, "ceil"),
        "w_K_moment_sci8": _fmt_frac_sci_ub(w_k_moment, 8),
        "R_E_sharp_ub_float": _frac_to_float_hi(r_e_sharp_ub),
        "R_E_sharp_ub_sci8": _fmt_frac_sci_ub(r_e_sharp_ub, 8),
        "b_lo_sharp_str28": b_lo_sharp_str28,
        "b_hi_sharp_str28": b_hi_sharp_str28,
        "b_sharp_width_pre_round_ub_float": _frac_to_float_hi(b_width_sharp),
        "b_sharp_width_pre_round_ub_sci8": _fmt_frac_sci_ub(b_width_sharp, 8),
        "gamma_lo_sharp_str51": g_lo_sharp_str51,
        "gamma_hi_sharp_str51": g_hi_sharp_str51,
        "gamma_sharp_width_pre_round_ub_float": _frac_to_float_hi(gamma_width_sharp),
        "gamma_sharp_width_pre_round_ub_sci8": _fmt_frac_sci_ub(gamma_width_sharp, 8),
        "gamma_sharp_improve_factor_int": int(gamma_improve_factor_int),
        "arcsine_ce_lhs_lo_str12": _fmt_frac_dec(ce_lhs_lo, 12, "floor"),
        "arcsine_ce_lhs_hi_str12": _fmt_frac_dec(ce_lhs_hi, 12, "ceil"),
        "arcsine_ce_rhs_lo_str12": _fmt_frac_dec(ce_rhs_lo, 12, "floor"),
        "arcsine_ce_rhs_hi_str12": _fmt_frac_dec(ce_rhs_hi, 12, "ceil"),
    }


def _gue_wick_p4_moments(n_col, d_val, ak_list, k_cut=9):
    """Exact rational GUE multi-trace moments (mu, v2, v3, v4) of
    P = (d - a_1) S_2 - sum_{k=2}^{k_cut} a_k S_{2k} via memoized exact integer
    Wick recursion W(s, t) = sum_{j=0}^{s-2} W(j, s-2-j, t) + sum_i t_i W(s+t_i-2, t_{\\hat i})."""
    scale_base = 2 * d_val * n_col

    def _build_s2k_poly(k):
        poly = {}
        denom = 2 * (scale_base ** k)
        poly[(2 * k,)] = Fraction(2 * n_col) / denom
        for r in range(1, k):
            poly[(r, 2 * k - r)] = Fraction(2 * ((-1) ** r) * math.comb(2 * k, r)) / denom
        poly[(k, k)] = Fraction(((-1) ** k) * math.comb(2 * k, k)) / denom
        return poly

    s_polys = {k: _build_s2k_poly(k) for k in range(1, k_cut + 1)}
    poly_p1_frac = {}
    for k in range(1, k_cut + 1):
        coef = (d_val - ak_list[1]) if k == 1 else (-ak_list[k])
        for mon, val in s_polys[k].items():
            poly_p1_frac[mon] = poly_p1_frac.get(mon, Fraction(0)) + coef * val

    d_lcm = 1
    for val in poly_p1_frac.values():
        d_lcm = math.lcm(d_lcm, val.denominator)
    poly_p1 = {m: val.numerator * (d_lcm // val.denominator) for m, val in poly_p1_frac.items() if val != 0}

    def _mul_int_poly(pa, pb):
        out = {}
        for m1, v1 in pa.items():
            for m2, v2 in pb.items():
                mk = tuple(sorted(m1 + m2))
                out[mk] = out.get(mk, 0) + v1 * v2
        return {m: v for m, v in out.items() if v != 0}

    def _sq_int_poly(pa):
        items = list(pa.items())
        n_it = len(items)
        out = {}
        for i in range(n_it):
            m1, v1 = items[i]
            m11 = tuple(sorted(m1 + m1))
            out[m11] = out.get(m11, 0) + v1 * v1
            for j in range(i + 1, n_it):
                m2, v2 = items[j]
                m12 = tuple(sorted(m1 + m2))
                out[m12] = out.get(m12, 0) + 2 * v1 * v2
        return {m: v for m, v in out.items() if v != 0}

    poly_p2 = _sq_int_poly(poly_p1)
    poly_p3 = _mul_int_poly(poly_p2, poly_p1)
    poly_p4 = _sq_int_poly(poly_p2)

    memo = {(): 1}
    n_sq = n_col * n_col

    def _eval_raw(parts):
        fac = 1
        twos = 0
        rem = []
        tot = 0
        for x in parts:
            if x == 0:
                fac *= n_col
            elif x == 2:
                twos += 1
            else:
                rem.append(x)
                tot += x
        if tot % 2 != 0:
            return 0
        for _ in range(twos):
            fac *= (n_sq + tot)
            tot += 2
        if not rem:
            return fac
        rem.sort()
        return fac * _wick_canon(tuple(rem))

    def _wick_canon(tup):
        cached = memo.get(tup)
        if cached is not None:
            return cached
        s_val = tup[0]
        rest = tup[1:]
        acc = 0
        if s_val >= 3:
            half = (s_val - 2) // 2
            for j in range(half + 1):
                j2 = s_val - 2 - j
                mult = 1 if j == j2 else 2
                acc += mult * _eval_raw(rest + (j, j2))
        idx = 0
        n_r = len(rest)
        while idx < n_r:
            ti = rest[idx]
            cnt = 1
            while idx + cnt < n_r and rest[idx + cnt] == ti:
                cnt += 1
            other = rest[:idx] + rest[idx + 1 :]
            acc += (cnt * ti) * _eval_raw(other + (s_val + ti - 2,))
            idx += cnt
        memo[tup] = acc
        return acc

    wick_single_moms = {
        k: sum(val * _eval_raw(mon) for mon, val in s_polys[k].items()) for k in range(1, k_cut + 1)
    }
    e1 = Fraction(sum(val * _eval_raw(mon) for mon, val in poly_p1.items()), d_lcm)
    e2 = Fraction(sum(val * _eval_raw(mon) for mon, val in poly_p2.items()), d_lcm ** 2)
    e3 = Fraction(sum(val * _eval_raw(mon) for mon, val in poly_p3.items()), d_lcm ** 3)
    e4 = Fraction(sum(val * _eval_raw(mon) for mon, val in poly_p4.items()), d_lcm ** 4)

    mu_w = e1
    v2_w = e2 - mu_w * mu_w
    v3_w = e3 - 3 * mu_w * e2 + 2 * (mu_w ** 3)
    v4_w = e4 - 4 * mu_w * e3 + 6 * (mu_w ** 2) * e2 - 3 * (mu_w ** 4)
    assert v2_w >= 0 and v4_w >= 0
    return wick_single_moms, mu_w, v2_w, v3_w, v4_w, len(memo)


def _verify_haar_exact_rational_certifications(b_cand_f64, a_star_f64, exact_c_map):
    """100% pure fractions.Fraction + math.isqrt deterministic certifications (ZERO float in proofs, ZERO RNG):
      (1) Global minimum enclosure for gamma = min_{nu in P(S^1)} E[nu] (K0=38 baseline & K0=44 18+ digit proof);
      (2) Exact rational O(1/N) rate constants for gamma - 4/N <= F_N^H <= gamma + 7/N (N >= 2);
      (3) Deterministic rational GUE/Hermite two-sided bounds on c_10 + N = 2, 3, 4 exact cross-checks.
    """
    pi_lo, pi_hi = _frac_pi_bounds(45)
    k_max_all = 103
    ak_all = _compute_exact_v_reg_ak(k_max_all)

    # Convert our Chebyshev collocation solution (b*, a_1..a_8) to exact rational (b, c_0=1, c_1..c_8)
    # for d rho(b x) = (2/pi) sqrt(1 - x^2) sum_{j=0}^8 c_j U_{2j}(x) dx, where d_j = c_j - c_{j-1} = a_j.
    j_deg = 8
    c_f64 = [1.0]
    run_s = 1.0
    for j in range(1, j_deg + 1):
        run_s += float(a_star_f64[j - 1])
        c_f64.append(run_s)
    b_cand = Fraction(f"{b_cand_f64:.16f}")
    c_cand = [Fraction(1)] + [Fraction(f"{c_f64[j]:.16f}") for j in range(1, j_deg + 1)]

    # Strict positivity & support diameter < pi in exact rational arithmetic
    pos_sum = sum((2 * j + 1) * abs(c_cand[j]) for j in range(1, j_deg + 1))
    assert pos_sum < 1
    assert 0 < b_cand and 2 * b_cand < pi_lo

    d_cand = [Fraction(0)] * (j_deg + 2)
    for j in range(j_deg + 2):
        cj = c_cand[j] if j <= j_deg else Fraction(0)
        cjm = c_cand[j - 1] if j >= 1 else Fraction(0)
        d_cand[j] = cj - cjm
    assert sum(d_cand) == 0 and d_cand[0] == 1

    # Exact rational moments mu_{2k} and pair-difference moments pair_mom[k] = E[(X-Y)^{2k}] (up to K0=44 for m=8)
    k_m8_max = 44
    mu_even = []
    for k in range(k_m8_max + 1):
        acc = Fraction(0)
        for j in range(min(k, j_deg + 1) + 1):
            acc += d_cand[j] * math.comb(2 * k, k - j)
        mu_even.append(acc / (1 << (2 * k)))
    assert mu_even[0] == 1

    pair_mom = []
    for k in range(k_m8_max + 1):
        acc = Fraction(0)
        for r in range(k + 1):
            acc += math.comb(2 * k, 2 * r) * mu_even[r] * mu_even[k - r]
        pair_mom.append(acc)

    # Exact rational ln(2/b) = 2 arctanh((2-b)/(2+b)) (50 terms + exact remainder)
    z_b = (2 - b_cand) / (2 + b_cand)
    assert 0 < z_b < 1
    z_b2 = z_b * z_b
    zp = z_b
    ln_2_b_lo = Fraction(0)
    for m in range(50):
        ln_2_b_lo += 2 * zp / (2 * m + 1)
        zp *= z_b2
    r_ln_ub = 2 * (z_b ** 101) / (101 * (1 - z_b2))
    e_log_diag = sum((d_cand[j] ** 2) / (4 * j) for j in range(1, j_deg + 2))
    b2 = b_cand * b_cand
    q_b = (2 * b_cand / 3) ** 2
    assert q_b < 1

    def _certify_gamma_at_k0(k0_val):
        e_reg = Fraction(0)
        b2k = Fraction(1)
        for k in range(1, k0_val + 1):
            b2k *= b2
            e_reg += ak_all[k] * b2k * pair_mom[k]
        e_trunc = ln_2_b_lo + e_log_diag + e_reg / 2
        r_e_ub = 16 * (q_b ** (k0_val + 1)) / ((k0_val + 1) * (1 - q_b))

        p_odd = [Fraction(0)] * k0_val
        b2k = Fraction(1)
        for k in range(1, k0_val + 1):
            b2k *= b2
            pref = 2 * k * ak_all[k] * b2k
            for r in range(k):
                p_odd[k - 1 - r] += pref * math.comb(2 * k - 1, 2 * r) * mu_even[r]

        t_odd = [Fraction(0)] * k0_val
        for m in range(j_deg + 1):
            t_odd[m] -= 4 * c_cand[m]
        for s_idx in range(k0_val):
            ps = p_odd[s_idx] / (1 << (2 * s_idx))
            for m in range(s_idx + 1):
                t_odd[m] += ps * math.comb(2 * s_idx + 1, s_idx - m)

        tail_g_num = 32 * (q_b ** (k0_val + 1)) / (1 - q_b)
        g_ub = (sum(abs(v) for v in t_odd) + tail_g_num) / b_cand
        # Strong convexity V''(t) = 1/(2 sin^2(t/2)) + 4/cos^2(t/2) > 9/2 on (0, pi)
        # gives global lower bound E[nu] >= E[rho] - G^2 / 9 over all nu in P(S^1)
        # once Section 2 certifies support diameter L <= 2 arccos(1/8) < pi from gamma <= g_hi.
        g_lo = e_trunc - (g_ub * g_ub) / 9
        g_hi = e_trunc + r_e_ub + r_ln_ub
        return {
            "K0": k0_val,
            "gamma_lo_frac": g_lo,
            "gamma_hi_frac": g_hi,
            "g_ub_frac": g_ub,
            "gamma_lo_str20": _fmt_frac_dec(g_lo, 20, "floor"),
            "gamma_hi_str20": _fmt_frac_dec(g_hi, 20, "ceil"),
            "width_float": _frac_to_float_hi(g_hi - g_lo),
            "G_ub_float": _frac_to_float_hi(g_ub),
            "G_sq_over_9_float": _frac_to_float_hi((g_ub * g_ub) / 9),
            "R_E_ub_float": _frac_to_float_hi(r_e_ub),
            "R_ln_ub_float": _frac_to_float_hi(r_ln_ub),
        }

    enc_k38 = _certify_gamma_at_k0(38)
    enc_k44 = _certify_gamma_at_k0(44)
    g38_lo, g38_hi = enc_k38["gamma_lo_frac"], enc_k38["gamma_hi_frac"]
    g44_lo, g44_hi = enc_k44["gamma_lo_frac"], enc_k44["gamma_hi_frac"]

    # Section 2 (non-circular prerequisite for global displacement convexity + O(1/N) rate constants):
    # Using ONLY the unconditional trial-measure upper bound gamma <= E[rho] <= g38_hi,
    # certify 2*gamma <= 3 - ln 2 + pi^2/6 < ln 128, cos_lb > 1/8, arc length L <= 2 arccos(1/8) < pi,
    # ln(257 L) < 7, and 2 + ln(9/2) + 8 ln(18/17) < 4 for gamma - 4/N <= F_N^H <= gamma + 7/N (N >= 2).
    ln2_lo, ln2_hi = _frac_ln_bounds(Fraction(2), 50, 40)
    ln128_lo = 7 * ln2_lo
    rhs_2g_lo = 3 - ln2_hi + (pi_lo * pi_lo) / 6
    rhs_2g_hi = 3 - ln2_lo + (pi_hi * pi_hi) / 6
    assert 2 * g38_hi <= rhs_2g_lo
    assert rhs_2g_hi < ln128_lo
    cos_lb = (ln128_lo - rhs_2g_hi) / 7
    assert cos_lb > Fraction(1, 8)
    as_lo, _ = _frac_arcsin_bounds(Fraction(1, 8), 35, 40)
    ac_hi = pi_hi / 2 - as_lo
    arc_len_ub = 2 * ac_hi
    assert arc_len_ub < pi_lo
    _, ln_257l_ub = _frac_ln_bounds(257 * arc_len_ub, 45, 35)
    assert ln_257l_ub < Fraction(7, 1)
    _, ln_9_2_ub = _frac_ln_bounds(Fraction(9, 2), 45, 35)
    _, ln_18_17_ub = _frac_ln_bounds(Fraction(18, 17), 45, 35)
    lower_const_ub = 2 + ln_9_2_ub + 8 * ln_18_17_ub
    assert lower_const_ub < Fraction(4, 1)

    # With L < pi and 2*b < pi certified, displacement strong convexity certifies global lower bounds:
    # 16-digit baseline (K0=38), 18+ digit precision (K0=44), and exact 6-decimal rounding 1.488057.
    assert Fraction(1488056684174206, 10 ** 15) < g38_lo < g38_hi < Fraction(1488056684174207, 10 ** 15)
    assert Fraction(148805668417420638, 10 ** 17) < g44_lo < g44_hi < Fraction(148805668417420639, 10 ** 17)
    assert Fraction(14880565, 10 ** 7) < g38_lo < g38_hi < Fraction(14880575, 10 ** 7)

    # Certified endpoint b_* on m=8, K0=44 trial: |b - b_*| <= 6 H / a_1 (a_1 = 25/12, H = g_ub,44)
    h44_frac = enc_k44["g_ub_frac"]
    db44_ub = 6 * h44_frac / ak_all[1]
    assert Fraction(2, 9) * h44_frac < db44_ub
    b44_lo = b_cand - db44_ub
    b44_hi = b_cand + db44_ub
    assert Fraction(922612972398, 10 ** 12) <= b44_lo < b44_hi <= Fraction(922612972447, 10 ** 12)
    assert b44_hi - b44_lo < Fraction(5, 10 ** 11)
    assert Fraction(9226125, 10 ** 7) < b44_lo < b44_hi < Fraction(9226135, 10 ** 7)
    b44_lo_int12 = (b44_lo.numerator * (10 ** 12)) // b44_lo.denominator
    b44_hi_int12 = -((-b44_hi.numerator * (10 ** 12)) // b44_hi.denominator)
    assert b44_lo_int12 == 922612972398 and b44_hi_int12 == 922612972447
    b_star_m8_k44 = {
        "m_deg": 8,
        "K0": 44,
        "H_ub_float": _frac_to_float_hi(h44_frac),
        "six_H_over_a1_ub_float": _frac_to_float_hi(db44_ub),
        "b_lo_str12": _fmt_frac_dec(b44_lo, 12, "floor"),
        "b_hi_str12": _fmt_frac_dec(b44_hi, 12, "ceil"),
        "b_lo_str15": _fmt_frac_dec(b44_lo, 15, "floor"),
        "b_hi_str15": _fmt_frac_dec(b44_hi, 15, "ceil"),
        "b_floor_int_1e12": int(b44_lo_int12),
        "b_ceil_int_1e12": int(b44_hi_int12),
        "width_pre_round_ub_float": _frac_to_float_hi(b44_hi - b44_lo),
        "width_pre_round_ub_sci3": _fmt_frac_sci_ub(b44_hi - b44_lo, 3),
        "b_rounded_6dp": "0.922613",
    }

    # High-precision clean-room m=16, K=103 pure-Fraction certificate for BOTH b_* (20+ digits) and gamma (40+ digits)
    b16_str, c16_strs = _solve_cheb_m16_mp60(ak_all, m_deg=16, k_ord=103)
    cert_m16_k103 = _certify_m16_k103_pure_fraction(b16_str, c16_strs, ak_all, pi_lo, m_deg=16, k_ord=103)
    assert b44_lo <= cert_m16_k103["b_lo_frac"] < cert_m16_k103["b_hi_frac"] <= b44_hi
    assert g44_lo <= cert_m16_k103["gamma_lo_frac"] < cert_m16_k103["gamma_hi_frac"] <= g44_hi

    o1n_constants = {
        "two_gamma_hi": _frac_to_float_hi(2 * g44_hi),
        "three_minus_ln2_plus_pi2_over_6_ub": _frac_to_float_hi(rhs_2g_hi),
        "three_minus_ln2_plus_pi2_over_6_ub_str9": _fmt_frac_dec(rhs_2g_hi, 9, "ceil"),
        "ln_128_lb": _frac_to_float_lo(ln128_lo),
        "ln_128_lb_str9": _fmt_frac_dec(ln128_lo, 9, "floor"),
        "cos_lower_bound_lb": _frac_to_float_lo(cos_lb),
        "cos_lower_bound_lb_str9": _fmt_frac_dec(cos_lb, 9, "floor"),
        "arc_length_2arccos_1_8_ub": _frac_to_float_hi(arc_len_ub),
        "arc_length_2arccos_1_8_ub_str9": _fmt_frac_dec(arc_len_ub, 9, "ceil"),
        "pi_lb": _frac_to_float_lo(pi_lo),
        "ln_257_L_ub": _frac_to_float_hi(ln_257l_ub),
        "ln_257_L_ub_str9": _fmt_frac_dec(ln_257l_ub, 9, "ceil"),
        "upper_rate_constant": 7,
        "two_plus_ln_9_2_plus_8ln_18_17_ub": _frac_to_float_hi(lower_const_ub),
        "two_plus_ln_9_2_plus_8ln_18_17_ub_str9": _fmt_frac_dec(lower_const_ub, 9, "ceil"),
        "lower_rate_constant": 4,
    }

    # Section 3: Exact deterministic rational bounds on c_10 (pure Fraction + math.isqrt, ZERO RNG)
    pi_lo_35 = _frac_floor_grid(pi_lo, 35)
    pi_hi_35 = _frac_ceil_grid(pi_hi, 35)

    def _sqrt_sig_bounds(r_val, sig_digits=35):
        p_v, q_v = r_val.numerator, r_val.denominator
        shift = 0
        if p_v < q_v:
            bits = q_v.bit_length() - p_v.bit_length()
            shift = max(0, (bits * 30103) // 200000 + 2)
        ten_s = 10 ** shift
        scale = 10 ** sig_digits
        big = p_v * q_v * (ten_s * ten_s) * (scale * scale)
        m_root = math.isqrt(big)
        den_out = q_v * ten_s * scale
        lo_v = Fraction(m_root, den_out)
        hi_v = lo_v if (m_root * m_root == big) else Fraction(m_root + 1, den_out)
        assert lo_v * lo_v <= r_val <= hi_v * hi_v
        return lo_v, hi_v

    def _a_n_bounds(n_col, u_val):
        prod_fac = 1
        for k in range(1, n_col):
            prod_fac *= math.factorial(k)
        num_v = Fraction(prod_fac * prod_fac)
        den_base = (
            Fraction(1 << ((n_col - 1) * (n_col + 2)))
            * (Fraction(n_col) ** (n_col * n_col - 2))
            * (u_val ** (n_col * n_col - 1))
        )
        sq_lo = num_v / (den_base * (pi_hi_35 ** (n_col - 1)))
        sq_hi = num_v / (den_base * (pi_lo_35 ** (n_col - 1)))
        a_lo, _ = _sqrt_sig_bounds(sq_lo, 35)
        _, a_hi = _sqrt_sig_bounds(sq_hi, 35)
        return a_lo, a_hi

    a_val = Fraction(25, 12)
    c_ub_rec = {1: Fraction(1)}
    q_off = {}
    for n_i in range(2, 11):
        x_n = Fraction(-1, n_i - 1)
        q_n = (2 * (1 - x_n) * (((1 + x_n) / 2) ** 8)) ** (n_i - 1)
        q_off[n_i] = q_n
        _, a_hi_n = _a_n_bounds(n_i, a_val)
        c_ub_rec[n_i] = a_hi_n + q_n * c_ub_rec[n_i - 1]
    assert q_off[2] == 0

    q10_c9 = q_off[10] * c_ub_rec[9]
    assert q10_c9 < Fraction(62, 10 ** 74)

    # Upper bound at u = 223/100 via S_4 >= 4 S_2^2 / N^2
    u_up = Fraction(223, 100)
    assert u_up > a_val
    z_u = ((u_up - a_val) ** 2) * (10 ** 2) / (16 * ak_all[2])
    assert z_u == Fraction(8, 5)
    _, a10_u_hi = _a_n_bounds(10, u_up)
    _, exp_zu_hi = _frac_exp_bounds(z_u, 45, 35)
    c10_hi = a10_u_hi * exp_zu_hi + q10_c9

    # Lower bound at d = 23/10, B = 14/5, K = 33 via exact integer Hermite moments + Jensen
    d_lo = Fraction(23, 10)
    b_cut = Fraction(14, 5)
    k_mom = 33
    assert d_lo > a_val and 0 < b_cut < 3 and b_cut < pi_lo and k_mom >= 2
    moms10 = _hermite_pair_moments(10, k_mom, d_lo)
    assert moms10[0] == Fraction(45)
    assert moms10[1] == Fraction(99, 2) / d_lo
    p_bad = moms10[k_mom] / (b_cut ** (2 * k_mom))
    tail_j = (Fraction(32) * moms10[k_mom]) / ((Fraction(9) ** k_mom) * k_mom * (1 - b_cut * b_cut / 9))
    j_val = (
        (d_lo - a_val) * (moms10[1] - 45 * b_cut * b_cut * p_bad)
        - sum(ak_all[k] * moms10[k] for k in range(2, k_mom))
        - tail_j
    )
    assert 0 < p_bad < 1 and j_val > 0
    a10_d_lo, _ = _a_n_bounds(10, d_lo)
    exp_j_lo, _ = _frac_exp_bounds(j_val, 45, 35)
    c10_lo = a10_d_lo * (1 - p_bad) * exp_j_lo

    assert Fraction(863508, 10 ** 69) <= c10_lo < c10_hi <= Fraction(1677284, 10 ** 69)
    c10_lo_int69 = (c10_lo.numerator * (10 ** 69)) // c10_lo.denominator
    c10_hi_int69 = -((-c10_hi.numerator * (10 ** 69)) // c10_hi.denominator)
    assert c10_lo_int69 == 863508 and c10_hi_int69 == 1677284
    c10_lo_out_str = f"{c10_lo_int69 // 100000}.{c10_lo_int69 % 100000:05d}e-64"
    c10_hi_out_str = f"{c10_hi_int69 // 1000000}.{c10_hi_int69 % 1000000:06d}e-63"
    assert Fraction(c10_lo_out_str) <= c10_lo < c10_hi <= Fraction(c10_hi_out_str)

    log10_lo, _ = _frac_log10_bounds(c10_lo, 25)
    _, log10_hi = _frac_log10_bounds(c10_hi, 25)
    ln10_lo, ln10_hi = _frac_ln_bounds(Fraction(10), 45, 35)
    lead_log10_lo = -(100 * g44_hi) / ln10_lo
    lead_log10_hi = -(100 * g44_lo) / ln10_hi
    assert lead_log10_hi < log10_lo < log10_hi
    log10_lo_s6 = _fmt_frac_dec(log10_lo, 6, "floor")
    log10_hi_s6 = _fmt_frac_dec(log10_hi, 6, "ceil")
    nlog10_lo_s3 = _fmt_frac_dec(-log10_hi, 3, "floor")
    nlog10_hi_s3 = _fmt_frac_dec(-log10_lo, 3, "ceil")
    assert Fraction(nlog10_lo_s3) <= -log10_hi < -log10_lo <= Fraction(nlog10_hi_s3)

    # Section 3B: Pure-Fraction Exact Integer GUE Multi-Trace Wick Recursion (order-4 Taylor remainder)
    # for ultra-tight zero-RNG c_10 bounds + N = 2, 3, 4 exact cross-checks
    def _h_taylor4_ub(c_val, m_trunc=60, digits=40):
        assert 0 <= c_val < m_trunc + 5
        acc = Fraction(0)
        term = Fraction(1, 24)
        for m in range(m_trunc + 1):
            acc += term
            term = term * c_val / (m + 5)
        rem_ub = term / (1 - c_val / (m_trunc + 6))
        return _frac_ceil_grid(acc + rem_ub, digits)

    k_wick_10 = 9
    wick_moms10, mu_w10, v2_w10, v3_w10, v4_w10, memo_w10 = _gue_wick_p4_moments(10, d_lo, ak_all, k_cut=k_wick_10)
    for k_chk in range(1, k_wick_10 + 1):
        assert wick_moms10[k_chk] == moms10[k_chk]
    b0_w10 = ((d_lo - a_val) ** 2) * (10 ** 2) / (16 * ak_all[2])
    assert b0_w10 == Fraction(845, 242)
    t_tail_w10 = sum(ak_all[k] * moms10[k] for k in range(k_wick_10 + 1, k_mom)) + tail_j
    c_cap_w10 = b0_w10 - mu_w10
    assert c_cap_w10 >= 0
    q_poly_w10 = 1 + v2_w10 / 2 + v3_w10 / 6
    assert q_poly_w10 > 0
    h_ub_w10 = _h_taylor4_ub(c_cap_w10, 60, 40)
    assert h_ub_w10 > 0 and v4_w10 > 0
    a10_d_lo_w, a10_d_hi_w = _a_n_bounds(10, d_lo)
    emu_lo_w10, emu_hi_w10 = _frac_exp_signed_bounds(mu_w10, 55, 40)
    _, eb0_hi_w10 = _frac_exp_signed_bounds(b0_w10, 55, 40)
    inner_lo_w10 = emu_lo_w10 * q_poly_w10 - eb0_hi_w10 * (p_bad + t_tail_w10)
    assert inner_lo_w10 > 0
    c10_lo_w = a10_d_lo_w * inner_lo_w10
    c10_hi_w = a10_d_hi_w * emu_hi_w10 * (q_poly_w10 + h_ub_w10 * v4_w10) + q10_c9
    assert c10_lo < c10_lo_w < c10_hi_w < c10_hi

    c10_w_lo_int72 = (c10_lo_w.numerator * (10 ** 72)) // c10_lo_w.denominator
    c10_w_hi_int72 = -((-c10_hi_w.numerator * (10 ** 72)) // c10_hi_w.denominator)
    assert c10_w_lo_int72 == 870403912 and c10_w_hi_int72 == 870534700
    assert Fraction(870403912, 10 ** 72) <= c10_lo_w < c10_hi_w <= Fraction(870534700, 10 ** 72)
    rel_width_w10 = (c10_hi_w - c10_lo_w) / c10_lo_w
    assert rel_width_w10 <= Fraction(1503, 10 ** 7)

    c10_w_lo_out_str8 = f"{c10_w_lo_int72 // 100000000}.{c10_w_lo_int72 % 100000000:08d}e-64"
    c10_w_hi_out_str8 = f"{c10_w_hi_int72 // 100000000}.{c10_w_hi_int72 % 100000000:08d}e-64"
    assert Fraction(c10_w_lo_out_str8) <= c10_lo_w < c10_hi_w <= Fraction(c10_w_hi_out_str8)

    c10_w_lo_int68 = (c10_lo_w.numerator * (10 ** 68)) // c10_lo_w.denominator
    c10_w_hi_int68 = -((-c10_hi_w.numerator * (10 ** 68)) // c10_hi_w.denominator)
    c10_w_lo_mant4 = f"{c10_w_lo_int68 // 10000}.{c10_w_lo_int68 % 10000:04d}"
    c10_w_hi_mant4 = f"{c10_w_hi_int68 // 10000}.{c10_w_hi_int68 % 10000:04d}"
    assert Fraction(c10_w_lo_mant4 + "e-64") <= c10_lo_w < c10_hi_w <= Fraction(c10_w_hi_mant4 + "e-64")

    log10_w_lo, _ = _frac_log10_bounds(c10_lo_w, 25)
    _, log10_w_hi = _frac_log10_bounds(c10_hi_w, 25)
    log10_w_lo_s6 = _fmt_frac_dec(log10_w_lo, 6, "floor")
    log10_w_hi_s6 = _fmt_frac_dec(log10_w_hi, 6, "ceil")
    log10_w_lo_s8 = _fmt_frac_dec(log10_w_lo, 8, "floor")
    log10_w_hi_s8 = _fmt_frac_dec(log10_w_hi, 8, "ceil")
    nlog10_w_lo_s4 = _fmt_frac_dec(-log10_w_hi, 4, "floor")
    nlog10_w_hi_s4 = _fmt_frac_dec(-log10_w_lo, 4, "ceil")
    nlog10_w_lo_s6 = _fmt_frac_dec(-log10_w_hi, 6, "floor")
    nlog10_w_hi_s6 = _fmt_frac_dec(-log10_w_lo, 6, "ceil")
    assert Fraction(nlog10_w_lo_s4) <= -log10_w_hi < -log10_w_lo <= Fraction(nlog10_w_hi_s4)
    assert Fraction(nlog10_w_lo_s6) <= -log10_w_hi < -log10_w_lo <= Fraction(nlog10_w_hi_s6)

    # Cross-check Wick 4th-moment two-sided certification against exact rationals c_2, c_3, c_4
    wick_small_n_xcheck = []
    for n_chk, d_c, k_c, kw_c in (
        (2, Fraction(25, 10), 14, 7),
        (3, Fraction(24, 10), 18, 7),
        (4, Fraction(24, 10), 22, 7),
    ):
        moms_cw = _hermite_pair_moments(n_chk, k_c, d_c)
        wm_c, mu_c, v2_c, v3_c, v4_c, _ = _gue_wick_p4_moments(n_chk, d_c, ak_all, k_cut=kw_c)
        for k_i in range(1, kw_c + 1):
            assert wm_c[k_i] == moms_cw[k_i]
        b0_c = ((d_c - a_val) ** 2) * (n_chk ** 2) / (16 * ak_all[2])
        p_cw = moms_cw[k_c] / (b_cut ** (2 * k_c))
        tail_cw = (Fraction(32) * moms_cw[k_c]) / ((Fraction(9) ** k_c) * k_c * (1 - b_cut * b_cut / 9))
        t_cw = sum(ak_all[k] * moms_cw[k] for k in range(kw_c + 1, k_c)) + tail_cw
        c_cap_c = b0_c - mu_c
        assert c_cap_c >= 0
        q_cw = 1 + v2_c / 2 + v3_c / 6
        assert q_cw > 0
        h_ub_c = _h_taylor4_ub(c_cap_c, 55, 35)
        assert h_ub_c > 0 and v4_c > 0
        an_lo_c, an_hi_c = _a_n_bounds(n_chk, d_c)
        emu_lo_c, emu_hi_c = _frac_exp_signed_bounds(mu_c, 50, 35)
        _, eb0_hi_c = _frac_exp_signed_bounds(b0_c, 50, 35)
        inner_lo_cw = emu_lo_c * q_cw - eb0_hi_c * (p_cw + t_cw)
        assert inner_lo_cw > 0
        c_lo_cw = an_lo_c * inner_lo_cw
        c_hi_cw = an_hi_c * emu_hi_c * (q_cw + h_ub_c * v4_c) + q_off[n_chk] * c_ub_rec[n_chk - 1]
        assert c_lo_cw <= exact_c_map[n_chk] <= c_hi_cw
        wick_small_n_xcheck.append({
            "N": n_chk,
            "d_exact": str(d_c),
            "k_cut": kw_c,
            "K_hermite": k_c,
            "mu_float": _frac_to_float_lo(mu_c),
            "v2_float": _frac_to_float_hi(v2_c),
            "v3_float": float(v3_c),
            "v4_float": _frac_to_float_hi(v4_c),
            "c_lo_float": _frac_to_float_lo(c_lo_cw),
            "c_exact_float": float(exact_c_map[n_chk]),
            "c_hi_float": _frac_to_float_hi(c_hi_cw),
            "rel_width_float": _frac_to_float_hi((c_hi_cw - c_lo_cw) / c_lo_cw),
        })

    c10_wick_bounds = {
        "N": 10,
        "d_exact": str(d_lo),
        "B_cut_exact": str(b_cut),
        "K_hermite": k_mom,
        "k_cut": k_wick_10,
        "B0_exact": str(b0_w10),
        "wick_memo_states": int(memo_w10),
        "mu_float": float(mu_w10),
        "mu_lo_str15": _fmt_frac_dec(mu_w10, 15, "floor"),
        "mu_hi_str15": _fmt_frac_dec(mu_w10, 15, "ceil"),
        "v2_float": float(v2_w10),
        "v2_lo_str15": _fmt_frac_dec(v2_w10, 15, "floor"),
        "v2_hi_str15": _fmt_frac_dec(v2_w10, 15, "ceil"),
        "v3_float": float(v3_w10),
        "v3_lo_str15": _fmt_frac_dec(v3_w10, 15, "floor"),
        "v3_hi_str15": _fmt_frac_dec(v3_w10, 15, "ceil"),
        "v4_float": float(v4_w10),
        "v4_lo_str15": _fmt_frac_dec(v4_w10, 15, "floor"),
        "v4_hi_str15": _fmt_frac_dec(v4_w10, 15, "ceil"),
        "C_cap_float": _frac_to_float_hi(c_cap_w10),
        "Q_poly_float": float(q_poly_w10),
        "h_C_ub_float": _frac_to_float_hi(h_ub_w10),
        "p_bad_float": _frac_to_float_hi(p_bad),
        "T_tail_float": _frac_to_float_hi(t_tail_w10),
        "c10_lo_float": _frac_to_float_lo(c10_lo_w),
        "c10_hi_float": _frac_to_float_hi(c10_hi_w),
        "floor_c10_lo_1e72": int(c10_w_lo_int72),
        "ceil_c10_hi_1e72": int(c10_w_hi_int72),
        "c10_lo_outward_str8": c10_w_lo_out_str8,
        "c10_hi_outward_str8": c10_w_hi_out_str8,
        "c10_lo_mant4": c10_w_lo_mant4,
        "c10_hi_mant4": c10_w_hi_mant4,
        "rel_width_ub_float": _frac_to_float_hi(rel_width_w10),
        "rel_width_ub_sci6": _fmt_frac_sci_ub(rel_width_w10, 6),
        "log10_c10_lo": _frac_to_float_lo(log10_w_lo),
        "log10_c10_hi": _frac_to_float_hi(log10_w_hi),
        "log10_c10_lo_str6": log10_w_lo_s6,
        "log10_c10_hi_str6": log10_w_hi_s6,
        "log10_c10_lo_str8": log10_w_lo_s8,
        "log10_c10_hi_str8": log10_w_hi_s8,
        "neg_log10_c10_lo": _frac_to_float_lo(-log10_w_hi),
        "neg_log10_c10_hi": _frac_to_float_hi(-log10_w_lo),
        "neg_log10_c10_lo_str4": nlog10_w_lo_s4,
        "neg_log10_c10_hi_str4": nlog10_w_hi_s4,
        "neg_log10_c10_lo_str6": nlog10_w_lo_s6,
        "neg_log10_c10_hi_str6": nlog10_w_hi_s6,
        "small_n_crosschecks": wick_small_n_xcheck,
    }

    # Exact N = 2, 3, 4 cross-check against exact rational Weyl/Fourier values c_2, c_3, c_4
    small_n_xcheck = []
    for n_chk, u_c, d_c, k_c in (
        (2, Fraction(22, 10), Fraction(25, 10), 14),
        (3, Fraction(22, 10), Fraction(24, 10), 18),
        (4, Fraction(22, 10), Fraction(24, 10), 22),
    ):
        assert u_c > a_val and d_c > a_val and k_c >= 2
        zu_c = ((u_c - a_val) ** 2) * (n_chk ** 2) / (16 * ak_all[2])
        _, an_u_hi = _a_n_bounds(n_chk, u_c)
        _, ezu_hi = _frac_exp_bounds(zu_c, 40, 30)
        c_hi_c = an_u_hi * ezu_hi + q_off[n_chk] * c_ub_rec[n_chk - 1]
        moms_c = _hermite_pair_moments(n_chk, k_c, d_c)
        pairs_c = n_chk * (n_chk - 1) // 2
        assert moms_c[0] == Fraction(pairs_c)
        p_c = moms_c[k_c] / (b_cut ** (2 * k_c))
        tail_c = (Fraction(32) * moms_c[k_c]) / ((Fraction(9) ** k_c) * k_c * (1 - b_cut * b_cut / 9))
        j_c = (
            (d_c - a_val) * (moms_c[1] - pairs_c * b_cut * b_cut * p_c)
            - sum(ak_all[k] * moms_c[k] for k in range(2, k_c))
            - tail_c
        )
        assert 0 < p_c < 1 and j_c > 0
        an_d_lo, _ = _a_n_bounds(n_chk, d_c)
        ej_lo, _ = _frac_exp_bounds(j_c, 40, 30)
        c_lo_c = an_d_lo * (1 - p_c) * ej_lo
        assert c_lo_c <= exact_c_map[n_chk] <= c_hi_c
        small_n_xcheck.append({
            "N": n_chk,
            "c_lo_float": _frac_to_float_lo(c_lo_c),
            "c_exact_float": float(exact_c_map[n_chk]),
            "c_hi_float": _frac_to_float_hi(c_hi_c),
            "J_float": _frac_to_float_lo(j_c),
            "p_bad_float": _frac_to_float_hi(p_c),
        })

    return {
        "a1_exact": str(ak_all[1]),
        "a2_exact": str(ak_all[2]),
        "candidate_b_exact": str(b_cand),
        "candidate_positivity_sum_float": _frac_to_float_hi(pos_sum),
        "gamma_enclosure_K38": {k: v for k, v in enc_k38.items() if not k.endswith("_frac")},
        "gamma_enclosure_K44": {k: v for k, v in enc_k44.items() if not k.endswith("_frac")},
        "b_star_enclosure_m8_K44": b_star_m8_k44,
        "m16_K103_certification": {k: v for k, v in cert_m16_k103.items() if not k.endswith("_frac")},
        "gamma_rounded_6dp": "1.488057",
        "b_star_rounded_6dp": "0.922613",
        "o1n_rate_constants": o1n_constants,
        "c10_bounds": {
            "u_upper_exact": str(u_up),
            "Z_u_exact": str(z_u),
            "d_lower_exact": str(d_lo),
            "B_cut_exact": str(b_cut),
            "K_hermite": k_mom,
            "hermite_M0_exact": int(moms10[0]),
            "q10_C9_ub_float": _frac_to_float_hi(q10_c9),
            "p_bad_float": _frac_to_float_hi(p_bad),
            "J_lower_float": _frac_to_float_lo(j_val),
            "c10_lo_float": _frac_to_float_lo(c10_lo),
            "c10_hi_float": _frac_to_float_hi(c10_hi),
            "c10_lo_outward_str": c10_lo_out_str,
            "c10_hi_outward_str": c10_hi_out_str,
            "floor_c10_lo_1e69": int(c10_lo_int69),
            "ceil_c10_hi_1e69": int(c10_hi_int69),
            "log10_c10_lo": _frac_to_float_lo(log10_lo),
            "log10_c10_hi": _frac_to_float_hi(log10_hi),
            "log10_c10_lo_str6": log10_lo_s6,
            "log10_c10_hi_str6": log10_hi_s6,
            "neg_log10_c10_lo": _frac_to_float_lo(-log10_hi),
            "neg_log10_c10_hi": _frac_to_float_hi(-log10_lo),
            "neg_log10_c10_lo_str3": nlog10_lo_s3,
            "neg_log10_c10_hi_str3": nlog10_hi_s3,
            "leading_neg_100gamma_over_ln10_lo": _frac_to_float_lo(lead_log10_lo),
            "leading_neg_100gamma_over_ln10_hi": _frac_to_float_hi(lead_log10_hi),
        },
        "c10_wick_4th_order_bounds": c10_wick_bounds,
        "small_n_crosschecks": small_n_xcheck,
    }


def verify_haar_collapse():
    """Exact rational c_2, c_3, c_4, 2D quadrature check, all-N bound, and Coulomb-gas saddle."""
    def comb16(k):
        return math.comb(16, k) if 0 <= k <= 16 else 0

    # Fourier coefficients a_m of f(w) = (2 - w - w^-1) * 2^-16 * (w^{1/2} + w^{-1/2})^16
    a_coeff = {
        m: Fraction(2 * comb16(8 + m) - comb16(7 + m) - comb16(9 + m), 1 << 16)
        for m in range(-9, 10)
    }

    c2 = a_coeff[0] / 2
    c3 = sum(a_coeff[m] ** 3 for m in range(-9, 10)) / 6

    c4 = Fraction(0)
    for m12 in range(-9, 10):
        for m13 in range(-9, 10):
            m14 = -(m12 + m13)
            if -9 <= m14 <= 9:
                for m23 in range(-9, 10):
                    m24 = m12 - m23
                    m34 = m13 + m23
                    if -9 <= m24 <= 9 and -9 <= m34 <= 9:
                        c4 += (
                            a_coeff[m12] * a_coeff[m13] * a_coeff[m14]
                            * a_coeff[m23] * a_coeff[m24] * a_coeff[m34]
                        )
    c4 /= 24

    assert c2 == Fraction(715, 32768)
    assert c3 == Fraction(2616825265, 140737488355328)
    assert c4 == Fraction(7178473955879898243, 9903520314283042199192993792)

    # Cross-check c_3 via exact 2D periodic trapezoidal quadrature (40x40 grid exact for deg <= 36)
    ng = 40
    grid = np.arange(ng, dtype=np.float64) * (2.0 * math.pi / ng)
    t1, t2 = np.meshgrid(grid, grid, indexing="ij")

    def pair_factor(diff):
        h = 0.5 * diff
        return 4.0 * (np.sin(h) ** 2) * (np.cos(h) ** 16)

    integrand_c3 = pair_factor(t1) * pair_factor(t2) * pair_factor(t1 - t2)
    c3_quad = float(np.mean(integrand_c3)) / 6.0
    c3_quad_err = abs(c3_quad - float(c3))
    assert c3_quad_err < 1e-15

    # Unconditional all-N pairwise bound: max 4(1-u)u^8 = 4 * 8^8 / 9^9 at u = 8/9
    pair_max = Fraction(4 * (8 ** 8), 9 ** 9)
    gamma_lb = -0.5 * math.log(float(pair_max))
    assert abs(gamma_lb - 0.87659725) < 1e-7
    for n_col, c_ex in [(2, c2), (3, c3), (4, c4)]:
        ub = (float(pair_max) ** (n_col * (n_col - 1) // 2)) / math.factorial(n_col)
        assert float(c_ex) <= ub

    # Deterministic symmetric Newton Coulomb-gas saddle for M in {40, 80, 160, 240}
    def solve_coulomb_newton(m_pts):
        half_m = m_pts // 2
        x = np.linspace(0.02, 0.85, half_m)
        eye_m = np.eye(m_pts, dtype=np.int64)
        mask = eye_m == 0
        for _ in range(40):
            th = np.concatenate([-x[::-1], x])
            half = 0.5 * (th[:, None] - th[None, :])
            s = np.sin(half[mask])
            c = np.cos(half[mask])
            gmat = np.zeros((m_pts, m_pts), dtype=np.float64)
            gmat[mask] = -0.5 * c / s + 4.0 * s / c
            grad = np.sum(gmat, axis=1)[half_m:]
            if float(np.max(np.abs(grad))) < 1e-12 * m_pts:
                break
            k2 = np.zeros((m_pts, m_pts), dtype=np.float64)
            k2[mask] = 0.25 / (s * s) + 2.0 / (c * c)
            h_full = -k2
            np.fill_diagonal(h_full, np.sum(k2, axis=1))
            h_sym = h_full[half_m:, half_m:] - h_full[half_m:, half_m - 1 :: -1]
            dx = np.linalg.solve(h_sym, grad)
            step = 1.0
            for _ in range(40):
                xn = x - step * dx
                if float(np.min(xn)) > 0.0 and float(np.max(xn)) < math.pi and float(np.min(np.diff(xn))) > 0.0:
                    x = xn
                    break
                step *= 0.5
        th = np.concatenate([-x[::-1], x])
        half = 0.5 * (th[:, None] - th[None, :])
        raw = float(np.sum(
            -np.log(2.0 * np.abs(np.sin(half[mask]))) - 8.0 * np.log(np.abs(np.cos(half[mask])))
        ))
        return {
            "M": m_pts,
            "energy_per_m2": raw / (m_pts * m_pts),
            "energy_per_m_mm1": raw / (m_pts * (m_pts - 1)),
            "arc_endpoint": float(x[-1]),
            "grad_inf_norm": float(np.max(np.abs(grad))) / m_pts,
        }

    saddle_rows = [solve_coulomb_newton(m) for m in (40, 80, 160, 240)]
    ms = np.array([float(r["M"]) for r in saddle_rows])
    e_m2 = np.array([r["energy_per_m2"] for r in saddle_rows])
    a4 = np.column_stack([np.ones(4), np.log(ms) / ms, 1.0 / ms, 1.0 / (ms ** 2)])
    gamma_star_4pt = float(np.linalg.solve(a4, e_m2)[0])
    a3 = np.column_stack([np.ones(3), np.log(ms[1:]) / ms[1:], 1.0 / ms[1:]])
    gamma_star_3pt = float(np.linalg.solve(a3, e_m2[1:])[0])
    assert abs(gamma_star_4pt - 1.48805) < 3e-5
    assert abs(gamma_star_4pt - gamma_star_3pt) < 5e-5

    # Contrast c_N ~ exp(-gamma_* N^2) at N = 10 vs O(1) 10-loop EFT phase
    log10_c10_est = -(gamma_star_4pt * 100.0) / math.log(10.0)
    assert log10_c10_est < -60.0

    # Independent single-arc Chebyshev spectral solver on [-b, b], x = b cos(t), t in [0, pi]:
    # Decompose V(Delta) = -ln|Delta| + K_reg(Delta), where
    #   K_reg(Delta) = -ln(2 sin(|Delta|/2) / |Delta|) - 8 ln(cos(Delta/2))
    # is C^inf on (-pi, pi), and use the exact singular Chebyshev integral
    #   -(1/pi) int_0^pi ln|b cos t - b cos s| cos(2 k s) ds = -ln(b/2) (k=0), cos(2 k t)/(2 k) (k>=1).
    def solve_single_arc_chebyshev(n_q, k_modes):
        t_nodes = (np.arange(n_q, dtype=np.float64) + 0.5) * (math.pi / n_q)
        cos_t = np.cos(t_nodes)
        ks = np.arange(1, k_modes + 1, dtype=np.float64)
        cos_2kt = np.cos(2.0 * t_nodes[:, None] * ks[None, :])  # (n_q, k_modes)

        def k_reg_matrix(b_val):
            diff = b_val * (cos_t[:, None] - cos_t[None, :])
            ad = np.abs(diff)
            small = ad < 1e-7
            safe_ad = np.where(small, 1.0, ad)
            sinc_ratio = np.where(small, 1.0 - (ad * ad) / 24.0, 2.0 * np.sin(0.5 * safe_ad) / safe_ad)
            return -np.log(sinc_ratio) - 8.0 * np.log(np.cos(0.5 * diff))

        def coeffs_for_b(b_val):
            kreg = k_reg_matrix(b_val)
            # v_reg0[i] = (1/n_q) sum_j K_reg(x_i - x_j)
            v_reg0 = np.mean(kreg, axis=1)
            # v_reg_k[i, k] = (1/n_q) sum_j K_reg(x_i - x_j) cos(2 k t_j)
            v_reg_k = (kreg @ cos_2kt) / float(n_q)
            # Project onto cos(2 m t_i) for m = 1..k_modes with factor (2/n_q)
            mat = (2.0 / float(n_q)) * (cos_2kt.T @ v_reg_k) + np.diag(1.0 / (2.0 * ks))
            rhs = -(2.0 / float(n_q)) * (cos_2kt.T @ v_reg0)
            a_vec = np.linalg.solve(mat, rhs)
            return a_vec, v_reg0, v_reg_k

        b_star = float(brentq(lambda b_v: 1.0 + float(np.sum(coeffs_for_b(b_v)[0])), 0.5, 1.3, xtol=1e-14, rtol=1e-14))
        a_star, v_reg0, v_reg_k = coeffs_for_b(b_star)
        # Reconstruct potential V[rho](x_i) on quadrature nodes and check constancy == gamma_star
        v_sing = -math.log(0.5 * b_star) + cos_2kt @ (a_star / (2.0 * ks))
        v_tot = v_sing + v_reg0 + v_reg_k @ a_star
        gamma_cheb = float(np.mean(v_tot))
        pot_resid = float(np.max(np.abs(v_tot - gamma_cheb)))
        # Equilibrium density numerator h(t) = 1 + sum a_k cos(2 k t) >= 0 on (0, pi), vanishing at t = 0, pi
        h_vals = 1.0 + cos_2kt @ a_star
        rho_vals = h_vals / (math.pi * b_star * np.sin(t_nodes))
        # Direct energy integral E[rho] = (1/n_q) sum_i h(t_i) V[rho](x_i)
        energy_int = float(np.mean(h_vals * v_tot))
        assert float(np.min(rho_vals)) > 0.0
        assert abs(energy_int - gamma_cheb) < 1e-12
        return (
            {
                "n_quad": n_q,
                "k_modes": k_modes,
                "b_star": b_star,
                "gamma_star": gamma_cheb,
                "endpoint_sum": float(1.0 + np.sum(a_star)),
                "potential_max_resid": pot_resid,
                "energy_minus_gamma": abs(energy_int - gamma_cheb),
                "min_density": float(np.min(rho_vals)),
            },
            a_star,
        )

    cheb_pairs = [solve_single_arc_chebyshev(nq, km) for nq, km in ((64, 8), (128, 16), (256, 32))]
    cheb_rows = [p[0] for p in cheb_pairs]
    a_star_cheb_256 = cheb_pairs[-1][1]
    b_cheb = cheb_rows[-1]["b_star"]
    g_cheb = cheb_rows[-1]["gamma_star"]
    assert abs(b_cheb - 0.922612972423) < 1e-10
    assert abs(g_cheb - 1.488056684174) < 1e-10
    assert abs(cheb_rows[-1]["b_star"] - cheb_rows[-2]["b_star"]) < 1e-12
    assert abs(cheb_rows[-1]["gamma_star"] - cheb_rows[-2]["gamma_star"]) < 1e-12
    assert cheb_rows[-1]["potential_max_resid"] < 1e-12
    assert abs(g_cheb - gamma_star_4pt) < 2e-5

    # Full-circle kernel Fourier coefficients: V(Delta) = 8 ln 2 + sum_{n>=1} ((1 + 8*(-1)^n)/n) cos(n Delta).
    # Verify numerically via exact singularity-removing quadrature on (0, pi) that odd modes are negative
    # (n=1: -7, n=3: -7/3), proving lack of global convexity on full-circle probability measures.
    # Split [0, pi/2] (u = sqrt(Delta), dDelta = 2 u du) and [pi/2, pi] (u = sqrt(pi - Delta), dDelta = 2 u du).
    fourier_rows = []
    u_half = math.sqrt(0.5 * math.pi)
    for n_harm in range(1, 6):
        coeff_exact = (1.0 + 8.0 * ((-1) ** n_harm)) / float(n_harm)

        def _f_lo(u, nh=n_harm):
            if u == 0.0:
                return 0.0
            d_v = u * u
            v_v = -math.log(2.0 * math.sin(0.5 * d_v)) - 8.0 * math.log(math.cos(0.5 * d_v))
            return 2.0 * u * v_v * math.cos(nh * d_v)

        def _f_hi(u, nh=n_harm):
            if u == 0.0:
                return 0.0
            d_v = math.pi - u * u
            v_v = -math.log(2.0 * math.sin(0.5 * d_v)) - 8.0 * math.log(math.cos(0.5 * d_v))
            return 2.0 * u * v_v * math.cos(nh * d_v)

        i_lo, _ = quad(_f_lo, 0.0, u_half, epsabs=1e-13, epsrel=1e-12, limit=200)
        i_hi, _ = quad(_f_hi, 0.0, u_half, epsabs=1e-13, epsrel=1e-12, limit=200)
        coeff_num = (2.0 / math.pi) * float(i_lo + i_hi)
        err_f = abs(coeff_num - coeff_exact)
        assert err_f < 1e-11
        fourier_rows.append({
            "n": n_harm,
            "exact_coeff": coeff_exact,
            "quad_coeff": coeff_num,
            "abs_err": err_f,
        })
    assert fourier_rows[0]["exact_coeff"] == -7.0 and fourier_rows[0]["quad_coeff"] < -6.999999
    assert abs(fourier_rows[2]["exact_coeff"] - (-7.0 / 3.0)) < 1e-15 and fourier_rows[2]["quad_coeff"] < -2.333333

    # Explicit contrast: c_N -> 0 breaks c_N-normalized absolute bounds while free nonnegative ratio
    # int F / int |F| === 1 is unaffected. Evaluate on N=2, 3 via exact periodic quadrature with
    # F_pos(theta) = prod_{i<j} (1 + 0.35 cos(theta_i - theta_j)) > 0.
    ratio_rows = []
    # N = 2 exact 1D quadrature (40 pts exact for deg <= 38)
    g40 = np.arange(40, dtype=np.float64) * (2.0 * math.pi / 40.0)
    f2_pos = 1.0 + 0.35 * np.cos(g40)
    w2_eff = pair_factor(g40) / 2.0
    num2 = float(np.mean(w2_eff * f2_pos))
    den2 = float(np.mean(w2_eff * np.abs(f2_pos)))
    ratio_rows.append({
        "N": 2,
        "c_N": float(c2),
        "weighted_int_F": num2,
        "free_ratio_intF_over_intAbsF": num2 / den2,
    })
    # N = 3 exact 2D quadrature on (t1, t2) with bounded positive F in [0.65, 1.35]
    obs3_pos = 1.0 + 0.35 * (np.cos(t1) + np.cos(t2) + np.cos(t1 - t2)) / 3.0
    w3_eff = integrand_c3 / 6.0
    num3 = float(np.mean(w3_eff * obs3_pos))
    den3 = float(np.mean(w3_eff * np.abs(obs3_pos)))
    ratio_rows.append({
        "N": 3,
        "c_N": float(c3),
        "weighted_int_F": num3,
        "free_ratio_intF_over_intAbsF": num3 / den3,
    })
    assert ratio_rows[1]["weighted_int_F"] < 1e-3 * ratio_rows[0]["weighted_int_F"]
    assert all(abs(r["free_ratio_intF_over_intAbsF"] - 1.0) < 1e-15 for r in ratio_rows)

    exact_rat_cert = _verify_haar_exact_rational_certifications(
        b_cheb, a_star_cheb_256, {2: c2, 3: c3, 4: c4}
    )

    return {
        "c2_exact": str(c2),
        "c3_exact": str(c3),
        "c4_exact": str(c4),
        "c2_float": float(c2),
        "c3_float": float(c3),
        "c4_float": float(c4),
        "c3_quad_err": c3_quad_err,
        "pair_max_exact": str(pair_max),
        "gamma_lb": gamma_lb,
        "gamma_star_4pt": gamma_star_4pt,
        "gamma_star_3pt": gamma_star_3pt,
        "chebyshev_b_star": b_cheb,
        "chebyshev_gamma_star": g_cheb,
        "chebyshev_single_arc_rows": cheb_rows,
        "full_circle_kernel_fourier": fourier_rows,
        "haar_projection_vs_ratio": ratio_rows,
        "exact_rational_certifications": exact_rat_cert,
        "log10_c10_saddle_est": -(g_cheb * 100.0) / math.log(10.0),
        "saddle_rows": saddle_rows,
    }


# ============================================================================
# Part 2: Uniform-in-Holonomy Planar Momentum & Non-Gaussian Refutation Suite
# ============================================================================

def _planar_momentum_roots(mass, beta, u1, n_fft=65536, k_max=32):
    """Exact Speicher non-crossing planar momentum moments via high-resolution periodic FFT convolution
    on the exact normalized holonomy density rho_{u_1}(theta)."""
    cov_0 = 0.5 * mass / math.tanh(0.5 * beta * mass)
    unif_ub = 2.0 * math.sqrt(cov_0)
    if u1 >= 1.0 - 1e-12:
        # Delta-deconfined holonomy u_1 = 1: exact Wigner semicircle with variance cov_0
        roots = {}
        for k in (1, 8, k_max):
            cat_k = math.comb(2 * k, k) // (k + 1)
            mu_2k = float(cat_k) * (cov_0 ** k)
            roots[k] = mu_2k ** (1.0 / (2 * k))
        return roots[1], roots[8], roots[k_max], unif_ub, cov_0

    theta = np.arange(n_fft, dtype=np.float64) * (2.0 * math.pi / n_fft)
    dtheta = 2.0 * math.pi / float(n_fft)
    if u1 <= 0.5 + 1e-12:
        # Full-circle normalized density rho_{u_1}(theta) = (1 + 2 u_1 cos(theta)) / (2 pi)
        rho = (1.0 + 2.0 * u1 * np.cos(theta)) / (2.0 * math.pi)
    else:
        # Exact GWW single-cut density proportional to |cos(theta/2)| sqrt(max(0, 2(1-u_1) - sin^2(theta/2)))
        s2 = 2.0 * (1.0 - u1)
        sin_half = np.sin(0.5 * theta)
        cos_half = np.abs(np.cos(0.5 * theta))
        rad = np.maximum(0.0, s2 - sin_half * sin_half)
        rho = cos_half * np.sqrt(rad) / (math.pi * s2)

    raw_weights = rho * dtheta
    norm_err = abs(float(np.sum(raw_weights)) - 1.0)
    assert norm_err < 2e-4
    weights = raw_weights / float(np.sum(raw_weights))
    assert abs(float(np.sum(weights * np.cos(theta))) - u1) < 2e-4

    # Periodic Poisson-type planar momentum kernel on uniform grid (peak width ~ beta * mass)
    k_grid = 0.5 * mass * math.sinh(beta * mass) / (math.cosh(beta * mass) - np.cos(theta))
    k_hat = np.fft.rfft(k_grid)

    # Operator-valued semicircle Schwinger-Dyson recursion via periodic FFT convolution:
    # f_0 = 1, h_j(th) = (K * (weights * f_j))(th), f_{j+1} = sum_{r=0}^j h_r * f_{j-r}
    f_arr = np.zeros((k_max + 1, n_fft), dtype=np.float64)
    h_arr = np.zeros((k_max + 1, n_fft), dtype=np.float64)
    f_arr[0] = 1.0
    roots = {}
    for j in range(k_max):
        h_arr[j] = np.fft.irfft(k_hat * np.fft.rfft(weights * f_arr[j]), n=n_fft)
        f_arr[j + 1] = np.sum(h_arr[: j + 1] * f_arr[j::-1], axis=0)
        if j + 1 in (1, 8, k_max):
            mu = float(np.sum(weights * f_arr[j + 1]))
            roots[j + 1] = mu ** (1.0 / (2 * (j + 1)))
    row_max = float(np.max(h_arr[0]))
    assert row_max <= cov_0 + 1e-10
    assert roots[k_max] <= unif_ub + 1e-10
    return roots[1], roots[8], roots[k_max], unif_ub, row_max


def verify_uniform_holonomy_planar_momentum():
    """Verify uniform-in-holonomy Gaussian planar momentum bound via 65536-pt FFT convolution
    (cross-checked against 16384-pt FFT and exact u_1=0 Catalan semicircle)."""
    beta = 1.0
    lam = 1.0
    # Self-consistent 1-loop 9D YM thermal mass gap at Omega = 0: m^3 = 4 * lam * coth(beta * m / 2)
    lo_m, hi_m = 0.5, 5.0
    for _ in range(80):
        mid = 0.5 * (lo_m + hi_m)
        if mid ** 3 > 4.0 * lam / math.tanh(0.5 * beta * mid):
            hi_m = mid
        else:
            lo_m = mid
    m_sc = 0.5 * (lo_m + hi_m)

    u1_list = [0.0, 0.5, 0.75, 0.90, 0.99, 1.0]
    regimes = {}
    max_fft_conv_diff = 0.0
    for label, mass in [("free_small_omega_001", 0.01), ("self_consistent_9d_ym", m_sc)]:
        rows = []
        for u1 in u1_list:
            r1, r8, r32, ub, row_max = _planar_momentum_roots(mass, beta, u1, n_fft=65536, k_max=32)
            r1_c, r8_c, r32_c, _, _ = _planar_momentum_roots(mass, beta, u1, n_fft=16384, k_max=32)
            fft_diff = max(abs(r1 - r1_c), abs(r8 - r8_c), abs(r32 - r32_c))
            max_fft_conv_diff = max(max_fft_conv_diff, fft_diff)
            assert fft_diff < 2e-6, f"FFT convergence diff too large at m={mass}, u1={u1}: {fft_diff}"
            rows.append({
                "u1": u1,
                "r1": r1,
                "r8": r8,
                "r32": r32,
                "row_max": row_max,
                "uniform_ub": ub,
                "fft_65536_vs_16384_max_diff": fft_diff,
            })
        # Verify monotonicity in u_1 and boundedness below uniform_ub
        for idx in range(len(rows) - 1):
            assert rows[idx]["r32"] <= rows[idx + 1]["r32"] + 1e-9
        # Independent exact analytic Catalan semicircle check at u_1 = 0:
        # int K(theta - theta') dtheta'/(2 pi) = m/2 => mu_{2k} = C_k * (m/2)^k
        cat_exact = {}
        cat_errs = {}
        for k_ord, key in ((1, "r1"), (8, "r8"), (32, "r32")):
            cat_k = math.comb(2 * k_ord, k_ord) // (k_ord + 1)
            r_ex = (float(cat_k) ** (1.0 / (2.0 * k_ord))) * math.sqrt(0.5 * mass)
            cat_exact[key] = r_ex
            cat_errs[key] = abs(rows[0][key] - r_ex)
            assert cat_errs[key] < 1e-6, f"Catalan u1=0 mismatch at m={mass}, k={k_ord}: {cat_errs[key]}"
        regimes[label] = {
            "mass": mass,
            "uniform_ub": rows[0]["uniform_ub"],
            "uniform_ub_str5": _fmt_frac_dec(Fraction(rows[0]["uniform_ub"]), 5, "ceil"),
            "u1_0_catalan_exact": cat_exact,
            "u1_0_catalan_abs_err": cat_errs,
            "rows": rows,
        }

    # Check exact Catalan semicircle reference numbers at m = 0.01, u_1 = 0 and high-T uniform bound -> 2.0
    m001_u0 = regimes["free_small_omega_001"]["rows"][0]
    assert abs(m001_u0["r1"] - 0.07071068) < 1e-7
    assert abs(m001_u0["r8"] - 0.11135084) < 1e-7
    assert abs(m001_u0["r32"] - 0.12915724) < 1e-7
    assert abs(regimes["free_small_omega_001"]["uniform_ub"] - 2.0) < 1e-4
    # Confirm self-consistent m ~ 1.7785 endpoints match 0.94300..2.03301 (u_1=0..0.99) and 2.04270 (u_1=1.0)
    msc_rows = regimes["self_consistent_9d_ym"]["rows"]
    assert abs(msc_rows[0]["r1"] - 0.94300) < 1e-4
    assert abs(msc_rows[-2]["r32"] - 2.03301) < 1e-4
    assert abs(msc_rows[-1]["r32"] - 2.04270) < 1e-4
    regimes["max_fft_65536_vs_16384_diff"] = max_fft_conv_diff
    return regimes


def verify_quartic_1d_non_gaussian():
    """Exact Fock diagonalization of 1D quartic anharmonic oscillator H = 0.5 P^2 + X^4 at beta = 4."""
    def solve_fock(n_fock, beta=4.0, w0=2.0):
        idx = np.arange(n_fock - 1, dtype=np.float64)
        s = np.sqrt((idx + 1.0) / 2.0)
        x_op = (np.diag(s, 1) + np.diag(s, -1)) / math.sqrt(w0)
        p_op = 1j * math.sqrt(w0) * (np.diag(s, -1) - np.diag(s, 1))
        h_op = 0.5 * (p_op @ p_op) + (x_op @ x_op @ x_op @ x_op)
        evals, evecs = eigh(h_op)
        w = np.exp(-beta * (evals - evals[0]))
        w /= float(np.sum(w))
        p_eig = evecs.conj().T @ p_op @ evecs
        p2 = p_eig @ p_eig
        pk = np.eye(n_fock, dtype=np.complex128)
        moms = []
        for _ in range(8):
            pk = pk @ p2
            moms.append(float(np.real(np.sum(w * np.diag(pk)))))
        return float(evals[0]), moms

    e0_120, moms_120 = solve_fock(120, beta=4.0)
    e0_100, moms_100 = solve_fock(100, beta=4.0)
    conv_err = max(abs(a - b) / abs(a) for a, b in zip(moms_120, moms_100))
    assert conv_err < 1e-10

    m2 = moms_120[0]
    kappa4_std = moms_120[1] / (m2 * m2) - 3.0
    gauss_ratios = [
        moms_120[k - 1] / (float(math.prod(range(1, 2 * k, 2))) * (m2 ** k))
        for k in range(1, 9)
    ]
    assert kappa4_std < -0.15
    assert gauss_ratios[1] < 1.0 and gauss_ratios[2] < 1.0
    assert gauss_ratios[3] > 1.0 and gauss_ratios[7] > 10.0

    return {
        "beta": 4.0,
        "e0": e0_120,
        "fock_100_vs_120_max_rel_err": conv_err,
        "mu2": m2,
        "kappa4_std": kappa4_std,
        "gauss_ratios_k1_to_8": gauss_ratios,
        "carleman_inv_roots": [m ** (-1.0 / (2 * k)) for k, m in enumerate(moms_120, start=1)],
    }


def _wigner_3j(j1, j2, j3, m1, m2, m3):
    if m1 + m2 + m3 != 0 or abs(m1) > j1 or abs(m2) > j2 or abs(m3) > j3:
        return 0.0
    if j3 < abs(j1 - j2) or j3 > j1 + j2:
        return 0.0
    f = math.factorial
    tri = f(j1 + j2 - j3) * f(j1 - j2 + j3) * f(-j1 + j2 + j3) / f(j1 + j2 + j3 + 1)
    pref = math.sqrt(tri * f(j1 + m1) * f(j1 - m1) * f(j2 + m2) * f(j2 - m2) * f(j3 + m3) * f(j3 - m3))
    kmin = max(0, j2 - j3 - m1, j1 - j3 + m2)
    kmax = min(j1 + j2 - j3, j1 - m1, j2 + m2)
    s = sum(
        ((-1) ** k)
        / (
            f(k) * f(j1 + j2 - j3 - k) * f(j1 - m1 - k) * f(j2 + m2 - k)
            * f(j3 - j2 + m1 + k) * f(j3 - j1 - m2 + k)
        )
        for k in range(kmin, kmax + 1)
    )
    return ((-1) ** (j1 - j2 - m3)) * pref * s


def _wigner_6j(j1, j2, j3, j4, j5, j6):
    f = math.factorial

    def tri(a, b, c):
        if c < abs(a - b) or c > a + b:
            return 0.0
        return math.sqrt(f(a + b - c) * f(a - b + c) * f(-a + b + c) / f(a + b + c + 1))

    d = tri(j1, j2, j3) * tri(j1, j5, j6) * tri(j4, j2, j6) * tri(j4, j5, j3)
    if d == 0.0:
        return 0.0
    tmin = max(j1 + j2 + j3, j1 + j5 + j6, j4 + j2 + j6, j4 + j5 + j3)
    tmax = min(j1 + j2 + j4 + j5, j2 + j3 + j5 + j6, j3 + j1 + j6 + j4)
    s = sum(
        ((-1) ** t) * f(t + 1)
        / (
            f(t - j1 - j2 - j3) * f(t - j1 - j5 - j6) * f(t - j4 - j2 - j6) * f(t - j4 - j5 - j3)
            * f(j1 + j2 + j4 + j5 - t) * f(j2 + j3 + j5 + j6 - t) * f(j3 + j1 + j6 + j4 - t)
        )
        for t in range(tmin, tmax + 1)
    )
    return d * s


def _ang_sin2(l1p, l2p, l1, l2, j_tot):
    diag_t = 1.0 if (l1p == l1 and l2p == l2) else 0.0
    c2_1 = ((-1) ** l1p) * math.sqrt((2 * l1p + 1) * (2 * l1 + 1)) * _wigner_3j(l1p, 2, l1, 0, 0, 0)
    c2_2 = ((-1) ** l2p) * math.sqrt((2 * l2p + 1) * (2 * l2 + 1)) * _wigner_3j(l2p, 2, l2, 0, 0, 0)
    p2_val = ((-1) ** (l1 + l2p + j_tot)) * _wigner_6j(l1p, l2p, j_tot, l2, l1, 2) * c2_1 * c2_2
    return (2.0 / 3.0) * (diag_t - p2_val)


def _r2_radial_elem(n_p, l_p, n, l_q, w0):
    if l_p == l_q:
        if n_p == n:
            return (2 * n + l_q + 1.5) / w0
        if n_p == n + 1:
            return -math.sqrt((n + 1.0) * (n + l_q + 1.5)) / w0
        if n_p == n - 1:
            return -math.sqrt(float(n) * (n + l_q + 0.5)) / w0
        return 0.0
    if l_p == l_q + 2:
        if n_p == n:
            return math.sqrt((n + l_q + 1.5) * (n + l_q + 2.5)) / w0
        if n_p == n - 1:
            return -2.0 * math.sqrt(float(n) * (n + l_q + 1.5)) / w0
        if n_p == n - 2:
            return math.sqrt(float(n) * (n - 1.0)) / w0
        return 0.0
    if l_p == l_q - 2:
        return _r2_radial_elem(n, l_q, n_p, l_p, w0)
    return 0.0


def verify_d2_su2_ym_exact_diag():
    """Exact diagonalization of interacting D=2 bosonic SU(2) YM MQM (singlet vs ungauged)."""
    # Verify Racah 6j angular sin^2 at J=0 against Gauss-Legendre quadrature
    u_gl, w_gl = np.polynomial.legendre.leggauss(20)
    max_ang_err = 0.0
    for l1 in range(4):
        for l2 in range(4):
            p_l1 = np.polynomial.legendre.legval(u_gl, [0] * l1 + [1])
            p_l2 = np.polynomial.legendre.legval(u_gl, [0] * l2 + [1])
            quad_v = 0.5 * math.sqrt((2 * l1 + 1) * (2 * l2 + 1)) * float(np.sum(w_gl * (1.0 - u_gl ** 2) * p_l1 * p_l2))
            max_ang_err = max(max_ang_err, abs(quad_v - _ang_sin2(l1, l1, l2, l2, 0)))
    assert max_ang_err < 1e-13

    def solve_su2(omega, g2=0.5, beta=2.0, n_cut=10, j_max=5):
        w0 = max(omega, 1.35)
        nmax_rad = n_cut // 2 + 2
        p2_cache = {}
        p2k_cache = {}
        for l_q in range(n_cut + 2):
            nb = nmax_rad + 8
            ns = np.arange(nb, dtype=np.float64)
            off = np.sqrt((ns[:-1] + 1.0) * (ns[:-1] + l_q + 1.5)) * w0
            p2_big = np.diag((2 * ns + l_q + 1.5) * w0) + np.diag(off, 1) + np.diag(off, -1)
            p2_cache[l_q] = p2_big[:nmax_rad, :nmax_rad].copy()
            cur = np.eye(nb, dtype=np.float64)
            p2k_cache[l_q] = []
            for _ in range(6):
                cur = cur @ p2_big
                p2k_cache[l_q].append(cur[:nmax_rad, :nmax_rad].copy())

        sectors = []
        for j_tot in range(j_max + 1):
            for par in (0, 1):
                basis = []
                for l1 in range(n_cut + 1):
                    for l2 in range(n_cut + 1 - l1):
                        if (l1 + l2) % 2 != par:
                            continue
                        if not (abs(l1 - l2) <= j_tot <= l1 + l2):
                            continue
                        rem = n_cut - l1 - l2
                        for n1 in range(rem // 2 + 1):
                            for n2 in range((rem - 2 * n1) // 2 + 1):
                                basis.append((n1, l1, n2, l2))
                dim = len(basis)
                if dim == 0:
                    continue
                h_mat = np.zeros((dim, dim), dtype=np.float64)
                for i, (n1, l1, n2, l2) in enumerate(basis):
                    for j in range(i, dim):
                        m1, k1, m2, k2 = basis[j]
                        val = 0.0
                        if l1 == k1 and l2 == k2:
                            if n2 == m2:
                                val += 0.5 * p2_cache[l1][n1, m1] + 0.5 * (omega ** 2) * _r2_radial_elem(n1, l1, m1, k1, w0)
                            if n1 == m1:
                                val += 0.5 * p2_cache[l2][n2, m2] + 0.5 * (omega ** 2) * _r2_radial_elem(n2, l2, m2, k2, w0)
                        if abs(l1 - k1) in (0, 2) and abs(l2 - k2) in (0, 2):
                            r1v = _r2_radial_elem(n1, l1, m1, k1, w0)
                            if r1v != 0.0:
                                r2v = _r2_radial_elem(n2, l2, m2, k2, w0)
                                if r2v != 0.0:
                                    val += 0.5 * g2 * r1v * r2v * _ang_sin2(l1, l2, k1, k2, j_tot)
                        h_mat[i, j] = h_mat[j, i] = val
                evals, evecs = eigh(h_mat)
                groups = {}
                for idx, (n1, l1, n2, l2) in enumerate(basis):
                    groups.setdefault((l1, n2, l2), []).append((idx, n1))
                moms = np.zeros((dim, 6), dtype=np.float64)
                for k_idx in range(6):
                    scale = 0.25 ** (k_idx + 1)
                    for (l1, _, _), items in groups.items():
                        idxs = [it[0] for it in items]
                        n1s = [it[1] for it in items]
                        sub_op = p2k_cache[l1][k_idx][np.ix_(n1s, n1s)] * scale
                        v_sub = evecs[idxs, :]
                        moms[:, k_idx] += np.sum(v_sub * (sub_op @ v_sub), axis=0)
                sectors.append((j_tot, evals, moms))

        def summarize(j_filter):
            e0 = min(float(ev[0]) for j_t, ev, _ in sectors if j_filter(j_t))
            z_sum = 0.0
            m_acc = np.zeros(6, dtype=np.float64)
            for j_t, ev, moms in sectors:
                if not j_filter(j_t):
                    continue
                w = (2 * j_t + 1) * np.exp(-beta * (ev - e0))
                z_sum += float(np.sum(w))
                m_acc += w @ moms
            m_acc /= z_sum
            # 1D component excess kurtosis = (9/5) * (mu_4 / mu_2^2) - 3
            k4_comp = (9.0 / 5.0) * m_acc[1] / (m_acc[0] ** 2) - 3.0
            g3_ratios = [
                float(m_acc[k] / (math.prod((2 * j + 3) / 3.0 for j in range(k + 1)) * (m_acc[0] ** (k + 1))))
                for k in range(6)
            ]
            carleman = [float(m_acc[k] ** (-1.0 / (2 * (k + 1)))) for k in range(6)]
            return {
                "e0": e0,
                "mu_2k": [float(x) for x in m_acc],
                "kappa4_1d_component": float(k4_comp),
                "gauss3d_ratios": g3_ratios,
                "carleman_inv_roots": carleman,
            }

        return summarize(lambda j_t: j_t == 0), summarize(lambda j_t: j_t >= 0)

    # Basis-cutoff convergence audit at Omega = 0.2 (n_cut = 12 vs 14 for singlet across E0, mu2, kappa4, mu12/G3 & raw mu12)
    s12_02, _ = solve_su2(0.2, n_cut=12, j_max=0)
    s14_02, _ = solve_su2(0.2, n_cut=14, j_max=0)
    e0_conv_rel = abs(s14_02["e0"] - s12_02["e0"]) / abs(s14_02["e0"])
    mu2_conv_rel = abs(s14_02["mu_2k"][0] - s12_02["mu_2k"][0]) / abs(s14_02["mu_2k"][0])
    k4_conv_rel = abs(s14_02["kappa4_1d_component"] - s12_02["kappa4_1d_component"]) / abs(s14_02["kappa4_1d_component"])
    mu12_conv_rel = abs(s14_02["gauss3d_ratios"][5] - s12_02["gauss3d_ratios"][5]) / abs(s14_02["gauss3d_ratios"][5])
    raw_mu12_conv_rel = abs(s14_02["mu_2k"][5] - s12_02["mu_2k"][5]) / abs(s14_02["mu_2k"][5])
    assert e0_conv_rel < 5e-3
    assert mu2_conv_rel < 2e-2
    assert k4_conv_rel < 5e-2
    assert mu12_conv_rel < 1e-1
    assert raw_mu12_conv_rel < 1e-1
    assert abs(mu12_conv_rel - 0.048609) < 1e-5
    assert abs(raw_mu12_conv_rel - 0.066150) < 1e-5

    rows = []
    for om in (0.5, 0.2, 0.05):
        sing12, _ = solve_su2(om, g2=0.5, beta=2.0, n_cut=12, j_max=0)
        _, ung = solve_su2(om, g2=0.5, beta=2.0, n_cut=10, j_max=5)
        assert sing12["kappa4_1d_component"] > 0.2
        assert ung["kappa4_1d_component"] > 0.05
        assert sing12["gauss3d_ratios"][5] > 4.5
        rows.append({"omega": om, "singlet_u1_0": sing12, "ungauged_u1_1": ung})

    # Verify non-Gaussianity intensifies monotonically as Omega -> 0+
    assert rows[2]["singlet_u1_0"]["kappa4_1d_component"] > rows[0]["singlet_u1_0"]["kappa4_1d_component"]
    assert rows[2]["ungauged_u1_1"]["kappa4_1d_component"] > rows[0]["ungauged_u1_1"]["kappa4_1d_component"]
    return {
        "hamiltonian_spec": "H = 1/2 sum Tr(P_I^2 + Omega^2 X_I^2) - (g^2/4) Tr([X_1, X_2]^2)",
        "coupling_spec": {"D": 2, "N": 2, "lambda": 1.0, "g2": 0.5, "beta": 2.0, "w0": 1.35},
        "truncation_spec": {"singlet": {"n_cut": 12, "J_max": 0}, "ungauged": {"n_cut": 10, "J_max": 5}},
        "racah_6j_max_err": max_ang_err,
        "singlet_ncut12_vs_14_e0_rel": e0_conv_rel,
        "singlet_ncut12_vs_14_mu2_rel": mu2_conv_rel,
        "singlet_ncut12_vs_14_k4_rel": k4_conv_rel,
        "singlet_ncut12_vs_14_mu12_rel": mu12_conv_rel,
        "singlet_ncut12_vs_14_mu12_over_g3_rel": mu12_conv_rel,
        "singlet_ncut12_vs_14_raw_mu12_rel": raw_mu12_conv_rel,
        "omega_sweep": rows,
    }


def verify_d2_sun_ym_hmc_raoblackwell(su2_ed_ungauged_02=None):
    """Deterministic seeded Fourier-accelerated Rao-Blackwellized Euclidean HMC of D=2
    bosonic SU(N) YM (N = 2, 4, 6, 8) at deconfined GWW holonomy u_1 = 0.75 and u_1 = 1.0."""
    def gww_angles(n_col, u1):
        if u1 >= 1.0 - 1e-12:
            return np.zeros(n_col, dtype=np.float64)
        s = math.sqrt(2.0 * (1.0 - u1))
        ths = []
        for k in range(n_col):
            q = (k + 0.5) / n_col
            lo, hi = -0.5 * math.pi, 0.5 * math.pi
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                if 0.5 + (mid + math.sin(mid) * math.cos(mid)) / math.pi < q:
                    lo = mid
                else:
                    hi = mid
            ths.append(2.0 * math.asin(s * math.sin(0.5 * (lo + hi))))
        return np.array(ths, dtype=np.float64)

    def run_fahmc(
        n_col,
        u1,
        omega=0.2,
        lam=1.0,
        beta=2.0,
        n_tau=16,
        n_therm=150,
        n_meas=320,
        n_skip=1,
        seed=100,
        m_acc=1.0,
        dt_lf=0.22,
        n_leap=6,
        g2_override=None,
    ):
        rng = np.random.default_rng(seed)
        a_step = beta / n_tau
        g2 = (lam / n_col) if g2_override is None else g2_override
        ths = gww_angles(n_col, u1)
        dth = ths[:, None] - ths[None, :]
        phase = np.exp(1j * dth)
        phase_c = phase.conj()

        # Twisted-BC shifted FFT diagonalization of the Euclidean kinetic operator:
        # x_tilde[tau] = exp(-i tau dth / N_t) * x[tau] is periodic and preserves Hermiticity & tracelessness.
        taus = np.arange(n_tau, dtype=np.float64)[:, None, None]
        ks = np.arange(n_tau, dtype=np.float64)[:, None, None]
        twist_fwd = np.exp(-1j * taus * dth[None, :, :] / n_tau)
        twist_bwd = twist_fwd.conj()
        mass_eig = (
            (4.0 / a_step) * (np.sin((2.0 * math.pi * ks + dth[None, :, :]) / (2.0 * n_tau)) ** 2)
            + a_step * (m_acc ** 2)
        )
        inv_mass_eig = 1.0 / mass_eig
        sqrt_mass_eig = np.sqrt(mass_eig)

        t_gen = np.zeros((n_col, n_col), dtype=np.complex128)
        t_gen[0, 0] = 1.0 / math.sqrt(2.0)
        t_gen[1, 1] = -1.0 / math.sqrt(2.0)
        eye_n = np.eye(n_col, dtype=np.complex128)[None, :, :]
        c_t = (np.arange(n_tau, dtype=np.float64) + 0.5) / n_tau

        def proj(x_arr):
            x_h = 0.5 * (x_arr + x_arr.conj().swapaxes(-1, -2))
            tr = np.trace(x_h, axis1=-2, axis2=-1) / n_col
            return x_h - tr[:, None, None] * eye_n

        def apply_mass_op(arr, eig_op):
            arr_hat = np.fft.fft(arr * twist_fwd, axis=0, norm="ortho")
            out = np.fft.ifft(arr_hat * eig_op, axis=0, norm="ortho") * twist_bwd
            return proj(out)

        # Verify exact invertibility M^{-1} M = I on su(N)
        z_chk = proj(rng.normal(size=(n_tau, n_col, n_col)) + 1j * rng.normal(size=(n_tau, n_col, n_col)))
        m_inv_err = float(np.max(np.abs(apply_mass_op(apply_mass_op(z_chk, mass_eig), inv_mass_eig) - z_chk)))
        assert m_inv_err < 1e-13

        def action_and_grad(x1, x2):
            x1_n = np.roll(x1, -1, axis=0)
            x1_n[-1] = x1[0] * phase
            x1_p = np.roll(x1, 1, axis=0)
            x1_p[0] = x1[-1] * phase_c
            x2_n = np.roll(x2, -1, axis=0)
            x2_n[-1] = x2[0] * phase
            x2_p = np.roll(x2, 1, axis=0)
            x2_p[0] = x2[-1] * phase_c
            s_kin = (0.5 / a_step) * float(np.sum(np.abs(x1_n - x1) ** 2) + np.sum(np.abs(x2_n - x2) ** 2))
            comm = x1 @ x2 - x2 @ x1
            s_ym = (0.25 * a_step * g2) * float(np.sum(np.abs(comm) ** 2))
            s_om = (0.5 * a_step * omega * omega) * float(np.sum(np.abs(x1) ** 2) + np.sum(np.abs(x2) ** 2))
            g1 = (
                (1.0 / a_step) * (2.0 * x1 - x1_n - x1_p)
                + (a_step * omega * omega) * x1
                + (0.5 * a_step * g2) * (comm @ x2 - x2 @ comm)
            )
            g2_mat = (
                (1.0 / a_step) * (2.0 * x2 - x2_n - x2_p)
                + (a_step * omega * omega) * x2
                - (0.5 * a_step * g2) * (comm @ x1 - x1 @ comm)
            )
            return s_kin + s_ym + s_om, proj(g1), proj(g2_mat)

        def apply_q(v_arr, x2):
            v_n = np.roll(v_arr, -1, axis=0)
            v_n[-1] = v_arr[0] * phase
            v_p = np.roll(v_arr, 1, axis=0)
            v_p[0] = v_arr[-1] * phase_c
            cv = v_arr @ x2 - x2 @ v_arr
            out = (
                (1.0 / a_step) * (2.0 * v_arr - v_n - v_p)
                + (a_step * omega * omega) * v_arr
                + (0.5 * a_step * g2) * (cv @ x2 - x2 @ cv)
            )
            return proj(out)

        def cond_var_t(x2):
            comm_tx2 = t_gen[None, :, :] @ x2 - x2 @ t_gen[None, :, :]
            a2_val = a_step * float(np.sum(
                (c_t ** 2) * (0.5 * g2 * np.sum(np.abs(comm_tx2) ** 2, axis=(-1, -2)) + omega * omega)
            ))
            rhs = proj(
                (-a_step * c_t)[:, None, None]
                * (0.5 * g2 * (comm_tx2 @ x2 - x2 @ comm_tx2) + (omega * omega) * t_gen[None, :, :])
            )
            z_sol = np.zeros_like(rhs)
            res = rhs.copy()
            p_dir = res.copy()
            rsold = float(np.sum(np.abs(res) ** 2))
            if rsold < 1e-30:
                return (1.0 / beta) + a2_val
            for _ in range(120):
                ap = apply_q(p_dir, x2)
                pap = float(np.real(np.sum(p_dir.conj() * ap)))
                alpha = rsold / pap
                z_sol = z_sol + alpha * p_dir
                res = res - alpha * ap
                rsnew = float(np.sum(np.abs(res) ** 2))
                if rsnew < 1e-22 * rsold:
                    break
                p_dir = res + (rsnew / rsold) * p_dir
                rsold = rsnew
            return (1.0 / beta) + a2_val - float(np.real(np.sum(rhs.conj() * z_sol)))

        if g2 == 0.0:
            x2_zero = np.zeros((n_tau, n_col, n_col), dtype=np.complex128)
            return {"free_ho_cond_var": cond_var_t(x2_zero)}

        def kin_energy(p1, p2):
            ip1 = apply_mass_op(p1, inv_mass_eig)
            ip2 = apply_mass_op(p2, inv_mass_eig)
            return 0.5 * float(np.real(np.sum(p1.conj() * ip1) + np.sum(p2.conj() * ip2)))

        x1 = proj((rng.normal(size=(n_tau, n_col, n_col)) + 1j * rng.normal(size=(n_tau, n_col, n_col))) * 0.25)
        x2 = proj((rng.normal(size=(n_tau, n_col, n_col)) + 1j * rng.normal(size=(n_tau, n_col, n_col))) * 0.25)
        acc = 0
        tot = 0
        sig2_samples = []
        for step in range(n_therm + n_meas * n_skip):
            eta1 = proj(rng.normal(size=(n_tau, n_col, n_col)) + 1j * rng.normal(size=(n_tau, n_col, n_col)))
            eta2 = proj(rng.normal(size=(n_tau, n_col, n_col)) + 1j * rng.normal(size=(n_tau, n_col, n_col)))
            p1 = apply_mass_op(eta1, sqrt_mass_eig)
            p2 = apply_mass_op(eta2, sqrt_mass_eig)
            s0, g1, g2_m = action_and_grad(x1, x2)
            h0 = s0 + kin_energy(p1, p2)
            x1t, x2t = x1.copy(), x2.copy()
            p1t = p1 - 0.5 * dt_lf * g1
            p2t = p2 - 0.5 * dt_lf * g2_m
            for lf in range(n_leap):
                x1t = x1t + dt_lf * apply_mass_op(p1t, inv_mass_eig)
                x2t = x2t + dt_lf * apply_mass_op(p2t, inv_mass_eig)
                s1, g1, g2_m = action_and_grad(x1t, x2t)
                if lf < n_leap - 1:
                    p1t = p1t - dt_lf * g1
                    p2t = p2t - dt_lf * g2_m
            p1t = p1t - 0.5 * dt_lf * g1
            p2t = p2t - 0.5 * dt_lf * g2_m
            h1 = s1 + kin_energy(p1t, p2t)
            tot += 1
            if math.log(rng.random()) < h0 - h1:
                x1, x2 = x1t, x2t
                acc += 1
            if step >= n_therm and (step - n_therm) % n_skip == 0:
                sig2_samples.append(cond_var_t(x2))

        arr = np.array(sig2_samples, dtype=np.float64)
        mean_s2 = float(np.mean(arr))
        var_s2 = float(np.var(arr, ddof=1))
        k4_std = 3.0 * var_s2 / (mean_s2 * mean_s2)

        # Integrated autocorrelation times (initial positive sequence) for S, (S - S_bar)^2, and linearized kappa_4 ratio
        def ips_tau_int(series):
            cen = series - float(np.mean(series))
            c0_v = float(np.mean(cen ** 2))
            t_int = 0.5
            l1 = 0.0
            for lag in range(1, min(40, len(series) // 4)):
                rho_v = float(np.mean(cen[:-lag] * cen[lag:])) / c0_v if c0_v > 0.0 else 0.0
                if lag == 1:
                    l1 = rho_v
                if rho_v <= 0.0:
                    break
                t_int += rho_v
            return t_int, l1

        tau_int, lag1_acf = ips_tau_int(arr)
        sq_centered_series = (arr - mean_s2) ** 2
        tau_int_sq_centered, lag1_acf_sq_centered = ips_tau_int(sq_centered_series)
        # Delta-method linearized ratio observable for kappa_4 = 3*v/mu^2:
        # g_lin(S) = (S - mu)^2 - v - (2*v/mu)*(S - mu)
        lin_k4_series = sq_centered_series - var_s2 - (2.0 * var_s2 / mean_s2) * (arr - mean_s2)
        tau_int_k4_lin, lag1_acf_k4_lin = ips_tau_int(lin_k4_series)
        realized_mean_cos = float(np.mean(np.cos(ths)))

        n_blk = 10
        bsz = len(arr) // n_blk
        j_m2 = []
        j_k4 = []
        for b in range(n_blk):
            sub = np.delete(arr[: n_blk * bsz], slice(b * bsz, (b + 1) * bsz))
            m_b = float(np.mean(sub))
            v_b = float(np.var(sub, ddof=1))
            j_m2.append(m_b)
            j_k4.append(3.0 * v_b / (m_b * m_b))
        se_m2 = math.sqrt((n_blk - 1) / n_blk * float(np.sum((np.array(j_m2) - np.mean(j_m2)) ** 2)))
        se_k4 = math.sqrt((n_blk - 1) / n_blk * float(np.sum((np.array(j_k4) - np.mean(j_k4)) ** 2)))
        return {
            "N": n_col,
            "u1": u1,
            "realized_mean_cos": realized_mean_cos,
            "acceptance": acc / tot,
            "lag1_acf": lag1_acf,
            "tau_int": tau_int,
            "tau_int_S": tau_int,
            "lag1_acf_sq_centered": lag1_acf_sq_centered,
            "tau_int_sq_centered": tau_int_sq_centered,
            "lag1_acf_k4_linearized": lag1_acf_k4_lin,
            "tau_int_k4_linearized": tau_int_k4_lin,
            "mean_pT2": mean_s2,
            "se_pT2": se_m2,
            "kappa4_std": k4_std,
            "se_kappa4": se_k4,
            "n2_times_kappa4": (n_col ** 2) * k4_std,
            "se_n2_times_kappa4": (n_col ** 2) * se_k4,
        }

    # Exact free-HO calibration check (g^2 = 0, Omega = 0.2, beta = 2.0, Nt = 16)
    free_res = run_fahmc(2, 1.0, omega=0.2, beta=2.0, n_tau=16, g2_override=0.0, seed=202600)
    free_exact = 0.5 * 0.2 / math.tanh(0.5 * 2.0 * 0.2)
    free_err = abs(free_res["free_ho_cond_var"] - free_exact)
    assert free_err < 1e-4

    rows = []
    for n_col in (2, 4, 6, 8):
        n_meas_c = 500 if n_col == 2 else 320
        for u1 in (0.75, 1.0):
            row = run_fahmc(
                n_col, u1, omega=0.2, lam=1.0, beta=2.0, n_tau=16,
                n_therm=150, n_meas=n_meas_c, n_skip=1,
                seed=202600 + 10 * n_col + int(round(10 * u1)),
                m_acc=1.0, dt_lf=0.22, n_leap=6,
            )
            assert row["acceptance"] > 0.60
            assert row["tau_int"] < 6.0
            assert row["mean_pT2"] > 0.50
            assert row["kappa4_std"] > 0.0
            rows.append(row)
        # Verify GWW holonomy suppression: <P_T^2>(u_1 = 1.0) > <P_T^2>(u_1 = 0.75)
        assert rows[-1]["mean_pT2"] > rows[-2]["mean_pT2"]

    # Cross-check N = 2, u_1 = 1.0 FA-HMC against exact SU(2) ED ungauged <p_z^2> = (4/3) * mu_2
    ed_match_sigma = None
    if su2_ed_ungauged_02 is not None:
        ed_pz2 = (4.0 / 3.0) * su2_ed_ungauged_02["mu_2k"][0]
        r_n2_u1 = rows[1]
        ed_match_sigma = abs(r_n2_u1["mean_pT2"] - ed_pz2) / r_n2_u1["se_pT2"]
        assert ed_match_sigma < 3.0

    # Weighted chi^2 / dof for kappa_4 = A * N^{-p} at p = 2.0 and p = 1.5 across N >= 2 and N >= 4
    def power_chi2(sub_rows, p_exp):
        ns = np.array([float(r["N"]) for r in sub_rows], dtype=np.float64)
        k4 = np.array([r["kappa4_std"] for r in sub_rows], dtype=np.float64)
        se = np.array([r["se_kappa4"] for r in sub_rows], dtype=np.float64)
        f = ns ** (-p_exp)
        ws = 1.0 / (se * se)
        a_hat = float(np.sum(ws * f * k4) / np.sum(ws * f * f))
        chi2_v = float(np.sum(ws * ((k4 - a_hat * f) ** 2)))
        dof_v = len(sub_rows) - 1
        return {"const_fit": a_hat, "chi2": chi2_v, "dof": dof_v, "chi2_per_dof": chi2_v / dof_v}

    rows_75 = [r for r in rows if abs(r["u1"] - 0.75) < 1e-9]
    rows_10 = [r for r in rows if abs(r["u1"] - 1.00) < 1e-9]
    chi2_summary = {
        "u1_075_N_ge_2": power_chi2(rows_75, 2.0),
        "u1_075_N_ge_4": power_chi2([r for r in rows_75 if r["N"] >= 4], 2.0),
        "u1_100_N_ge_2": power_chi2(rows_10, 2.0),
        "u1_100_N_ge_4": power_chi2([r for r in rows_10 if r["N"] >= 4], 2.0),
        "u1_075_N_ge_2_p15": power_chi2(rows_75, 1.5),
        "u1_075_N_ge_4_p15": power_chi2([r for r in rows_75 if r["N"] >= 4], 1.5),
        "u1_100_N_ge_2_p15": power_chi2(rows_10, 1.5),
        "u1_100_N_ge_4_p15": power_chi2([r for r in rows_10 if r["N"] >= 4], 1.5),
    }

    return {
        "free_ho_cond_var": free_res["free_ho_cond_var"],
        "free_ho_exact_cont": free_exact,
        "free_ho_abs_err": free_err,
        "su2_n2_ed_match_sigma": ed_match_sigma,
        "chi2_constant_n2_kappa4": chi2_summary,
        "runs": rows,
    }


# ============================================================================
# Part 3: Collective-Bath Stieltjes Non-Uniqueness & Parameter-Free IR/UV
# ============================================================================

def verify_collective_bath_stieltjes():
    """Verify 3-bath Stieltjes non-uniqueness, IR ratio R_123(T), and c_5 UV divergence."""
    alpha = 0.4  # 2/5, corresponding to Delta_B = 1/10
    a_coup = 1.8
    h_bare = 0.45
    s0 = 1.0

    def k_exact(s_val):
        sa = s_val ** alpha
        return sa / (sa + (s0 ** alpha))

    def g_exact(s_val):
        return 1.0 / (s_val + a_coup * (h_bare + k_exact(s_val)))

    # Smooth analytic quadrature for K(s) = int_0^inf (s/(s+nu)) rho_K(nu) dnu
    # Change of variable: u = (nu/s0)^alpha = tan(phi), phi in (0, pi/2)
    # => rho_K(nu) dnu = (sin(pi alpha)/(pi alpha)) * dphi / (1 + sin(2 phi) cos(pi alpha))
    n_gl = 240
    x_gl, w_gl = np.polynomial.legendre.leggauss(n_gl)
    phi = 0.25 * math.pi * (x_gl + 1.0)
    dphi = 0.25 * math.pi * w_gl
    u_tan = np.tan(phi)
    nu_nodes = s0 * (u_tan ** (1.0 / alpha))
    om_nodes = np.sqrt(nu_nodes)
    # Spectral weight rho_K(nu) dnu (exact probability measure summing to 1)
    spec_weights = (
        (math.sin(math.pi * alpha) / (math.pi * alpha))
        * dphi
        / (1.0 + np.sin(2.0 * phi) * math.cos(math.pi * alpha))
    )
    assert abs(float(np.sum(spec_weights)) - 1.0) < 1e-13

    # Construct 3 distinct Caldeira-Leggett baths with DOS g_p(omega) = omega^(p - 2) for p in {2.0, 2.8, 4.6}.
    # Each bath uses rescaled per-mode coupling squared c_p(omega)^2 = a * omega^2 * (rho_K(nu) dnu / (g_p(omega) domega)),
    # reproducing IDENTICAL G_T(s), 2c_1 = 1, 2c_3 = a(h+1) while yielding E_bath(T) = Gamma(p) zeta(p) T^p!
    s_probes = [1e-4, 1e-2, 0.25, 1.0, 10.0, 100.0, 1e4]
    t_probes = [0.05, 0.1, 0.2, 0.4]
    bath_rows = []
    for p_exp in (2.0, 2.8, 4.6):
        # Verify exact reproduction of G_T(s) across s_probes via bath mode sum
        # Effective kernel: a * sum_k g_k * (c_k^2 / om_k^2) * (s / (s + om_k^2))
        # Using explicit rescaled coupling weight w_eff = g_p(om) * (spec_weights / g_p(om))
        g_dos = om_nodes ** (p_exp - 2.0)
        c2_per_mode = a_coup * (om_nodes ** 2) * (spec_weights / g_dos)
        max_g_err = 0.0
        for sv in s_probes:
            a_k_bath = float(np.sum(g_dos * (c2_per_mode / (om_nodes ** 2)) * (sv / (sv + om_nodes ** 2))))
            g_bath = 1.0 / (sv + a_coup * h_bare + a_k_bath)
            max_g_err = max(max_g_err, abs(g_bath - g_exact(sv)) / abs(g_exact(sv)))
        # Verify exact sum rules 2 c_1 = lim_{s->inf} s G_bath(s) = 1 and 2 c_3 = a h + sum_k g_k (c_k^2 / om_k^2) = a(h + 1)
        s_uv = 1.0e9
        a_k_uv = float(np.sum(g_dos * (c2_per_mode / (om_nodes ** 2)) * (s_uv / (s_uv + om_nodes ** 2))))
        c1_x2 = s_uv / (s_uv + a_coup * h_bare + a_k_uv)
        c1_err = abs(c1_x2 - 1.0)
        a_k_inf = float(np.sum(g_dos * (c2_per_mode / (om_nodes ** 2))))
        c3_x2 = a_coup * h_bare + a_k_inf
        c3_err = abs(c3_x2 - a_coup * (h_bare + 1.0))
        assert max_g_err < 1e-12
        assert c1_err < 1e-6
        assert c3_err < 1e-12

        # Actual numerical quadrature of the continuum Bose-Einstein energy integral
        # E_bath^(p)(T) = int_0^inf omega^(p-1) / (exp(omega/T) - 1) domega
        # (integrating directly in omega without pre-factoring T^p)
        pref_p = float(gamma_fn(p_exp) * zeta_fn(p_exp))
        e_quad_vals = []
        max_pref_rel_err = 0.0
        for tv in t_probes:
            def _be_integrand(om, t_loc=tv, p_loc=p_exp):
                z_v = om / t_loc
                if z_v > 500.0:
                    return 0.0
                return (om ** (p_loc - 1.0)) / math.expm1(z_v)

            val_lo, _ = quad(_be_integrand, 0.0, 20.0 * tv, epsabs=1e-14, epsrel=1e-12, limit=200)
            val_hi, _ = quad(_be_integrand, 20.0 * tv, 400.0 * tv, epsabs=1e-14, epsrel=1e-12, limit=200)
            e_q = float(val_lo + val_hi)
            e_quad_vals.append(e_q)
            max_pref_rel_err = max(max_pref_rel_err, abs((e_q / (tv ** p_exp)) - pref_p) / pref_p)
        p_fit = float(np.polyfit(np.log(t_probes), np.log(e_quad_vals), 1)[0])
        assert max_pref_rel_err < 1e-10
        assert abs(p_fit - p_exp) < 1e-10

        # Finite-M discrete positive-frequency bath low-T exponential decay check:
        # With discrete positive modes om_nodes (min frequency om_min > 0), any finite-M bath
        # decays exponentially as g_min * om_min * exp(-om_min / T) for T << om_min (NOT T^p!).
        # Compute quadrature domega_k = dnu_k / (2 om_k) for positive weights g_k = g_p(om_k) * domega_k.
        d_nu = (s0 / alpha) * (u_tan ** (1.0 / alpha - 1.0)) * (1.0 + u_tan ** 2) * dphi
        d_om = d_nu / (2.0 * om_nodes)
        g_disc = g_dos * d_om
        om_min = float(om_nodes[0])
        g_min = float(g_disc[0])
        t_exp_test = om_min / 15.0
        z_disc = om_nodes / t_exp_test
        e_disc_low = float(np.sum(np.where(z_disc < 500.0, g_disc * om_nodes / np.expm1(np.minimum(z_disc, 500.0)), 0.0)))
        e_disc_asymp = g_min * om_min * math.exp(-om_min / t_exp_test)
        disc_exp_ratio = e_disc_low / e_disc_asymp
        assert abs(disc_exp_ratio - 1.0) < 1e-5

        bath_rows.append({
            "p_exponent": p_exp,
            "max_g_rel_err": max_g_err,
            "two_c1": c1_x2,
            "two_c3": c3_x2,
            "two_c3_err": c3_err,
            "thermo_prefactor_exact": pref_p,
            "quad_prefactor_max_rel_err": max_pref_rel_err,
            "quad_fitted_energy_exponent": p_fit,
            "finite_m_om_min": om_min,
            "finite_m_low_T_exp_ratio": disc_exp_ratio,
        })

    # Non-uniform Matsubara counterexample (separate infinite-first-moment bath):
    # F_T^{script}(s) - h_bare = s + s^alpha/(1 + s^alpha) + (1 - t^alpha) s/(s + 1) + t^alpha s/(s + t),
    # with t = (2 pi T)^2 and alpha = 2/5 (note F_0^{script}(s) - h_bare - s -> 2 as s -> inf, with s^{-alpha}
    # tail so first moment = inf; distinct from the finite-first-moment positive-measure bath nu_T audited directly
    # below, yet sharing the identical leading low-frequency t^alpha coefficient and T -> 0+ limit 0.57575872).
    nu_alpha = 0.4
    nu_rows = []
    for t_nu in (1e-3, 1e-5, 1e-7):
        t_sq = (2.0 * math.pi * t_nu) ** 2
        ta = t_sq ** nu_alpha

        def ginv_nonunif(sv, ts=t_sq, t_al=ta):
            sa = sv ** nu_alpha
            return sv + h_bare + sa / (1.0 + sa) + (1.0 - t_al) * (sv / (sv + 1.0)) + t_al * (sv / (sv + ts))

        s1_n, s2_n, s3_n = t_sq, 4.0 * t_sq, 9.0 * t_sq
        r123_nu = (ginv_nonunif(s2_n) - ginv_nonunif(s1_n)) / (ginv_nonunif(s3_n) - ginv_nonunif(s1_n))
        # Pointwise limit at fixed s = 1.0: G_0(1)^(-1) = 1 + h + 1/2 + 1/2
        g0_at_1 = 1.0 + h_bare + 0.5 + 0.5
        ptwise_err_s1 = abs(ginv_nonunif(1.0) - g0_at_1)
        nu_rows.append({"T": t_nu, "r123": r123_nu, "fixed_s1_diff": ptwise_err_s1})
    r123_nu_exact = (
        (2.0 ** (2.0 * nu_alpha) + 4.0 / 5.0 - (1.0 + 0.5))
        / (3.0 ** (2.0 * nu_alpha) + 9.0 / 10.0 - (1.0 + 0.5))
    )
    assert abs(r123_nu_exact - 0.57575872) < 1e-7
    assert abs(nu_rows[-1]["r123"] - r123_nu_exact) < 1e-5
    assert nu_rows[-1]["fixed_s1_diff"] < 1e-4

    # Direct audit of the finite-first-moment positive-measure bath nu_T of Prop. 8(c):
    # d nu_0(y) = c_alpha y^{alpha-1} 1_{(0,1)}(y) dy + m d delta_1(y),  c_alpha = sin(pi alpha)/pi, m = 1 - c_alpha/alpha > 0,
    # nu_T = nu_0 + t^alpha (delta_t - delta_1) (positive probability measure on [0,1] for t^alpha <= m, finite first moment < 1).
    # For 0 < s < 1, J(s) = c_alpha int_0^1 (s/(s+y)) y^{alpha-1} dy = s^alpha - c_alpha s sum_{k>=0} (-s)^k/(k+1-alpha).
    c_alpha_nu = math.sin(math.pi * nu_alpha) / math.pi
    m_atom_nu = 1.0 - c_alpha_nu / nu_alpha
    mom1_nu0_exact = c_alpha_nu / (nu_alpha + 1.0) + m_atom_nu
    assert m_atom_nu > 0.24 and 0.0 < mom1_nu0_exact < 1.0

    def _j_series_nu0(sv, n_terms=25):
        acc = 0.0
        pow_neg_s = 1.0
        for k_idx in range(n_terms):
            acc += pow_neg_s / (k_idx + 1.0 - nu_alpha)
            pow_neg_s *= -sv
        rem_ub = c_alpha_nu * (sv ** (n_terms + 1)) / (n_terms + 1.0 - nu_alpha)
        return (sv ** nu_alpha) - c_alpha_nu * sv * acc, rem_ub

    finite_mom1_nu_rows = []
    max_series_rem_ub = 0.0
    for t_nu in (1e-3, 1e-5, 1e-7):
        t_sq = (2.0 * math.pi * t_nu) ** 2
        ta = t_sq ** nu_alpha
        assert ta < m_atom_nu
        s_pts = (t_sq, 4.0 * t_sq, 9.0 * t_sq)
        f0_vals = []
        ft_vals = []
        for sv in s_pts:
            j_val, rem_ub = _j_series_nu0(sv)
            max_series_rem_ub = max(max_series_rem_ub, rem_ub)
            f0_v = sv + j_val + m_atom_nu * (sv / (sv + 1.0))
            ft_v = f0_v + ta * (sv / (sv + t_sq) - sv / (sv + 1.0))
            f0_vals.append(f0_v)
            ft_vals.append(ft_v)
        r123_nu0 = (f0_vals[1] - f0_vals[0]) / (f0_vals[2] - f0_vals[0])
        r123_nut = (ft_vals[1] - ft_vals[0]) / (ft_vals[2] - ft_vals[0])
        mom1_nut = mom1_nu0_exact - ta * (1.0 - t_sq)
        finite_mom1_nu_rows.append({
            "T": t_nu,
            "first_moment_nu_T": mom1_nut,
            "r123_fixed_nu_0": r123_nu0,
            "r123_temp_dep_nu_T": r123_nut,
        })
    r123_unif_exact = (2.0 ** (2.0 * nu_alpha) - 1.0) / (3.0 ** (2.0 * nu_alpha) - 1.0)
    assert abs(finite_mom1_nu_rows[-1]["r123_fixed_nu_0"] - r123_unif_exact) < 1e-7
    assert abs(finite_mom1_nu_rows[-1]["r123_temp_dep_nu_T"] - r123_nu_exact) < 1e-7
    assert abs(finite_mom1_nu_rows[0]["r123_temp_dep_nu_T"] - nu_rows[0]["r123"]) > 3.5e-3
    assert max_series_rem_ub < 1e-25

    nonunif_counterexample = {
        "alpha": nu_alpha,
        "r123_limit_exact": r123_nu_exact,
        "r123_uniform_model_bath": r123_unif_exact,
        "temperature_sweep": nu_rows,
        "finite_first_moment_nu_T_bath": {
            "c_alpha": c_alpha_nu,
            "m_atom": m_atom_nu,
            "first_moment_nu_0": mom1_nu0_exact,
            "max_j_series_rem_ub": max_series_rem_ub,
            "temperature_sweep": finite_mom1_nu_rows,
        },
    }

    # Parameter-free IR ratio R_123(T) = (G_T(s_2)^-1 - G_T(s_1)^-1) / (G_T(s_3)^-1 - G_T(s_1)^-1)
    # where s_n = (2 pi n T)^2
    ir_ratios = {}
    for name, alp in [
        ("model_bath_alpha_2_5", 0.4),
        ("d0_quad_alpha_3_5", 0.6),
        ("analytic_alpha_1", 1.0),
        ("marginal_alpha_1e_6", 1e-6),
    ]:
        t_low = 1e-6
        s1 = (2.0 * math.pi * 1.0 * t_low) ** 2
        s2 = (2.0 * math.pi * 2.0 * t_low) ** 2
        s3 = (2.0 * math.pi * 3.0 * t_low) ** 2

        def ginv(sv):
            sa = sv ** alp
            return sv + a_coup * (h_bare + sa / (sa + (s0 ** alp)))

        r123_num = (ginv(s2) - ginv(s1)) / (ginv(s3) - ginv(s1))
        r123_asymp = (2.0 ** (2.0 * alp) - 1.0) / (3.0 ** (2.0 * alp) - 1.0)
        ir_ratios[name] = {
            "alpha": alp,
            "r123_at_T_1e_6": r123_num,
            "r123_exact_formula": r123_asymp,
        }
    assert abs(ir_ratios["model_bath_alpha_2_5"]["r123_exact_formula"] - 0.52626625) < 1e-7
    assert abs(ir_ratios["model_bath_alpha_2_5"]["r123_at_T_1e_6"] - ir_ratios["model_bath_alpha_2_5"]["r123_exact_formula"]) < 1e-4
    assert abs(ir_ratios["d0_quad_alpha_3_5"]["r123_exact_formula"] - 0.47398806) < 1e-7
    assert abs(ir_ratios["analytic_alpha_1"]["r123_exact_formula"] - 0.375) < 1e-14
    assert abs(ir_ratios["marginal_alpha_1e_6"]["r123_exact_formula"] - math.log(2.0) / math.log(3.0)) < 1e-5

    # Thermal 1D Conformal Propagator Control for R_123:
    # For G_CFT(omega_n) propto Gamma(Delta + n) / Gamma(1 - Delta + n) ~ n^{2*Delta - 1}
    # (so G_CFT(omega_n)^{-1} propto Gamma(1 - Delta + n) / Gamma(Delta + n) ~ n^{1 - 2*Delta}):
    # Exact algebraic cancellation yields R_123^{CFT}(G^{-1}; Delta) = (2 + Delta) / 4 and
    # R_123^{CFT}(G; Delta) = (3 - Delta) / 4.
    #  - Matching the selected model bath scaling s_n^{2/5} = omega_n^{4/5} (alpha = 2/5) gives
    #    1 - 2*Delta = 4/5 => Delta = 1/10, yielding R_123^{CFT}(G^{-1}; 1/10) = 21/40 = 0.525 != 0.52626625.
    #  - At Delta = 7/10 (where G_CFT(omega_n) ~ n^{2*Delta - 1} = n^{2/5}):
    #    R_123^{CFT}(G^{-1}; 7/10) = 27/40 = 0.675 != 0.52626625 and
    #    R_123^{CFT}(G; 7/10) = R_123^{CFT}(G^{-1}; 3/10) = 23/40 = 0.575 != 0.52626625.
    #  - At analytic Delta = -1/2 (1 - 2*Delta = 2, alpha = 1): R_123^{CFT}(G^{-1}; -1/2) = 3/8 = 0.375 exact.
    r123_model_unif = float(ir_ratios["model_bath_alpha_2_5"]["r123_exact_formula"])
    cft_ctrl_rows = {}
    for cft_key, delta_frac in (
        ("delta_1_10_model_inv_match", Fraction(1, 10)),
        ("delta_7_10_uv_2_5", Fraction(7, 10)),
        ("delta_3_10_inv_2_5", Fraction(3, 10)),
        ("delta_neg_1_2_analytic", Fraction(-1, 2)),
    ):
        d_fl = float(delta_frac)
        g_cft_vals = [float(gamma_fn(d_fl + n_m) / gamma_fn(1.0 - d_fl + n_m)) for n_m in (1, 2, 3)]
        ginv_cft_vals = [1.0 / v for v in g_cft_vals]
        r123_ginv_num = (ginv_cft_vals[1] - ginv_cft_vals[0]) / (ginv_cft_vals[2] - ginv_cft_vals[0])
        r123_g_num = (g_cft_vals[1] - g_cft_vals[0]) / (g_cft_vals[2] - g_cft_vals[0])
        r123_ginv_exact = (Fraction(2) + delta_frac) / 4
        r123_g_exact = (Fraction(3) - delta_frac) / 4
        assert abs(r123_ginv_num - float(r123_ginv_exact)) < 1e-14
        assert abs(r123_g_num - float(r123_g_exact)) < 1e-14
        cft_ctrl_rows[cft_key] = {
            "delta_exact": str(delta_frac),
            "delta_float": d_fl,
            "uv_exp_G_2delta_minus_1": str(2 * delta_frac - 1),
            "uv_exp_Ginv_1_minus_2delta": str(1 - 2 * delta_frac),
            "r123_Ginv_exact": str(r123_ginv_exact),
            "r123_Ginv_float": r123_ginv_num,
            "r123_G_exact": str(r123_g_exact),
            "r123_G_float": r123_g_num,
            "diff_Ginv_vs_uniform_model_bath": r123_ginv_num - r123_model_unif,
            "diff_G_vs_uniform_model_bath": r123_g_num - r123_model_unif,
        }
    assert abs(cft_ctrl_rows["delta_1_10_model_inv_match"]["diff_Ginv_vs_uniform_model_bath"]) > 1e-3
    assert abs(cft_ctrl_rows["delta_7_10_uv_2_5"]["diff_Ginv_vs_uniform_model_bath"]) > 0.14
    assert abs(cft_ctrl_rows["delta_7_10_uv_2_5"]["diff_G_vs_uniform_model_bath"]) > 0.04
    assert abs(cft_ctrl_rows["delta_neg_1_2_analytic"]["r123_Ginv_float"] - 0.375) < 1e-14
    thermal_cft_ctrl = {
        "r123_uniform_model_bath_alpha_2_5": r123_model_unif,
        "cases": cft_ctrl_rows,
    }

    # Exact UV divergence of c_5 = int_0^Lambda y^2 dmu(y) ~ Lambda^(1 - alpha) for 0 < alpha < 1
    # Recall 2 mu'(y) = (1/pi) Im G_T(-y + i0^+) = (1/pi) * (a Im K(-y+i0^+)) / |(-y + a h + a K(-y+i0^+))|^2
    def c5_uv_slope(alp):
        lambdas = [1e7, 1e9, 1e11, 1e13]
        vals = []
        # Integrate y^2 * mu'(y) on [1, Lambda] in log-variable t = ln(y) via 400-pt Gauss-Legendre
        xg, wg = np.polynomial.legendre.leggauss(400)
        for lam_uv in lambdas:
            t_hi = math.log(lam_uv)
            t_pts = 0.5 * t_hi * (xg + 1.0)
            dt_w = 0.5 * t_hi * wg
            y_pts = np.exp(t_pts)
            ya = (y_pts ** alp) * np.exp(1j * math.pi * alp)
            k_neg = ya / (ya + (s0 ** alp))
            g_neg = 1.0 / (-y_pts + a_coup * (h_bare + k_neg))
            mu_prime = -np.imag(g_neg) / (2.0 * math.pi)
            assert float(np.min(mu_prime)) > 0.0
            c5_lam = float(np.sum(dt_w * (y_pts ** 3) * mu_prime))
            vals.append(c5_lam)
        slope = float(np.polyfit(np.log(lambdas), np.log(vals), 1)[0])
        asymp_pref = a_coup * (s0 ** alp) * math.sin(math.pi * alp) / (2.0 * math.pi * (1.0 - alp))
        asymp_ratio = vals[-1] / (asymp_pref * (lambdas[-1] ** (1.0 - alp)))
        return {
            "alpha": alp,
            "expected_slope_in_Lambda_UV": 1.0 - alp,
            "expected_slope": 1.0 - alp,
            "measured_slope": slope,
            "lambda_uv_max": lambdas[-1],
            "omega_uv_sqrt_lambda_max": math.sqrt(lambdas[-1]),
            "c5_at_1e13": vals[-1],
            "asymp_ratio_at_1e13": asymp_ratio,
        }

    uv_rows = [c5_uv_slope(a_val) for a_val in (0.2, 0.4, 0.7)]
    for ur in uv_rows:
        assert abs(ur["measured_slope"] - ur["expected_slope"]) < 2e-2
        assert abs(ur["asymp_ratio_at_1e13"] - 1.0) < 5e-2

    # K_L pushed-measure finite-c_5 cutoff family (alpha = 0.4, pushing y -> min(y, L) for L in {1, 100, 1e4}):
    # Exact first moment mom1(L) = int_0^inf min(y, L) dnu(y) < inf makes c_5 finite at every L,
    # while K_L(s) = K(s) + int_L^inf (s/(s+L) - s/(s+y)) dnu(y) reproduces IDENTICAL R_123(T=1e-9) = 0.52626635
    # across all L (one compact-support finite-c_5 family whose cutoff scale L is not fixed by IR data;
    # contrasted below with the unbounded-support log pushforward phi_L proving finite c_5 requires
    # UV tail integrability mom_1 < inf rather than compact frequency support).
    pushed_rows = []
    t_push = 1.0e-9
    s_push_1 = (2.0 * math.pi * 1.0 * t_push) ** 2
    s_push_2 = (2.0 * math.pi * 2.0 * t_push) ** 2
    s_push_3 = (2.0 * math.pi * 3.0 * t_push) ** 2
    sin_pa = math.sin(math.pi * alpha)
    cos_pa = math.cos(math.pi * alpha)
    pref_phi = sin_pa / (math.pi * alpha)
    for l_cut in (1.0, 100.0, 1.0e4):
        phi_cut = math.atan(l_cut ** alpha)

        def _mom1_lo(phi_v):
            yv = (math.tan(phi_v)) ** (1.0 / alpha)
            wv = pref_phi / (1.0 + math.sin(2.0 * phi_v) * cos_pa)
            return yv * wv

        def _tail_w(phi_v):
            return pref_phi / (1.0 + math.sin(2.0 * phi_v) * cos_pa)

        i_lo_mom, _ = quad(_mom1_lo, 0.0, phi_cut, epsabs=1e-13, epsrel=1e-13, limit=200)
        i_hi_mass, _ = quad(_tail_w, phi_cut, 0.5 * math.pi, epsabs=1e-13, epsrel=1e-13, limit=200)
        first_mom_l = float(i_lo_mom + l_cut * i_hi_mass)

        def _delta_k_pushed(sv, lc=l_cut, pc=phi_cut):
            # Factor sv outside quad with epsabs=0 and subtraction-free integrand (y-L)/((s+L)(s+y))
            # to avoid premature epsabs termination at s ~ 1e-17 and cancellation near y = L.
            def _delta_scaled(phi_v):
                yv = (math.tan(phi_v)) ** (1.0 / alpha)
                wv = pref_phi / (1.0 + math.sin(2.0 * phi_v) * cos_pa)
                return ((yv - lc) / ((sv + lc) * (sv + yv))) * wv

            d_scaled, _ = quad(_delta_scaled, pc, 0.5 * math.pi, epsabs=0.0, epsrel=1e-13, limit=200)
            return sv * float(d_scaled)

        # Cancel the s-independent constant a_coup * h_bare analytically before differencing
        # G_L(s)^{-1} at s ~ 1e-17 (eliminating float64 catastrophic cancellation against O(1) h_bare).
        dk1 = _delta_k_pushed(s_push_1)
        dk2 = _delta_k_pushed(s_push_2)
        dk3 = _delta_k_pushed(s_push_3)
        diff_21 = (s_push_2 - s_push_1) + a_coup * ((k_exact(s_push_2) - k_exact(s_push_1)) + (dk2 - dk1))
        diff_31 = (s_push_3 - s_push_1) + a_coup * ((k_exact(s_push_3) - k_exact(s_push_1)) + (dk3 - dk1))
        r123_push = diff_21 / diff_31
        pushed_rows.append({
            "L_cutoff": l_cut,
            "first_moment_L": first_mom_l,
            "tail_atom_weight": float(i_hi_mass),
            "r123_at_T_1e_9": float(r123_push),
        })
    assert abs(pushed_rows[0]["first_moment_L"] - 0.605633) < 1e-5
    assert abs(pushed_rows[1]["first_moment_L"] - 17.344779) < 1e-5
    assert abs(pushed_rows[2]["first_moment_L"] - 309.587925) < 1e-4
    r123_push_spread = max(r["r123_at_T_1e_9"] for r in pushed_rows) - min(r["r123_at_T_1e_9"] for r in pushed_rows)
    assert r123_push_spread < 1e-10
    assert abs(pushed_rows[0]["r123_at_T_1e_9"] - 0.52626635) < 1e-7

    # Unbounded-support logarithmic pushforward family phi_L(y) = L * ln(1 + y / L)
    # (L in {1, 100, 1e4}, alpha = 0.4, s_0 = 1, a = 1.8, h = 1.0, T = 1e-9):
    # Maps (0, inf) bijectively onto (0, inf) (unbounded frequency support!), yet has finite
    # exact first moment mom_1(L) = (L / alpha) * ln(1 + L^(-alpha)) < inf and finite
    # 2*c_5 = a^2*(h + 1)^2 + a*mom_1(L) < inf, while 0 <= tilde_K_L(s) - K(s) <= s / L and
    # R_123(T = 1e-9) matches the T -> 0+ limit 0.526266251642... across all L!
    h_log = 1.0
    r123_t0_exact = (2.0 ** (2.0 * alpha) - 1.0) / (3.0 ** (2.0 * alpha) - 1.0)

    def _w_log_u(u_val):
        return (sin_pa / (2.0 * math.pi)) / (math.cosh(alpha * u_val) + cos_pa)

    def _y_minus_phi_l(y_val, l_val):
        x_val = y_val / l_val
        if x_val < 1.0e-3:
            return l_val * (x_val * x_val) * (
                0.5 - x_val / 3.0 + (x_val ** 2) / 4.0 - (x_val ** 3) / 5.0 + (x_val ** 4) / 6.0
            )
        return y_val - l_val * math.log1p(x_val)

    # Precompute shared 55-digit (>50-digit) mpmath trapezoidal grids in u = ln(y) for independent cross-check:
    # analytic strip half-width is pi (poles at s_k + e^u = 0) and UV tail decays as e^(-alpha*u)/(L*u),
    # so comparing (u in [-130, 320], h=0.15625) vs (u in [-140, 360], h=0.125) with cancellation-free
    # Taylor evaluation of y - L*ln(1+y/L) for y/L < 1e-2 verifies BOTH discretization and domain-truncation
    # errors to < 1e-50 on both R_123 and delta_K_L!
    with mp.workdps(55):
        mp_alp = mp.mpf("0.4")
        mp_a = mp.mpf("1.8")
        mp_pi = mp.pi
        mp_t = mp.mpf("1e-9")
        mp_s1 = (2 * mp_pi * mp_t) ** 2
        mp_s2 = 4 * mp_s1
        mp_s3 = 9 * mp_s1
        mp_sin = mp.sin(mp_pi * mp_alp)
        mp_cos = mp.cos(mp_pi * mp_alp)
        mp_k21 = (mp.power(mp_s2, mp_alp) - mp.power(mp_s1, mp_alp)) / (
            (1 + mp.power(mp_s2, mp_alp)) * (1 + mp.power(mp_s1, mp_alp))
        )
        mp_k31 = (mp.power(mp_s3, mp_alp) - mp.power(mp_s1, mp_alp)) / (
            (1 + mp.power(mp_s3, mp_alp)) * (1 + mp.power(mp_s1, mp_alp))
        )
        mp_r123_lim_str = mp.nstr(
            (mp.power(2, 2 * mp_alp) - 1) / (mp.power(3, 2 * mp_alp) - 1), 18
        )

        def _mp_y_minus_phi(y_m, l_mp):
            x_m = y_m / l_mp
            if x_m < mp.mpf("1e-2"):
                acc_m = mp.mpf(0)
                xp_m = x_m * x_m
                for k_ord in range(2, 32):
                    if k_ord % 2 == 0:
                        acc_m += xp_m / k_ord
                    else:
                        acc_m -= xp_m / k_ord
                    xp_m *= x_m
                return l_mp * acc_m
            return y_m - l_mp * mp.log1p(x_m)

        def _mp_eval_log_family(u_lo_mp, u_hi_mp, h_step_str):
            h_mp = mp.mpf(h_step_str)
            n_u = int(round((u_hi_mp - u_lo_mp) / float(h_step_str)))
            ys_mp = []
            ws_mp = []
            for idx_u in range(n_u + 1):
                u_m = mp.mpf(u_lo_mp) + idx_u * h_mp
                ys_mp.append(mp.exp(u_m))
                ws_mp.append((mp_sin / (2 * mp_pi)) / (mp.cosh(mp_alp * u_m) + mp_cos) * h_mp)
            out_r = {}
            out_dk = {}
            for l_tag in ("1", "100", "10000"):
                l_mp = mp.mpf(l_tag)
                dk1_m = mp.mpf(0)
                dk2_m = mp.mpf(0)
                dk3_m = mp.mpf(0)
                for y_m, w_m in zip(ys_mp, ws_mp):
                    ph_m = l_mp * mp.log1p(y_m / l_mp)
                    ymp_m = _mp_y_minus_phi(y_m, l_mp)
                    dk1_m += (ymp_m / ((mp_s1 + ph_m) * (mp_s1 + y_m))) * w_m
                    dk2_m += (ymp_m / ((mp_s2 + ph_m) * (mp_s2 + y_m))) * w_m
                    dk3_m += (ymp_m / ((mp_s3 + ph_m) * (mp_s3 + y_m))) * w_m
                dk1_m *= mp_s1
                dk2_m *= mp_s2
                dk3_m *= mp_s3
                r_m = ((mp_s2 - mp_s1) + mp_a * (mp_k21 + dk2_m - dk1_m)) / (
                    (mp_s3 - mp_s1) + mp_a * (mp_k31 + dk3_m - dk1_m)
                )
                out_r[l_tag] = r_m
                out_dk[l_tag] = (dk1_m, dk2_m, dk3_m)
            return out_r, out_dk

        mp_res_coarse, mp_dk_coarse = _mp_eval_log_family(-130, 320, "0.15625")
        mp_res_fine, mp_dk_fine = _mp_eval_log_family(-140, 360, "0.125")
        mp_r123_map = {}
        mp_conv_map = {}
        mp_dk_conv_map = {}
        for l_tag in ("1", "100", "10000"):
            mp_r123_map[l_tag] = float(mp_res_fine[l_tag])
            mp_conv_map[l_tag] = float(abs(mp_res_fine[l_tag] - mp_res_coarse[l_tag]))
            mp_dk_conv_map[l_tag] = float(
                max(
                    abs(a_m - b_m) / abs(a_m)
                    for a_m, b_m in zip(mp_dk_fine[l_tag], mp_dk_coarse[l_tag])
                )
            )
            assert mp_conv_map[l_tag] < 1.0e-50
            assert mp_dk_conv_map[l_tag] < 1.0e-50

    k21_cf = ((s_push_2 ** alpha) - (s_push_1 ** alpha)) / (
        (1.0 + (s_push_2 ** alpha)) * (1.0 + (s_push_1 ** alpha))
    )
    k31_cf = ((s_push_3 ** alpha) - (s_push_1 ** alpha)) / (
        (1.0 + (s_push_3 ** alpha)) * (1.0 + (s_push_1 ** alpha))
    )
    log_push_rows = []
    max_log_mom_err = 0.0
    max_log_mp_diff = 0.0
    max_log_bound_ratio = 0.0
    max_log_c5_uv_rel_err = 0.0
    min_log_tail_mass = 1.0
    s_uv_log = 1.0e10
    for l_tag, l_val in (("1", 1.0), ("100", 100.0), ("10000", 1.0e4)):
        mom_exact = (l_val / alpha) * math.log1p(l_val ** (-alpha))
        u_split = math.log(l_val)
        u_breaks = sorted(set([-120.0, 0.0, u_split, 120.0]))
        mom_quad = 0.0
        for ua, ub in zip(u_breaks[:-1], u_breaks[1:]):
            seg_val, _ = quad(
                lambda u_v, lv=l_val: lv * math.log1p(math.exp(u_v) / lv) * _w_log_u(u_v),
                ua,
                ub,
                epsabs=1e-13,
                epsrel=1e-13,
                limit=300,
            )
            mom_quad += float(seg_val)
        mom_abs_err = abs(mom_quad - mom_exact)
        mom_rel_err = mom_abs_err / mom_exact
        max_log_mom_err = max(max_log_mom_err, mom_rel_err)
        assert mom_rel_err < 1.0e-12

        def _delta_k_log(sv, lv=l_val, brks=u_breaks):
            u_s = math.log(sv)
            pts_k = sorted(set(brks + ([u_s] if -120.0 < u_s < 120.0 else [])))
            acc_k = 0.0
            for ua, ub in zip(pts_k[:-1], pts_k[1:]):
                seg_k, _ = quad(
                    lambda u_v, s_loc=sv, l_loc=lv: (
                        _y_minus_phi_l(math.exp(u_v), l_loc)
                        / ((s_loc + l_loc * math.log1p(math.exp(u_v) / l_loc)) * (s_loc + math.exp(u_v)))
                    ) * _w_log_u(u_v),
                    ua,
                    ub,
                    epsabs=0.0,
                    epsrel=1e-13,
                    limit=300,
                )
                acc_k += float(seg_k)
            return sv * acc_k

        # Verify 0 <= K(s) - tilde_K_L(s) <= s / L across IR Matsubara and macroscopic probes
        dk_probes = {}
        max_ratio_l = 0.0
        for s_chk in (s_push_1, s_push_2, s_push_3, 1.0e-4, 1.0, 100.0):
            dk_v = _delta_k_log(s_chk)
            ub_v = s_chk / l_val
            assert 0.0 <= dk_v <= ub_v + 1.0e-15 * ub_v
            ratio_v = dk_v / ub_v
            max_ratio_l = max(max_ratio_l, ratio_v)
            dk_probes[s_chk] = dk_v
        max_log_bound_ratio = max(max_log_bound_ratio, max_ratio_l)

        dk1_l = dk_probes[s_push_1]
        dk2_l = dk_probes[s_push_2]
        dk3_l = dk_probes[s_push_3]
        r123_f64 = ((s_push_2 - s_push_1) + a_coup * (k21_cf + (dk2_l - dk1_l))) / (
            (s_push_3 - s_push_1) + a_coup * (k31_cf + (dk3_l - dk1_l))
        )
        r123_mp_v = mp_r123_map[l_tag]
        mp_diff_l = abs(r123_f64 - r123_mp_v)
        max_log_mp_diff = max(max_log_mp_diff, mp_diff_l)
        assert mp_diff_l < 1.0e-14
        two_c5_l = (a_coup ** 2) * ((h_log + 1.0) ** 2) + a_coup * mom_exact
        # Direct large-s sum-rule verification of 2*c_5 from tilde_K_L(s) at s = 1e10
        # and explicit unbounded-support check P(phi_L(y) > 10*L) > 0:
        mom1_uv_l = 0.0
        for ua, ub in zip(u_breaks[:-1], u_breaks[1:]):
            seg_uv, _ = quad(
                lambda u_v, lv=l_val: (
                    s_uv_log * lv * math.log1p(math.exp(u_v) / lv)
                    / (s_uv_log + lv * math.log1p(math.exp(u_v) / lv))
                ) * _w_log_u(u_v),
                ua,
                ub,
                epsabs=1e-13,
                epsrel=1e-13,
                limit=300,
            )
            mom1_uv_l += float(seg_uv)
        two_c5_uv_l = (
            (a_coup ** 2) * ((h_log + 1.0) ** 2)
            + a_coup * mom1_uv_l
            - (a_coup ** 2) * (h_log + 1.0) * mom1_uv_l / s_uv_log
        ) / (
            1.0 + a_coup * (h_log + 1.0) / s_uv_log - a_coup * mom1_uv_l / (s_uv_log ** 2)
        )
        two_c5_uv_rel_l = abs(two_c5_uv_l - two_c5_l) / two_c5_l
        assert mom1_uv_l < mom_exact and two_c5_uv_rel_l < 1.0e-4
        max_log_c5_uv_rel_err = max(max_log_c5_uv_rel_err, two_c5_uv_rel_l)

        u_tail_10l = math.log(l_val) + math.log(math.expm1(10.0))
        tail_mass_10l, _ = quad(_w_log_u, u_tail_10l, 120.0, epsabs=0.0, epsrel=1e-12, limit=200)
        tail_mass_10l = float(tail_mass_10l)
        assert tail_mass_10l > 1.0e-4
        min_log_tail_mass = min(min_log_tail_mass, tail_mass_10l)

        log_push_rows.append({
            "L_scale": l_val,
            "first_moment_exact": mom_exact,
            "first_moment_quad": mom_quad,
            "first_moment_abs_err": mom_abs_err,
            "first_moment_rel_err": mom_rel_err,
            "two_c5_finite": two_c5_l,
            "two_c5_uv_asymptotic_s1e10": two_c5_uv_l,
            "two_c5_uv_rel_err": two_c5_uv_rel_l,
            "tail_mass_phi_gt_10L": tail_mass_10l,
            "dk_s1": dk1_l,
            "max_dk_over_s_div_L": max_ratio_l,
            "r123_f64_at_T_1e_9": float(r123_f64),
            "r123_mp50_at_T_1e_9": r123_mp_v,
            "r123_f64_vs_mp50_err": mp_diff_l,
            "mp50_quad_conv_err": mp_conv_map[l_tag],
            "mp50_dk_rel_conv_err": mp_dk_conv_map[l_tag],
        })

    assert abs(log_push_rows[0]["first_moment_exact"] - 1.732867951) < 1.0e-9
    assert abs(log_push_rows[1]["first_moment_exact"] - 36.779211345) < 1.0e-9
    assert abs(log_push_rows[2]["first_moment_exact"] - 620.214276310) < 1.0e-9
    assert abs(log_push_rows[0]["r123_f64_at_T_1e_9"] - 0.526266347898) < 1.0e-11
    assert abs(log_push_rows[1]["r123_f64_at_T_1e_9"] - 0.526266347946) < 1.0e-11
    assert abs(log_push_rows[2]["r123_f64_at_T_1e_9"] - 0.526266347946) < 1.0e-11
    assert all(abs(r["r123_f64_at_T_1e_9"] - r123_t0_exact) < 1.0e-6 for r in log_push_rows)
    assert max_log_bound_ratio <= 1.0

    return {
        "three_distinct_baths": bath_rows,
        "nonuniform_matsubara_counterexample": nonunif_counterexample,
        "ir_ratios": ir_ratios,
        "thermal_cft_r123_control": thermal_cft_ctrl,
        "c5_uv_divergence": uv_rows,
        "pushed_measure_cutoff_family": {
            "alpha": alpha,
            "T_probe": t_push,
            "r123_spread_across_L": r123_push_spread,
            "rows": pushed_rows,
        },
        "log_pushforward_unbounded_family": {
            "alpha": alpha,
            "s0": s0,
            "a_coup": a_coup,
            "h_bare": h_log,
            "T_probe": t_push,
            "r123_t0_limit_exact": r123_t0_exact,
            "r123_t0_limit_mp50_str": mp_r123_lim_str,
            "max_first_moment_rel_err": max_log_mom_err,
            "max_f64_vs_mp50_err": max_log_mp_diff,
            "max_dk_over_s_div_L": max_log_bound_ratio,
            "max_two_c5_uv_rel_err": max_log_c5_uv_rel_err,
            "min_tail_mass_phi_gt_10L": min_log_tail_mass,
            "rows": log_push_rows,
        },
    }


def main():
    print("=== SU(N) HAAR COLLAPSE, PLANAR MOMENTUM, NON-GAUSSIAN YM & STIELTJES BATHS ===")
    haar = verify_haar_collapse()
    print(f"[PASS] Exact Haar rationals: c2={haar['c2_exact']}, c3={haar['c3_exact']} (2D quad err={haar['c3_quad_err']:.2e})")
    print(f"       c4={haar['c4_exact']}")
    print(
        f"[PASS] Haar collapse exponent: gamma_lb={haar['gamma_lb']:.8f} | "
        f"Newton gamma_*={haar['gamma_star_4pt']:.6f} (3pt={haar['gamma_star_3pt']:.6f}) | "
        f"Chebyshev single-arc b*={haar['chebyshev_b_star']:.12f}, gamma_*={haar['chebyshev_gamma_star']:.12f} | "
        f"log10(c_10)~{haar['log10_c10_saddle_est']:.1f}"
    )
    f_rows = haar["full_circle_kernel_fourier"]
    print(
        f"[PASS] Full-circle kernel non-convexity (odd harmonics < 0): "
        f"n=1:{f_rows[0]['exact_coeff']:+.4f} (quad={f_rows[0]['quad_coeff']:+.4f}), "
        f"n=3:{f_rows[2]['exact_coeff']:+.4f} (quad={f_rows[2]['quad_coeff']:+.4f}) | "
        f"free nonnegative ratio int F/int|F| = {haar['haar_projection_vs_ratio'][-1]['free_ratio_intF_over_intAbsF']:.12f}"
    )
    erc = haar["exact_rational_certifications"]
    g38 = erc["gamma_enclosure_K38"]
    g44 = erc["gamma_enclosure_K44"]
    b44 = erc["b_star_enclosure_m8_K44"]
    m16c = erc["m16_K103_certification"]
    o1n = erc["o1n_rate_constants"]
    c10b = erc["c10_bounds"]
    c10w = erc["c10_wick_4th_order_bounds"]
    print(
        f"[PASS] Pure-Fraction global minimizer gamma enclosure (a1={erc['a1_exact']}, a2={erc['a2_exact']}, "
        f"pos_sum={erc['candidate_positivity_sum_float']:.6f}<1):"
    )
    print(
        f"       K0=38: gamma in [{g38['gamma_lo_str20']}, {g38['gamma_hi_str20']}] "
        f"(width={g38['width_float']:.3e}, G_ub={g38['G_ub_float']:.3e})"
    )
    print(
        f"       K0=44: gamma in [{g44['gamma_lo_str20']}, {g44['gamma_hi_str20']}] "
        f"(width={g44['width_float']:.3e}, rounded={erc['gamma_rounded_6dp']})"
    )
    print(
        f"       m=8, K0=44 endpoint b_* (|b-b_*|<=6H/a_1): b_* in [{b44['b_lo_str12']}, {b44['b_hi_str12']}] "
        f"(pre-round width<={b44['width_pre_round_ub_sci3']}, rounded={b44['b_rounded_6dp']})"
    )
    print(
        f"[PASS] Pure-Fraction m=16, K=103 high-precision cert (pos_sum={m16c['positivity_sum_float']:.6f}<1, "
        f"H_ub={m16c['H_ub_float']:.8e}<={m16c['H_ub_sci3']}, R_E<={m16c['R_E_ub_sci3']}, R_ln<={m16c['R_ln_ub_sci3']}):"
    )
    print(
        f"       b_* in [{m16c['b_lo_str22']}, {m16c['b_hi_str22']}] "
        f"(6H/a_1 pre-round width<={m16c['b_width_pre_round_ub_sci3']}, 1e22 ints: [{m16c['b_floor_int_1e22']}, {m16c['b_ceil_int_1e22']}])"
    )
    print(
        f"       b_* (max-principle 2H/9) in [{m16c['b_lo_max_str26']}, {m16c['b_hi_max_str26']}] "
        f"(pre-round width<={m16c['b_max_width_pre_round_ub_sci3']})"
    )
    print(
        f"       gamma in [{m16c['gamma_lo_str45']}, {m16c['gamma_hi_str45']}] "
        f"(pre-round width<={m16c['gamma_width_pre_round_ub_sci3']})"
    )
    print(
        f"       Sharpened (m0={m16c['m0_sharp_exact']}, D<={m16c['D_l2_ub_sci8']}, "
        f"w_K<={m16c['w_K_moment_sci8']}, R_E_sharp<={m16c['R_E_sharp_ub_sci8']}, "
        f"improve>={m16c['gamma_sharp_improve_factor_int']}x):"
    )
    print(
        f"       b_* (H/m0) in [{m16c['b_lo_sharp_str28']}, {m16c['b_hi_sharp_str28']}] "
        f"(pre-round width<={m16c['b_sharp_width_pre_round_ub_sci8']})"
    )
    print(
        f"       gamma (D/(2m0)+w_K) in [{m16c['gamma_lo_sharp_str51']}, {m16c['gamma_hi_sharp_str51']}] "
        f"(pre-round width<={m16c['gamma_sharp_width_pre_round_ub_sci8']})"
    )
    print(
        f"[PASS] Pure-Fraction arcsine-scaling tangent counterexample (X=cos(Theta)/4, nu_1=Law(2X)): "
        f"LHS in [{m16c['arcsine_ce_lhs_lo_str12']}, {m16c['arcsine_ce_lhs_hi_str12']}] < 0 < "
        f"RHS in [{m16c['arcsine_ce_rhs_lo_str12']}, {m16c['arcsine_ce_rhs_hi_str12']}]"
    )
    print(
        f"[PASS] Pure-Fraction O(1/N) rate constants (gamma - 4/N <= F_N^H <= gamma + 7/N, N >= 2): "
        f"2*gamma <= {o1n['three_minus_ln2_plus_pi2_over_6_ub_str9']} < ln128={o1n['ln_128_lb_str9']}, "
        f"cos_lb={o1n['cos_lower_bound_lb_str9']}>1/8, L<={o1n['arc_length_2arccos_1_8_ub_str9']}<pi, "
        f"ln(257L)<={o1n['ln_257_L_ub_str9']}<7, lower_const<={o1n['two_plus_ln_9_2_plus_8ln_18_17_ub_str9']}<4"
    )
    print(
        f"[PASS] Pure-Fraction deterministic c_10 bounds (1st-order, ZERO RNG, q10*C9={c10b['q10_C9_ub_float']:.3e}<6.2e-73, "
        f"Z_u={c10b['Z_u_exact']}, p_bad={c10b['p_bad_float']:.3e}, J={c10b['J_lower_float']:.9f}): "
        f"c_10 in [{c10b['c10_lo_outward_str']}, {c10b['c10_hi_outward_str']}] "
        f"(1e69 ints: [{c10b['floor_c10_lo_1e69']}, {c10b['ceil_c10_hi_1e69']}]) | "
        f"log10(c_10) in [{c10b['log10_c10_lo_str6']}, {c10b['log10_c10_hi_str6']}] "
        f"(vs leading -100*gamma/ln10 = {c10b['leading_neg_100gamma_over_ln10_hi']:.5f})"
    )
    print(
        f"[PASS] Pure-Fraction GUE Wick 4th-moment c_10 bounds (ZERO RNG, k_cut={c10w['k_cut']}, B0={c10w['B0_exact']}, "
        f"memo={c10w['wick_memo_states']}, mu={c10w['mu_float']:.9f}, v2={c10w['v2_float']:.9f}, "
        f"v3={c10w['v3_float']:+.9f}, v4={c10w['v4_float']:.9f}):"
    )
    print(
        f"       c_10 in [{c10w['c10_lo_outward_str8']}, {c10w['c10_hi_outward_str8']}] "
        f"(1e72 ints: [{c10w['floor_c10_lo_1e72']}, {c10w['ceil_c10_hi_1e72']}], rel_width<={c10w['rel_width_ub_sci6']}) | "
        f"log10(c_10) in [{c10w['log10_c10_lo_str8']}, {c10w['log10_c10_hi_str8']}] "
        f"(-log10 in [{c10w['neg_log10_c10_lo_str4']}, {c10w['neg_log10_c10_hi_str4']}])"
    )
    for xck in erc["small_n_crosschecks"]:
        print(
            f"       N={xck['N']} 1st-order rational cross-check: "
            f"{xck['c_lo_float']:.6e} <= c_{xck['N']}={xck['c_exact_float']:.6e} <= {xck['c_hi_float']:.6e}"
        )
    for wxck in c10w["small_n_crosschecks"]:
        print(
            f"       N={wxck['N']} Wick 4th-order rational cross-check: "
            f"{wxck['c_lo_float']:.8e} <= c_{wxck['N']}={wxck['c_exact_float']:.8e} <= {wxck['c_hi_float']:.8e} "
            f"(rel_width={wxck['rel_width_float']:.3e})"
        )

    planar = verify_uniform_holonomy_planar_momentum()
    print(f"\n--- Uniform-in-Holonomy Gaussian Planar Momentum Bound (65536-pt FFT; max diff vs 16384-pt = {planar['max_fft_65536_vs_16384_diff']:.2e}) ---")
    for label in ("free_small_omega_001", "self_consistent_9d_ym"):
        reg = planar[label]
        r0 = reg["rows"][0]
        r_gww75 = reg["rows"][2]
        r_delta = reg["rows"][-1]
        cat_e = reg["u1_0_catalan_abs_err"]
        print(
            f"[PASS] {label:22s} (m={reg['mass']:.4f}): u1=0 (r1={r0['r1']:.8f}, r8={r0['r8']:.8f}, r32={r0['r32']:.8f}; "
            f"Catalan err<={max(cat_e.values()):.2e}) | "
            f"r32(u1=0.75)={r_gww75['r32']:.5f}, r32(u1=1)={r_delta['r32']:.5f} <= ub={reg['uniform_ub_str5']}"
        )

    q1d = verify_quartic_1d_non_gaussian()
    print("\n--- Non-Gaussian Refutation Experiment ---")
    print(
        f"[PASS] 1D Quartic H=0.5 P^2 + X^4 (beta=4): kappa4={q1d['kappa4_std']:+.5f} (<0 dip), "
        f"mu_16/Gauss={q1d['gauss_ratios_k1_to_8'][-1]:.3f} (super-Gaussian overshoot, Fock err={q1d['fock_100_vs_120_max_rel_err']:.2e})"
    )

    ed_su2 = verify_d2_su2_ym_exact_diag()
    cs = ed_su2["coupling_spec"]
    ts = ed_su2["truncation_spec"]
    print(
        f"[PASS] D=2 Bosonic SU(2) YM Exact Diag [{ed_su2['hamiltonian_spec']}; "
        f"lambda={cs['lambda']:.1f}, g^2=lambda/N={cs['g2']:.1f}, beta={cs['beta']:.1f}, w0={cs['w0']:.2f}; "
        f"singlet n_cut={ts['singlet']['n_cut']}, J_max={ts['singlet']['J_max']}; "
        f"ungauged n_cut={ts['ungauged']['n_cut']}, J_max={ts['ungauged']['J_max']}]:"
    )
    print(
        f"       Racah err={ed_su2['racah_6j_max_err']:.2e} | n_cut=12 vs 14 rel shifts: "
        f"E0={ed_su2['singlet_ncut12_vs_14_e0_rel']:.6f}, mu2={ed_su2['singlet_ncut12_vs_14_mu2_rel']:.6f}, "
        f"k4={ed_su2['singlet_ncut12_vs_14_k4_rel']:.6f}, "
        f"mu12/G3={ed_su2['singlet_ncut12_vs_14_mu12_over_g3_rel']:.6f}, "
        f"raw_mu12={ed_su2['singlet_ncut12_vs_14_raw_mu12_rel']:.6f}"
    )
    for r in ed_su2["omega_sweep"]:
        s = r["singlet_u1_0"]
        u = r["ungauged_u1_1"]
        print(
            f"  Omega={r['omega']:.2f}: SINGLET(u1=0) k4_1d={s['kappa4_1d_component']:+.4f}, "
            f"mu12/G3={s['gauss3d_ratios'][-1]:6.2f} | "
            f"UNGAUGED(u1=1) k4_1d={u['kappa4_1d_component']:+.4f}, mu12/G3={u['gauss3d_ratios'][-1]:5.2f}"
        )

    hmc_sun = verify_d2_sun_ym_hmc_raoblackwell(su2_ed_ungauged_02=ed_su2["omega_sweep"][1]["ungauged_u1_1"])
    print(
        f"[PASS] D=2 Bosonic SU(N) YM Fourier-Accelerated Rao-Blackwellized HMC "
        f"(Omega=0.2, beta=2.0, Nt=16; free-HO err={hmc_sun['free_ho_abs_err']:.2e}, "
        f"N=2 ED match={hmc_sun['su2_n2_ed_match_sigma']:.2f} sigma):"
    )
    for r in hmc_sun["runs"]:
        print(
            f"  N={r['N']}, u1={r['u1']:.2f} (<cos th>_N={r['realized_mean_cos']:.5f}, acc={r['acceptance']:.2f}, "
            f"tau_S={r['tau_int_S']:.3f}, tau_(S-mean(S))^2={r['tau_int_sq_centered']:.3f}, "
            f"tau_k4_lin={r['tau_int_k4_linearized']:.3f}): "
            f"E[P_T^2]={r['mean_pT2']:.4f}+/-{r['se_pT2']:.4f} | "
            f"kappa4_std={r['kappa4_std']:+.5f}+/-{r['se_kappa4']:.5f} (N^2*k4={r['n2_times_kappa4']:.3f}+/-{r['se_n2_times_kappa4']:.3f})"
        )
    sq_taus = [r["tau_int_sq_centered"] for r in hmc_sun["runs"]]
    lin_taus = [r["tau_int_k4_linearized"] for r in hmc_sun["runs"]]
    print(
        f"  Autocorrelation ranges across all 8 runs: "
        f"(S - mean(S))^2 tau_int = [{min(sq_taus):.3f}, {max(sq_taus):.3f}] | "
        f"linearized kappa_4 ratio tau_int = [{min(lin_taus):.3f}, {max(lin_taus):.3f}]"
    )
    c2 = hmc_sun["chi2_constant_n2_kappa4"]
    print(
        f"  Power-law kappa_4=A*N^(-p) chi^2/dof [p=2.0 vs p=1.5]: "
        f"u1=0.75 N>=2 {c2['u1_075_N_ge_2']['chi2']:.4f}/{c2['u1_075_N_ge_2']['dof']} vs {c2['u1_075_N_ge_2_p15']['chi2']:.4f}/{c2['u1_075_N_ge_2_p15']['dof']} | "
        f"u1=0.75 N>=4 {c2['u1_075_N_ge_4']['chi2']:.4f}/{c2['u1_075_N_ge_4']['dof']} vs {c2['u1_075_N_ge_4_p15']['chi2']:.4f}/{c2['u1_075_N_ge_4_p15']['dof']} | "
        f"u1=1.00 N>=2 {c2['u1_100_N_ge_2']['chi2']:.4f}/{c2['u1_100_N_ge_2']['dof']} vs {c2['u1_100_N_ge_2_p15']['chi2']:.4f}/{c2['u1_100_N_ge_2_p15']['dof']}"
    )

    stj = verify_collective_bath_stieltjes()
    print("\n--- Collective-Bath Stieltjes Non-Uniqueness & IR/UV Discriminators ---")
    for b in stj["three_distinct_baths"]:
        print(
            f"  Bath p={b['p_exponent']:.1f}: max_G_err={b['max_g_rel_err']:.2e} | "
            f"2c3_err={b['two_c3_err']:.2e} | Gamma(p)zeta(p)={b['thermo_prefactor_exact']:.6f} "
            f"(quad rel_err={b['quad_prefactor_max_rel_err']:.2e}, slope={b['quad_fitted_energy_exponent']:.6f}) | "
            f"finite-M exp ratio={b['finite_m_low_T_exp_ratio']:.6f}"
        )
    nu_ce = stj["nonuniform_matsubara_counterexample"]
    nu_fm1 = nu_ce["finite_first_moment_nu_T_bath"]
    print(
        f"[PASS] Non-uniform Matsubara counterexample (alpha=2/5, separate inf-first-moment bath): R_123 -> {nu_ce['r123_limit_exact']:.8f} "
        f"!= {nu_ce['r123_uniform_model_bath']:.8f} (at T=1e-7: {nu_ce['temperature_sweep'][-1]['r123']:.8f}, "
        f"fixed s=1 diff={nu_ce['temperature_sweep'][-1]['fixed_s1_diff']:.2e})"
    )
    print(
        f"[PASS] Finite-first-moment positive-measure bath nu_T (m={nu_fm1['m_atom']:.6f}, first_moment(nu_0)={nu_fm1['first_moment_nu_0']:.6f}, "
        f"max series rem={nu_fm1['max_j_series_rem_ub']:.2e}): "
        f"T=1e-3 nu_0={nu_fm1['temperature_sweep'][0]['r123_fixed_nu_0']:.8f} / nu_T={nu_fm1['temperature_sweep'][0]['r123_temp_dep_nu_T']:.8f} | "
        f"T=1e-7 nu_0={nu_fm1['temperature_sweep'][-1]['r123_fixed_nu_0']:.8f} / nu_T={nu_fm1['temperature_sweep'][-1]['r123_temp_dep_nu_T']:.8f}"
    )
    print(
        f"[PASS] IR ratio R_123: model bath alpha=2/5 -> {stj['ir_ratios']['model_bath_alpha_2_5']['r123_exact_formula']:.8f} | "
        f"D0 quad alpha=3/5 -> {stj['ir_ratios']['d0_quad_alpha_3_5']['r123_exact_formula']:.8f} | "
        f"alpha=1 -> {stj['ir_ratios']['analytic_alpha_1']['r123_exact_formula']:.6f} | "
        f"alpha->0+ -> {stj['ir_ratios']['marginal_alpha_1e_6']['r123_exact_formula']:.8f}"
    )
    cft_c = stj["thermal_cft_r123_control"]["cases"]
    print(
        f"[PASS] Thermal 1D CFT propagator control (vs uniform model bath alpha=2/5 {stj['thermal_cft_r123_control']['r123_uniform_model_bath_alpha_2_5']:.8f}): "
        f"Delta=1/10 (G^-1~n^(4/5)) R_123={cft_c['delta_1_10_model_inv_match']['r123_Ginv_exact']}={cft_c['delta_1_10_model_inv_match']['r123_Ginv_float']:.8f} | "
        f"Delta=7/10 (G~n^(2/5)) R_123(G^-1)={cft_c['delta_7_10_uv_2_5']['r123_Ginv_exact']}={cft_c['delta_7_10_uv_2_5']['r123_Ginv_float']:.8f}, "
        f"R_123(G)={cft_c['delta_7_10_uv_2_5']['r123_G_exact']}={cft_c['delta_7_10_uv_2_5']['r123_G_float']:.8f} | "
        f"Delta=-1/2 (alpha=1) R_123={cft_c['delta_neg_1_2_analytic']['r123_Ginv_exact']}={cft_c['delta_neg_1_2_analytic']['r123_Ginv_float']:.6f}"
    )
    for u_r in stj["c5_uv_divergence"]:
        print(
            f"  UV c_5 divergence (alpha={u_r['alpha']:.1f}, y=omega^2<=Lambda_UV, energy scale sqrt(Lambda_UV)={u_r['omega_uv_sqrt_lambda_max']:.3e}): "
            f"measured slope={u_r['measured_slope']:.5f} (exact 1-alpha={u_r['expected_slope']:.5f})"
        )
    pm_fam = stj["pushed_measure_cutoff_family"]
    print(
        f"[PASS] K_L pushed-measure finite-c_5 cutoff family (alpha={pm_fam['alpha']:.1f}, T={pm_fam['T_probe']:.0e}, "
        f"R_123 spread={pm_fam['r123_spread_across_L']:.2e}):"
    )
    for pr in pm_fam["rows"]:
        print(
            f"  L={pr['L_cutoff']:7.1f}: first_moment={pr['first_moment_L']:10.6f} "
            f"(tail_atom={pr['tail_atom_weight']:.6f}) | R_123(T=1e-9)={pr['r123_at_T_1e_9']:.8f}"
        )
    lp_fam = stj["log_pushforward_unbounded_family"]
    print(
        f"[PASS] Unbounded-support log pushforward phi_L(y)=L*ln(1+y/L) "
        f"(alpha={lp_fam['alpha']:.1f}, s0={lp_fam['s0']:.1f}, a={lp_fam['a_coup']:.1f}, h={lp_fam['h_bare']:.1f}, "
        f"T={lp_fam['T_probe']:.0e}; T->0 limit={lp_fam['r123_t0_limit_exact']:.12f}, "
        f"max f64-vs-mp50 err={lp_fam['max_f64_vs_mp50_err']:.2e}, max (dK)/(s/L)={lp_fam['max_dk_over_s_div_L']:.6f} <= 1):"
    )
    for lr in lp_fam["rows"]:
        print(
            f"  L={lr['L_scale']:7.1f}: mom1_exact={lr['first_moment_exact']:13.9f} "
            f"(u-quad rel_err={lr['first_moment_rel_err']:.2e}) | 2c_5={lr['two_c5_finite']:11.6f} "
            f"(s=1e10 rel={lr['two_c5_uv_rel_err']:.2e}, tail>10L={lr['tail_mass_phi_gt_10L']:.3e}) | "
            f"R_123(T=1e-9)={lr['r123_f64_at_T_1e_9']:.12f} (mp50={lr['r123_mp50_at_T_1e_9']:.12f}, "
            f"err={lr['r123_f64_vs_mp50_err']:.2e}, mp50_dk_conv={lr['mp50_dk_rel_conv_err']:.2e})"
        )

    summary = {
        "script": "verify_haar_collapse_planar_momentum_stieltjes.py",
        "haar_collapse": haar,
        "uniform_holonomy_planar": planar,
        "non_gaussian_1d_quartic": q1d,
        "non_gaussian_d2_su2_ed": ed_su2,
        "non_gaussian_d2_sun_hmc": hmc_sun,
        "collective_bath_stieltjes": stj,
        "all_checks_passed": bool(
            haar["c3_quad_err"] < 1e-15
            and abs(haar["chebyshev_gamma_star"] - 1.488056684174) < 1e-10
            and abs(haar["chebyshev_b_star"] - 0.922612972423) < 1e-10
            and g38["width_float"] < 1e-15
            and g44["width_float"] < 1e-18
            and b44["width_pre_round_ub_float"] < 5e-11
            and m16c["b_width_pre_round_ub_float"] < 1e-22
            and m16c["gamma_width_pre_round_ub_float"] < 1e-44
            and m16c["b_sharp_width_pre_round_ub_float"] < 7.89e-25
            and m16c["gamma_sharp_width_pre_round_ub_float"] < 2.54e-49
            and m16c["gamma_sharp_improve_factor_int"] >= 12194
            and o1n["ln_257_L_ub"] < 7.0
            and o1n["two_plus_ln_9_2_plus_8ln_18_17_ub"] < 4.0
            and c10b["floor_c10_lo_1e69"] == 863508
            and c10b["ceil_c10_hi_1e69"] == 1677284
            and c10w["floor_c10_lo_1e72"] == 870403912
            and c10w["ceil_c10_hi_1e72"] == 870534700
            and c10w["rel_width_ub_float"] <= 1.503e-4
            and abs(cft_c["delta_1_10_model_inv_match"]["diff_Ginv_vs_uniform_model_bath"]) > 1e-3
            and abs(cft_c["delta_7_10_uv_2_5"]["diff_Ginv_vs_uniform_model_bath"]) > 0.14
            and abs(ed_su2["singlet_ncut12_vs_14_mu12_over_g3_rel"] - 0.048609) < 1e-5
            and abs(ed_su2["singlet_ncut12_vs_14_raw_mu12_rel"] - 0.066150) < 1e-5
            and planar["max_fft_65536_vs_16384_diff"] < 2e-6
            and q1d["kappa4_std"] < -0.15
            and q1d["gauss_ratios_k1_to_8"][-1] > 10.0
            and ed_su2["omega_sweep"][-1]["singlet_u1_0"]["gauss3d_ratios"][-1] > 20.0
            and hmc_sun["free_ho_abs_err"] < 1e-4
            and hmc_sun["su2_n2_ed_match_sigma"] < 3.0
            and all(r["kappa4_std"] > 0.0 and r["tau_int"] < 6.0 and r["tau_int_k4_linearized"] < 6.0 for r in hmc_sun["runs"])
            and all(b["max_g_rel_err"] < 1e-12 and b["quad_prefactor_max_rel_err"] < 1e-10 for b in stj["three_distinct_baths"])
            and abs(nu_ce["r123_limit_exact"] - 0.57575872) < 1e-7
            and abs(nu_fm1["temperature_sweep"][-1]["r123_fixed_nu_0"] - nu_ce["r123_uniform_model_bath"]) < 1e-7
            and abs(nu_fm1["temperature_sweep"][-1]["r123_temp_dep_nu_T"] - nu_ce["r123_limit_exact"]) < 1e-7
            and nu_fm1["max_j_series_rem_ub"] < 1e-25
            and all(abs(u["measured_slope"] - u["expected_slope"]) < 2e-2 for u in stj["c5_uv_divergence"])
            and pm_fam["r123_spread_across_L"] < 1e-9
            and abs(pm_fam["rows"][0]["r123_at_T_1e_9"] - 0.52626635) < 1e-7
            and lp_fam["max_first_moment_rel_err"] < 1e-12
            and lp_fam["max_f64_vs_mp50_err"] < 1e-14
            and lp_fam["max_dk_over_s_div_L"] <= 1.0
            and lp_fam["max_two_c5_uv_rel_err"] < 1e-4
            and lp_fam["min_tail_mass_phi_gt_10L"] > 1e-4
        ),
    }
    print("JSON_SUMMARY_START")
    print(json.dumps(summary, indent=2, sort_keys=True, ensure_ascii=True))
    print("JSON_SUMMARY_END")


if __name__ == "__main__":
    main()
