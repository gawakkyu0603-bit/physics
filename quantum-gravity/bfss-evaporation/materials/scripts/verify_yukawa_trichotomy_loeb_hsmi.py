#!/usr/bin/env python3
"""
verify_yukawa_trichotomy_loeb_hsmi.py

Independent deterministic verification of:
  1. 16F BFSS all-N uniform Yukawa logarithmic energy bound: exact Gaussian trial energy
     e_0(a) = (a + Omega^2/a)/4 + lambda/a^2 minimized at a^3 - Omega^2 a = 8 lambda,
     closed-form c_0(Omega, T, lambda), implicit-vs-explicit verification across x in [1e-8, 1e8]
     and Omega in {1, 1e-2, 1e-4, 1e-6}, exact d = N^2 - 1 cancellation in |y| <= sqrt(32 lambda x / 9)
     across N in {2, 3, 5, 10, 100}, and exact Virial sign c_3(Q_12) = 5u - (9/2)y - Omega^2 x.
  2. Nonstandard 3-phase trichotomy (Phase I finite-x, Phase II intermediate runaway,
     Phase III hard Virial runaway capped by the exact all-N logarithmic ceiling
     w <= 2 c_0 + 2 C(T) + 3 T ln(1 + Omega^-2) refuting polynomial blow-up),
     one-way detector converse witness, and 2-atom Loeb UV S-integrability defect witness.
  3. Finite-dimensional ultraproduct HSMI obstruction witnesses: exact strip-kernel identity,
     Banach approximation-number projection contraction & strong* norm bound,
     Takesaki conditional-expectation HSMI kill on decoupled core-bath states,
     trivial inclusion witness, tensor-factor non-cyclicity, and eps -> 0+ Reeh-Schlieder
     norm blow-up R_min(y, eps) -> infinity on an approximate half-sided modular shift model.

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

from functools import reduce
import json
import math
import numpy as np
from scipy.linalg import norm


def _solve_gaussian_a(omega, lam):
    """Exact unique positive root of a^3 - omega^2 * a = 8 * lam via bisection."""
    lo = max(omega, 1e-12)
    hi = omega + (8.0 * lam) ** (1.0 / 3.0) + 2.0
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if mid ** 3 - (omega ** 2) * mid > 8.0 * lam:
            hi = mid
        else:
            lo = mid
    a_opt = 0.5 * (lo + hi)
    e0 = 0.25 * (a_opt + (omega ** 2) / a_opt) + lam / (a_opt ** 2)
    return a_opt, e0


def _c0_explicit(omega, temp, lam):
    _, e0 = _solve_gaussian_a(omega, lam)
    return 2.0 * e0 + math.sqrt(2.0 * lam) + temp * ((16.0 / 9.0) * math.log(2.0) + 1.0 - math.log(3.0 / (4.0 * temp)))


def _boson_gaussian_entropy(nu):
    """Exact maximum von Neumann entropy S(nu) = (nu+1/2)ln(nu+1/2) - (nu-1/2)ln(nu-1/2) for nu >= 1/2,
    evaluated stably via atanh/log1p to avoid large-nu cancellation."""
    if nu <= 0.5 + 1e-15:
        return 0.0
    inv2 = 0.5 / nu
    return math.log(nu) + 2.0 * nu * math.atanh(inv2) + 0.5 * math.log1p(-(inv2 * inv2))


def _solve_u_implicit(x_val, omega, temp, lam):
    """Solve implicit 16F Gibbs-entropy bound u = e_0 + T*((8/9) ln 2 + 1 + 0.5 ln(max(1/4, x*p(u))))
    where p(u) = (4/3) u + sqrt(32 lambda x / 9)."""
    _, e0 = _solve_gaussian_a(omega, lam)
    yuk_term = math.sqrt(32.0 * lam * x_val / 9.0)

    def rhs(u):
        p_ub = (4.0 / 3.0) * u + yuk_term
        xp_eff = max(0.25, x_val * p_ub)
        return e0 + temp * ((8.0 / 9.0) * math.log(2.0) + 1.0 + 0.5 * math.log(xp_eff))

    lo = max(e0, 1e-12)
    hi = max(lo + 1.0, rhs(lo) + 1.0)
    while rhs(hi) > hi:
        hi *= 2.0
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if rhs(mid) > mid:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def _build_spin9_gammas():
    """Real symmetric 16x16 Spin(9) Clifford matrices {gamma^I, gamma^J} = 2 delta^{IJ} I_16."""
    j_m = np.array([[0.0, -1.0], [1.0, 0.0]], dtype=np.float64)
    x_m = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
    z_m = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.float64)
    i2 = np.eye(2, dtype=np.float64)
    tbl = {"I": i2, "J": j_m, "X": x_m, "Z": z_m}
    words = "JJII JXJI JXXJ JXZJ JZIJ JZJX JZJZ XIII ZIII".split()
    gammas = [reduce(np.kron, [tbl[ch] for ch in w]) for w in words]
    i16 = np.eye(16, dtype=np.float64)
    for a, ga in enumerate(gammas):
        assert float(norm(ga - ga.T)) < 1e-14
        for b, gb in enumerate(gammas):
            target = (2.0 if a == b else 0.0) * i16
            assert float(norm(ga @ gb + gb @ ga - target)) < 1e-14
    return gammas


def _su_n_orthonormal_basis(n_col):
    """Build orthonormal Hermitian basis {T_a} of su(N) with Tr(T_a T_b) = delta_{ab}."""
    basis = []
    # Off-diagonal symmetric and antisymmetric pairs
    inv_sqrt2 = 1.0 / math.sqrt(2.0)
    for j in range(n_col):
        for k in range(j + 1, n_col):
            m_sym = np.zeros((n_col, n_col), dtype=np.complex128)
            m_sym[j, k] = inv_sqrt2
            m_sym[k, j] = inv_sqrt2
            basis.append(m_sym)
            m_anti = np.zeros((n_col, n_col), dtype=np.complex128)
            m_anti[j, k] = -1j * inv_sqrt2
            m_anti[k, j] = 1j * inv_sqrt2
            basis.append(m_anti)
    # Cartan diagonal generators
    for r in range(1, n_col):
        diag = np.zeros(n_col, dtype=np.complex128)
        scale = 1.0 / math.sqrt(r * (r + 1))
        diag[:r] = scale
        diag[r] = -r * scale
        basis.append(np.diag(diag))
    return basis


def verify_all_n_yukawa_log_bound():
    """Verify Theorem III.1: Gaussian trial energy, c_0, implicit-vs-explicit bound, d-cancellation, Virial."""
    # 1. Exact check at Omega = T = lambda = 1
    a1, e0_1 = _solve_gaussian_a(1.0, 1.0)
    c0_1 = _c0_explicit(1.0, 1.0, 1.0)
    assert abs(a1 - 2.16631275) < 1e-7
    assert abs(e0_1 - 0.87006901) < 1e-7
    assert abs(c0_1 - 5.67429532) < 1e-6 and c0_1 < 8.0

    # Verify Gaussian entropy inequality S(nu) <= 1 + ln(nu) for nu in [0.5, 1e6]
    max_ent_gap = max(
        _boson_gaussian_entropy(nu) - (1.0 + math.log(nu))
        for nu in [0.5, 0.51, 0.75, 1.0, 2.0, 10.0, 100.0, 1e6]
    )
    assert max_ent_gap <= 1e-15

    # 2. Verify u_implicit(x) <= c_0 + (3/2) T ln(1 + x) across x in [1e-8, 1e8] and Omega sweep (T=1, lam=1)
    x_grid = [1e-8, 1e-4, 1e-2, 1.0, 10.0, 1e3, 1e6, 1e8]
    omega_grid = [1.0, 1e-2, 1e-4, 1e-6]
    temp = 1.0
    lam = 1.0
    min_margin = 1e9
    sweep_summary = []
    for om in omega_grid:
        c0_om = _c0_explicit(om, temp, lam)
        worst_om = 1e9
        for xv in x_grid:
            u_imp = _solve_u_implicit(xv, om, temp, lam)
            u_exp = c0_om + 1.5 * temp * math.log(1.0 + xv)
            margin = u_exp - u_imp
            assert margin > 0.0
            worst_om = min(worst_om, margin)
            min_margin = min(min_margin, margin)
        sweep_summary.append({"omega": om, "c0": c0_om, "min_margin_over_x": worst_om})

    # Also verify exact unclamped physical-domain (Heisenberg xp >= 1/4) decoupling across T in {0.2, 1.0, 4.0}
    min_phys_margin = 1e9
    for t_val in [0.2, 1.0, 4.0]:
        for om in [1.0, 1e-3, 1e-6]:
            _, e0_t = _solve_gaussian_a(om, lam)
            c0_t = _c0_explicit(om, t_val, lam)
            for xv in [0.5, 2.0, 50.0, 1e5]:
                u_imp = _solve_u_implicit(xv, om, t_val, lam)
                p_ub = (4.0 / 3.0) * u_imp + math.sqrt(32.0 * lam * xv / 9.0)
                assert xv * p_ub >= 0.25  # physical Heisenberg uncertainty satisfied without clamping
                u_exp = c0_t + 1.5 * t_val * math.log(1.0 + xv)
                margin_t = u_exp - u_imp
                assert margin_t > 0.0
                min_phys_margin = min(min_phys_margin, margin_t)

    # 3. Verify exact d = N^2 - 1 cancellation in |y| <= sqrt(32 lambda x / 9) across N in {2, 3, 5, 10, 100}
    # Directly compute vectorized commutator sums sum_b ||[X_I, T_b]||_F^2 for N in {2, 3, 5, 10},
    # directly construct the full 16d x 16d real skew-symmetric Spin(9) Yukawa matrix M(X) for N in {2, 3},
    # and directly evaluate the entrywise Weyl-basis commutator sum sum_{j,k} ||[X, E_{jk}]||_F^2 for N = 100.
    rng = np.random.default_rng(20261203)
    gammas = _build_spin9_gammas()
    x_ref = 2.5
    target_yuk_ub = math.sqrt(32.0 * lam * x_ref / 9.0)
    n_cancel_rows = []
    for n_col in [2, 3, 5, 10, 100]:
        d_adj = n_col * n_col - 1
        yuk_op_bound_ratio = None
        if n_col <= 10:
            basis = _su_n_orthonormal_basis(n_col)
            assert len(basis) == d_adj
            basis_arr = np.stack(basis, axis=0)  # (d_adj, N, N)
            # Test Casimir sum_b ||[T_a, T_b]||_F^2 = 2 N directly via vectorized commutators
            sample_idx = list(range(min(d_adj, 6)))
            casimir_errs = []
            for a_idx in sample_idx:
                ta = basis_arr[a_idx]
                comms_a = ta[None, :, :] @ basis_arr - basis_arr @ ta[None, :, :]
                c2_val = float(np.sum(np.abs(comms_a) ** 2))
                casimir_errs.append(abs(c2_val - 2.0 * n_col))
            max_c2_err = max(casimir_errs)
            assert max_c2_err < 1e-11
            # Build random traceless 9D configuration normalized to sum_{I,a} (X_I^a)^2 = 9 d x_ref
            coeffs = rng.normal(size=(9, d_adj))
            coeffs *= math.sqrt(9.0 * d_adj * x_ref / float(np.sum(coeffs ** 2)))
            x_mats = np.tensordot(coeffs, basis_arr, axes=([1], [0]))  # (9, N, N)
            tr_mtm = 0.0
            for axis in range(9):
                x_mat = x_mats[axis]
                comms_x = x_mat[None, :, :] @ basis_arr - basis_arr @ x_mat[None, :, :]
                tr_mtm += (lam / n_col) * 16.0 * float(np.sum(np.abs(comms_x) ** 2))

            # For N = 2, 3: directly construct the full 16d x 16d real skew-symmetric Yukawa matrix M(X)
            if n_col <= 3:
                m_yuk = np.zeros((16 * d_adj, 16 * d_adj), dtype=np.float64)
                g_scale = math.sqrt(lam / n_col)
                for axis in range(9):
                    x_mat = x_mats[axis]
                    # Real skew-symmetric adjoint matrix (ad_X)_{ab} = -i Tr(T_a [X, T_b])
                    ad_x = np.zeros((d_adj, d_adj), dtype=np.float64)
                    for b_i in range(d_adj):
                        comm_xb = x_mat @ basis_arr[b_i] - basis_arr[b_i] @ x_mat
                        for a_i in range(d_adj):
                            val_c = -1j * np.trace(basis_arr[a_i] @ comm_xb)
                            assert abs(val_c.imag) < 1e-12
                            ad_x[a_i, b_i] = float(val_c.real)
                    assert float(norm(ad_x + ad_x.T)) < 1e-12
                    m_yuk += g_scale * np.kron(gammas[axis], ad_x)
                assert float(norm(m_yuk + m_yuk.T)) < 1e-12
                tr_mtm_direct = float(np.sum(m_yuk * m_yuk))
                assert abs(tr_mtm_direct - tr_mtm) / tr_mtm < 1e-12
                # Exact fermionic ground-state energy bound: |<H_Yuk>|/(9d) <= (1/4) ||M(X)||_1 / (9d) <= sqrt(32 lam x / 9)
                svals = np.linalg.svd(m_yuk, compute_uv=False)
                y_exact_max = 0.25 * float(np.sum(svals)) / (9.0 * d_adj)
                assert y_exact_max <= target_yuk_ub + 1e-12
                yuk_op_bound_ratio = y_exact_max / target_yuk_ub
        else:
            # For N = 100 (d = 9999): evaluate the exact Weyl-basis sum sum_{j,k=0}^{N-1} ||[X, E_{jk}]||_F^2
            # directly by constructing each commutator slice (X E_{jk} - E_{jk} X) without assuming 2 N ||X||_F^2.
            raw = rng.normal(size=(n_col, n_col)) + 1j * rng.normal(size=(n_col, n_col))
            x_h = 0.5 * (raw + raw.conj().T)
            x_h -= (np.trace(x_h) / n_col) * np.eye(n_col)
            x_h *= math.sqrt(9.0 * d_adj * x_ref / float(norm(x_h) ** 2))
            # Direct matrix entry sum over all (j, k) of ||X E_{jk} - E_{jk} X||_F^2:
            # For fixed (j, k), M = X E_{jk} - E_{jk} X has nonzero entries ONLY in col k (X[:, j])
            # and row j (-X[k, :]), with overlap at (j, k) equal to X[j, j] - X[k, k].
            direct_comm_sum = 0.0
            for j_idx in range(n_col):
                # Vectorized over all k in 0..N-1 by forming explicit (N, N) row/col matrices for fixed j
                col_j = x_h[:, j_idx]  # length N
                # M_k[p, q] = col_j[p] delta_{qk} - delta_{pj} x_h[k, q]
                # Explicitly assemble the N x N matrix of entries where p != j (col k) + row j
                col_no_j = np.delete(col_j, j_idx)
                col_no_j_sq = float(np.sum(np.abs(col_no_j) ** 2))
                for k_idx in range(n_col):
                    row_j = -x_h[k_idx, :].copy()
                    row_j[k_idx] += x_h[j_idx, j_idx]
                    direct_comm_sum += col_no_j_sq + float(np.sum(np.abs(row_j) ** 2))
            max_c2_err = abs(direct_comm_sum / float(norm(x_h) ** 2) - 2.0 * n_col)
            assert max_c2_err < 1e-10
            tr_mtm = (lam / n_col) * 16.0 * direct_comm_sum

        y_bound = math.sqrt(d_adj * tr_mtm) / (9.0 * d_adj)
        cancel_err = abs(y_bound - target_yuk_ub)
        assert cancel_err < 1e-10
        row_n = {
            "N": n_col,
            "d_adj": d_adj,
            "casimir_err": max_c2_err,
            "y_bound": y_bound,
            "target_sqrt_32lamx_9": target_yuk_ub,
            "cancel_err": cancel_err,
        }
        if yuk_op_bound_ratio is not None:
            row_n["yukawa_exact_op_over_cs_bound"] = yuk_op_bound_ratio
        n_cancel_rows.append(row_n)

    # 4. Exact Virial sign check: p = (4/3)u - y - (1/3)Omega^2 x => c_3(Q_12) = (9p + Omega^2 x)/2 - u = 5u - (9/2)y - Omega^2 x
    virial_errs = []
    for u_v, y_v, om_v, x_v in [(3.5, -0.4, 0.5, 2.0), (1.2, 0.15, 1.0, 0.8), (12.0, -2.1, 0.01, 50.0)]:
        p_v = (4.0 / 3.0) * u_v - y_v - (1.0 / 3.0) * (om_v ** 2) * x_v
        c3_def = 0.5 * (9.0 * p_v + (om_v ** 2) * x_v) - u_v
        c3_vir = 5.0 * u_v - 4.5 * y_v - (om_v ** 2) * x_v
        virial_errs.append(abs(c3_def - c3_vir))
    max_vir_err = max(virial_errs)
    assert max_vir_err < 1e-14

    return {
        "a_opt_11": a1,
        "e0_11": e0_1,
        "c0_111": c0_1,
        "max_boson_entropy_gap": max_ent_gap,
        "min_explicit_margin": min_margin,
        "min_multi_T_physical_margin": min_phys_margin,
        "omega_sweep": sweep_summary,
        "d_cancellation": n_cancel_rows,
        "max_virial_sign_err": max_vir_err,
    }


def verify_nonstandard_trichotomy_and_loeb():
    """Verify Theorem III.2: 3-phase trichotomy, Phase III log ceiling, converse failure, Loeb UV defect."""
    temp = 1.0
    lam = 1.0
    # Unconditional constant C(T) = (6T ln(6T) - 6T + 1) / 4 >= 0
    c_temp = 0.25 * (6.0 * temp * math.log(6.0 * temp) - 6.0 * temp + 1.0)
    assert c_temp > 0.0

    # Verify inequality (3/2) T ln(1 + 2w) <= (1/2) w + C(T) across w in [0, 1e6]
    max_leg_viol = max(
        1.5 * temp * math.log(1.0 + 2.0 * wv) - (0.5 * wv + c_temp)
        for wv in [0.0, 0.1, 1.0, 2.5, 10.0, 100.0, 1e6]
    )
    assert max_leg_viol <= 1e-14

    # Phase I, II, III realizations as eps = Omega -> 0+
    eps_vals = [1e-1, 1e-2, 1e-4, 1e-6]
    phase1_rows = []
    phase2_rows = []
    phase3_rows = []

    for eps in eps_vals:
        c0_e = _c0_explicit(eps, temp, lam)
        # Phase I: x = 2.0 (finite O(1)), w = 0.5 * eps^2 * x -> 0, spectral scale y_typ = 4.0 => delta_1 > 0
        x1 = 2.0
        w1 = 0.5 * (eps ** 2) * x1
        delta1_p1 = 4.0 / (4.0 + 4.0 * (math.pi ** 2) * (temp ** 2))
        phase1_rows.append({"eps": eps, "x": x1, "w": w1, "delta_1": delta1_p1})

        # Phase II: intermediate runaway x = eps^-1 => delta_1 -> 0, YET w = 0.5 * eps -> 0!
        x2 = 1.0 / eps
        w2 = 0.5 * (eps ** 2) * x2
        u2_ub = c0_e + 1.5 * temp * math.log(1.0 + x2)
        r2_ub = 5.0 * u2_ub / x2 + math.sqrt(72.0 * lam / x2)
        d1_p2_ub = r2_ub / (r2_ub + 4.0 * (math.pi ** 2) * (temp ** 2))
        phase2_rows.append({"eps": eps, "x": x2, "w": w2, "delta_1_ub": d1_p2_ub})

        # Phase III: hard Virial runaway capped by SUSY positivity w <= u_implicit(2w / eps^2)
        # Solve exact self-consistent worst-case ceiling w_sc = u_implicit(2 w_sc / eps^2)
        lo_w, hi_w = 0.1, 10.0
        while _solve_u_implicit(2.0 * hi_w / (eps ** 2), eps, temp, lam) > hi_w:
            hi_w *= 2.0
        for _ in range(80):
            mid = 0.5 * (lo_w + hi_w)
            if _solve_u_implicit(2.0 * mid / (eps ** 2), eps, temp, lam) > mid:
                lo_w = mid
            else:
                hi_w = mid
        w_sc = 0.5 * (lo_w + hi_w)
        x_sc = 2.0 * w_sc / (eps ** 2)
        # Explicit all-N logarithmic ceiling: w <= 2 c_0 + 2 C(T) + 3 T ln(1 + Omega^-2)
        w_log_ceil = 2.0 * c0_e + 2.0 * c_temp + 3.0 * temp * math.log(1.0 + 1.0 / (eps ** 2))
        assert w_sc <= w_log_ceil
        # Compare against polynomial blow-up trial w_poly = eps^{-0.25}
        w_poly_refute = eps ** (-0.25)
        phase3_rows.append({
            "eps": eps,
            "w_self_consistent": w_sc,
            "w_log_ceiling": w_log_ceil,
            "x_self_consistent": x_sc,
            "ratio_poly_to_ceiling": w_poly_refute / w_log_ceil,
        })

    assert phase1_rows[-1]["w"] < 1e-11 and phase1_rows[-1]["delta_1"] > 0.09
    assert phase2_rows[-1]["w"] < 1e-5 and phase2_rows[-1]["delta_1_ub"] < 1e-3
    assert phase3_rows[-1]["w_self_consistent"] <= phase3_rows[-1]["w_log_ceiling"]
    # At eps = 1e-6, eps^{-0.25} = 31.62 vs ceiling ~ 100; check eps = 1e-12 to see polynomial overtake!
    eps_tiny = 1e-12
    c0_tiny = _c0_explicit(eps_tiny, temp, lam)
    ceil_tiny = 2.0 * c0_tiny + 2.0 * c_temp + 3.0 * temp * math.log(1.0 + 1.0 / (eps_tiny ** 2))
    poly_tiny = eps_tiny ** (-0.25)  # = 1000 >> ceil_tiny (~ 185)
    assert poly_tiny > 5.0 * ceil_tiny

    # Converse failure witness:
    # (a) Single-atom finite x = 1.0 with spectral mass concentrated at y = eta -> 0+
    converse_rows = []
    for eta in [1e-1, 1e-3, 1e-6, 1e-9]:
        d1_eta = eta / (eta + 4.0 * (math.pi ** 2) * (temp ** 2))
        converse_rows.append({"x_finite": 1.0, "y_atom": eta, "delta_1": d1_eta})
    assert converse_rows[-1]["delta_1"] < 1e-10

    # (b) BFSS parity lower bound (y <= 0 => c_3 = (15/4) p - (3/4) y + (1/4) Omega^2 x >= 15/(16 x))
    #     paired with an abstract two-atom spectral measure witness mu = (1/2) delta_{s_1} + (1/2) delta_{2.0}
    #     that satisfies x = 1, c_3 >= 1.0 > 15/16 = 0.9375 while G_zero -> +inf and delta_1 -> 0!
    bfss_parity_c3_lb_x1 = 15.0 / 16.0
    assert abs(bfss_parity_c3_lb_x1 - 0.9375) < 1e-15
    # Directly verify algebraic identity c_3 = (15/4) p - (3/4) y + (1/4) Omega^2 x >= 15/(16 x)
    for x_chk, y_chk, om_chk in ((1.0, 0.0, 0.0), (1.0, -0.5, 0.1), (2.5, -1.2, 0.05)):
        p_min_heis = 1.0 / (4.0 * x_chk)
        u_from_vir = 0.75 * p_min_heis + 0.75 * y_chk + 0.25 * (om_chk ** 2) * x_chk
        c3_from_vir = 5.0 * u_from_vir - 4.5 * y_chk - (om_chk ** 2) * x_chk
        c3_direct = 3.75 * p_min_heis - 0.75 * y_chk + 0.25 * (om_chk ** 2) * x_chk
        assert abs(c3_from_vir - c3_direct) < 1e-14
        assert c3_direct >= 15.0 / (16.0 * x_chk) - 1e-15
    w1_sq = (2.0 * math.pi * temp) ** 2
    two_atom_rows = []
    for s1_val in (1e-2, 1e-4, 1e-6, 1e-9):
        s2_val = 2.0
        c3_two = 0.5 * s1_val + 0.5 * s2_val
        g_zero = 0.5 / s1_val + 0.5 / s2_val
        g_one = 0.5 / (s1_val + w1_sq) + 0.5 / (s2_val + w1_sq)
        d1_two = g_one / g_zero
        assert c3_two > 1.0 and c3_two > bfss_parity_c3_lb_x1
        two_atom_rows.append({
            "s1": s1_val,
            "s2": s2_val,
            "c3": c3_two,
            "G_zero": g_zero,
            "G_1": g_one,
            "delta_1": d1_two,
        })
    assert two_atom_rows[-1]["G_zero"] > 1e8 and two_atom_rows[-1]["delta_1"] < 1e-10

    # Explicit 2-atom Loeb UV S-integrability defect witness:
    # *P_y = (1 - p) delta_{1/2} + p delta_{R^2}, p = (1/2)/(R^2 - 1/2)
    loeb_rows = []
    for r_val in [10.0, 100.0, 1000.0, 1e5]:
        p_uv = 0.5 / (r_val ** 2 - 0.5)
        total_m1 = (1.0 - p_uv) * 0.5 + p_uv * (r_val ** 2)
        loeb_m1 = 0.5  # standard Loeb measure puts mass 1 at y = 1/2
        delta_uv = total_m1 - loeb_m1
        assert abs(total_m1 - 1.0) < 1e-14
        assert abs(delta_uv - 0.5) < 1e-14
        sigmas = {}
        for n_mat in [1, 5, 50]:
            w2 = (2.0 * math.pi * n_mat) ** 2
            sig_n = (1.0 - p_uv) * (0.25 / (0.5 + w2)) + p_uv * ((r_val ** 4) / (r_val ** 2 + w2))
            lim_n = 0.25 / (0.5 + w2) + 0.5
            sigmas[f"n{n_mat}"] = {"sigma_n": sig_n, "limit": lim_n, "err": abs(sig_n - lim_n)}
        loeb_rows.append({"R": r_val, "p_uv": p_uv, "delta_uv": delta_uv, "sigmas": sigmas})
    assert loeb_rows[-1]["sigmas"]["n1"]["err"] < 1e-8
    assert abs(loeb_rows[-1]["sigmas"]["n50"]["sigma_n"] - 0.5) < 1e-4

    return {
        "c_temp": c_temp,
        "max_legendre_violation": max_leg_viol,
        "phase_1": phase1_rows,
        "phase_2": phase2_rows,
        "phase_3": phase3_rows,
        "poly_refutation_at_1e_12": {"ceiling": ceil_tiny, "poly_alpha_025": poly_tiny},
        "converse_failure_witness": converse_rows,
        "bfss_parity_c3_lb_x1": bfss_parity_c3_lb_x1,
        "two_atom_spectral_witness": two_atom_rows,
        "loeb_uv_defect": loeb_rows,
    }


def verify_ultraproduct_hsmi_obstructions():
    """Verify Theorem III.3: strip-kernel, Banach projection contraction, Takesaki kill, and witnesses."""
    rng = np.random.default_rng(20261204)

    # 1. Exact strip-kernel identity on faithful finite-dim matrix algebra M_4(C):
    #    Delta^{1/4} a Omega = int_{-inf}^{inf} (dt / cosh(2 pi t)) (sigma_t(a) Omega + J sigma_t(a^*) Omega)
    #    In GNS space H = M_d(C), Omega = rho^{1/2}, (a Omega) = a rho^{1/2},
    #    Delta^z (x) = rho^z x rho^{-z}, J(x) = x^\dagger.
    d_mat = 4
    h_raw = rng.normal(size=(d_mat, d_mat)) + 1j * rng.normal(size=(d_mat, d_mat))
    h_raw = 0.5 * (h_raw + h_raw.conj().T)
    _, u_eig = np.linalg.eigh(h_raw)
    eigs = np.array([0.50, 0.28, 0.14, 0.08], dtype=np.float64)
    rho = (u_eig * eigs) @ u_eig.conj().T
    rho_12 = (u_eig * (eigs ** 0.5)) @ u_eig.conj().T
    rho_14 = (u_eig * (eigs ** 0.25)) @ u_eig.conj().T
    rho_m14 = (u_eig * (eigs ** (-0.25))) @ u_eig.conj().T

    a_op = rng.normal(size=(d_mat, d_mat)) + 1j * rng.normal(size=(d_mat, d_mat))
    # Exact LHS: Delta^{1/4}(a rho^{1/2}) = rho^{1/4} a rho^{1/4}
    lhs_strip = rho_14 @ a_op @ rho_14

    # Spectral trapezoidal rule on [-12, 12] (sech(24*pi) < 1e-32!)
    n_quad = 2401
    t_grid = np.linspace(-12.0, 12.0, n_quad)
    dt = float(t_grid[1] - t_grid[0])
    weights = dt / np.cosh(2.0 * math.pi * t_grid)
    rhs_strip = np.zeros((d_mat, d_mat), dtype=np.complex128)
    for t_val, w_t in zip(t_grid, weights):
        p_it = (u_eig * (eigs ** (1j * t_val))) @ u_eig.conj().T
        p_mit = p_it.conj().T
        sig_a = p_it @ a_op @ p_mit
        sig_as = p_it @ a_op.conj().T @ p_mit
        # sigma_t(a) Omega + J(sigma_t(a^*) Omega) = sig_a @ rho^{1/2} + (sig_as @ rho^{1/2})^\dagger
        term = sig_a @ rho_12 + (sig_as @ rho_12).conj().T
        rhs_strip += w_t * term

    strip_err = float(norm(lhs_strip - rhs_strip) / norm(lhs_strip))
    assert strip_err < 1e-13

    # 2. Banach approximation-number projection contraction & strong* bound on subalgebra N = M_2 (x) I_2
    # Represent Xi_N(b) = rho^{1/4} (b (x) I_2) rho^{1/4} as a 16 x 4 complex matrix on basis E_{jk} of M_2(C)
    xi_cols = []
    for j in range(2):
        for k in range(2):
            ejk = np.zeros((2, 2), dtype=np.complex128)
            ejk[j, k] = 1.0
            b_emb = np.kron(ejk, np.eye(2, dtype=np.complex128))
            xi_cols.append((rho_14 @ b_emb @ rho_14).reshape(-1))
    xi_mat = np.column_stack(xi_cols)  # shape (16, 4)
    u_svd, s_svd, vh_svd = np.linalg.svd(xi_mat, full_matrices=False)

    # Construct rank-2 non-optimal approximation F = U[:, :2] @ diag(s[:2] * [0.9, 1.15]) @ Vh[:2, :]
    # and orthogonal projection P onto Ran(F) = span(U[:, :2])
    r_rank = 2
    u_r = u_svd[:, :r_rank]
    p_proj = u_r @ u_r.conj().T
    f_approx = u_r @ np.diag(s_svd[:r_rank] * np.array([0.9, 1.15])) @ vh_svd[:r_rank, :]
    rem_proj = (np.eye(16) - p_proj) @ xi_mat
    rem_f = xi_mat - f_approx

    # Check contraction on 200 deterministic unit-operator-norm matrices b in M_2(C)
    max_proj_norm = 0.0
    max_f_norm = 0.0
    max_pointwise_viol = -1e9
    max_strong_star_viol = -1e9
    for _ in range(200):
        b_raw = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        b_op_norm = float(np.linalg.svd(b_raw, compute_uv=False)[0])
        b_unit = b_raw / b_op_norm
        b_vec = b_unit.reshape(-1)
        n_proj = float(norm(rem_proj @ b_vec))
        n_f = float(norm(rem_f @ b_vec))
        max_proj_norm = max(max_proj_norm, n_proj)
        max_f_norm = max(max_f_norm, n_f)
        max_pointwise_viol = max(max_pointwise_viol, n_proj - n_f)

        # Strong* quadratic bound: ||Xi_N(b)||_2^2 <= ||b Omega||_2 * ||b^* Omega||_2
        b_emb = np.kron(b_unit, np.eye(2, dtype=np.complex128))
        xi_b_sq = float(norm(rho_14 @ b_emb @ rho_14) ** 2)
        b_om = float(norm(b_emb @ rho_12))
        bs_om = float(norm(b_emb.conj().T @ rho_12))
        max_strong_star_viol = max(max_strong_star_viol, xi_b_sq - b_om * bs_om)

    assert max_pointwise_viol <= 1e-14
    assert max_proj_norm <= max_f_norm + 1e-14
    assert max_strong_star_viol <= 1e-14

    # 3. Takesaki conditional-expectation HSMI kill on decoupled core-bath rho_core (x) rho_bath
    rho_core = np.diag([0.7, 0.3]).astype(np.complex128)
    rho_bath = np.diag([0.6, 0.4]).astype(np.complex128)
    rho_prod = np.kron(rho_core, rho_bath)
    # Modular flow sigma_t^{rho_prod}(b (x) I) = (rho_core^{it} b rho_core^{-it}) (x) I stays inside N for ALL t!
    b_test = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    b_full = np.kron(b_test, np.eye(2, dtype=np.complex128))
    max_takesaki_leak = 0.0
    for t_val in [-2.5, -0.7, 0.0, 1.3, 4.1]:
        p_it = np.diag(np.diag(rho_prod) ** (1j * t_val))
        flowed = p_it @ b_full @ p_it.conj().T
        # Project via E(X) = Tr_bath((I (x) rho_bath) X) (x) I
        w_f = np.kron(np.eye(2), rho_bath) @ flowed
        e_f = np.kron(np.einsum("aibi->ab", w_f.reshape(2, 2, 2, 2)), np.eye(2))
        max_takesaki_leak = max(max_takesaki_leak, float(norm(flowed - e_f)))
    # Modular Hamiltonian difference (K_M - K_N)(b Omega) on N Omega
    h_prod = -np.diag(np.log(np.diag(rho_prod).real))
    h_core_emb = np.kron(-np.diag(np.log(np.diag(rho_core).real)), np.eye(2))
    om_prod = np.sqrt(rho_prod)
    # K_M(x) = [h_prod, x], K_N(x) = [h_core (x) I, x]
    k_m_act = h_prod @ (b_full @ om_prod) - (b_full @ om_prod) @ h_prod
    k_n_act = h_core_emb @ (b_full @ om_prod) - (b_full @ om_prod) @ h_core_emb
    takesaki_k_diff = float(norm(k_m_act - k_n_act))
    assert max_takesaki_leak < 1e-14
    assert takesaki_k_diff < 1e-14

    # 4. Witness (trivial inclusion N_N = M_N) AND finite-dimensional Borchers HSMI no-go:
    #    (a) On the non-product faithful state rho on M_4(C), N = M implies Delta_M^{-it} Delta_N^{it} = I
    #        for BOTH positive and negative t (two-sided invariance, no half-sided generator).
    #    (b) On ANY finite-dim matrix algebra, the Borchers ax+b superoperator B_K(P) = [K, P] - i P
    #        has smallest singular value sigma_min(B_K) = 1.0 > 0 on M_4(C) (forcing P = 0!).
    k_nonprod = (u_eig * (-np.log(eigs))) @ u_eig.conj().T
    max_triv_unitary_err = 0.0
    for t_val in [-2.5, -0.7, 0.7, 2.5]:
        u_m = (u_eig * (eigs ** (-1j * t_val))) @ u_eig.conj().T
        u_n = (u_eig * (eigs ** (+1j * t_val))) @ u_eig.conj().T
        max_triv_unitary_err = max(max_triv_unitary_err, float(norm(u_m @ u_n - np.eye(d_mat))))
    assert max_triv_unitary_err < 1e-14
    # Build exact 16 x 16 superoperator matrix of B_K(P) = K P - P K - i P
    i_d = np.eye(d_mat, dtype=np.complex128)
    borchers_superop = np.kron(k_nonprod, i_d) - np.kron(i_d, k_nonprod.T) - 1j * np.eye(d_mat * d_mat)
    borchers_sigma_min = float(np.linalg.svd(borchers_superop, compute_uv=False)[-1])
    assert abs(borchers_sigma_min - 1.0) < 1e-13

    # 5. Witness (tensor-factor non-cyclicity) & eps -> 0+ Reeh-Schlieder norm blow-up
    # (a) Product vector on M_2 (x) M_2: N = M_2 (x) I_2 spans dim 4 inside dim 16; unit vector y = |0,0> - |1,1> in bath?
    # Take y = (I_2 (x) Z_orth) @ om_prod normalized where Tr(rho_bath Z_orth) = 0, orthogonal to (M_2 (x) I_2) om_prod!
    z_orth = np.diag([1.0, -0.6 / 0.4]).astype(np.complex128)
    y_noncyc = np.kron(np.eye(2), z_orth) @ om_prod
    y_noncyc = y_noncyc / float(norm(y_noncyc))
    # Verify exact orthogonality <b om_prod, y_noncyc> = 0 for all 4 basis matrices of M_2(C)
    max_ip_noncyc = 0.0
    for j in range(2):
        for k in range(2):
            ejk = np.zeros((2, 2), dtype=np.complex128)
            ejk[j, k] = 1.0
            vec = np.kron(ejk, np.eye(2)) @ om_prod
            max_ip_noncyc = max(max_ip_noncyc, float(abs(np.vdot(vec, y_noncyc))))
    assert max_ip_noncyc < 1e-14

    # (b) Reeh-Schlieder eps -> 0+ operator-norm blow-up R_min(y, eps) -> infinity
    # On entangled cyclic-separating state |Omega_d> = sum_{k=0}^{d-1} c_k |k>_A (x) |k>_B with
    # Unruh-Rindler geometric Schmidt spectrum c_k ~ exp(-pi k / 2) and approximate half-sided shift
    # target vector |y_d> = sum_{k=0}^{d-1} y_k |k>_A (x) |k>_B with y_k ~ (k + 1)^{-1}.
    # Exact convex problem: min { ||a||_op : ||(a (x) I)|Omega> - |y>||_2 <= eps }.
    # For diagonal C, Y, optimal a is diagonal with |a_kk| = min(R, y_k / c_k), so residual squared is
    # err^2(R) = sum_k max(0, y_k - R * c_k)^2.
    rs_rows = []
    d_rs = 16
    k_idx = np.arange(d_rs, dtype=np.float64)
    c_raw = np.exp(-0.5 * math.pi * k_idx)
    c_vec = c_raw / float(norm(c_raw))
    y_raw = 1.0 / (k_idx + 1.0)
    y_vec = y_raw / float(norm(y_raw))

    def min_rs_norm(eps_tol):
        if eps_tol >= float(norm(y_vec)):
            return 0.0
        lo_r, hi_r = 0.0, float(np.max(y_vec / c_vec))
        for _ in range(90):
            mid = 0.5 * (lo_r + hi_r)
            res_sq = float(np.sum(np.maximum(0.0, y_vec - mid * c_vec) ** 2))
            if res_sq > eps_tol * eps_tol:
                lo_r = mid
            else:
                hi_r = mid
        return 0.5 * (lo_r + hi_r)

    for eps_tol in [0.5, 0.25, 0.15, 0.10, 0.05]:
        r_min = min_rs_norm(eps_tol)
        # Verify residual at r_min matches eps_tol
        res_check = math.sqrt(float(np.sum(np.maximum(0.0, y_vec - r_min * c_vec) ** 2)))
        assert abs(res_check - eps_tol) < 1e-10
        rs_rows.append({"eps": eps_tol, "r_min_op_norm": r_min, "residual_check": res_check})

    # Exact finite-d = 16 zero-error saturation norm R_min(0) = max_{0 <= k < 16} (y_k / c_k) < inf
    a_exact_diag = y_vec / c_vec
    r_min_zero = float(np.max(a_exact_diag))
    zero_err_resid = float(norm(a_exact_diag * c_vec - y_vec))
    assert abs(r_min_zero - 8.67701119e8) / 8.67701119e8 < 1e-7
    assert zero_err_resid < 1e-14

    assert rs_rows[-1]["r_min_op_norm"] > 1e5 * rs_rows[0]["r_min_op_norm"]

    # 6. Discrete-spectrum periodic-state no-go construction (full non-diagonal Hermitian matrices):
    #    For any faithful discrete density matrix rho_N = U diag(lambda) U^dag and step h > 0, let
    #    B_N = exp(h * floor(log(rho_N) / h)), rho'_N = B_N / Tr(B_N).
    #    Then exp(-h) rho_N <= rho'_N <= exp(h) rho_N (matrix Loewner order) AND
    #    ||(rho'_N)^{i (2 pi / h)} - e^{i phi_N} I||_op < 1e-14!
    periodic_rows = []
    max_per_unitary_err = 0.0
    max_op_ineq_viol = -1e9
    rng_per = np.random.default_rng(20261205)
    for n_dim in (4, 8, 16, 32):
        # Non-degenerate faithful non-diagonal Hermitian density matrix rho_N = U diag(ev_n) U^dag
        idx_d = np.arange(n_dim, dtype=np.float64)
        raw_ev = np.exp(-0.05 * idx_d - 0.04 * np.sin(idx_d))
        ev_n = raw_ev / float(np.sum(raw_ev))
        z_u = rng_per.normal(size=(n_dim, n_dim)) + 1j * rng_per.normal(size=(n_dim, n_dim))
        u_haar, r_qr = np.linalg.qr(z_u)
        ph_qr = np.diag(r_qr) / np.abs(np.diag(r_qr))
        u_haar = u_haar * ph_qr[None, :]
        rho_n_mat = (u_haar * ev_n) @ u_haar.conj().T
        rho_n_mat = 0.5 * (rho_n_mat + rho_n_mat.conj().T)
        ev_chk, u_chk = np.linalg.eigh(rho_n_mat)
        for h_step in (1.5, 1.0, 0.5):
            k_floor = np.floor(np.log(ev_chk) / h_step)
            b_ev = np.exp(h_step * k_floor)
            tr_b = float(np.sum(b_ev))
            b_mat = (u_chk * b_ev) @ u_chk.conj().T
            rho_p_mat = 0.5 * (b_mat + b_mat.conj().T) / tr_b
            # Full matrix Loewner inequalities: rho'_N - exp(-h) rho_N >= 0 and exp(h) rho_N - rho'_N >= 0
            lo_diff = rho_p_mat - math.exp(-h_step) * rho_n_mat
            hi_diff = math.exp(h_step) * rho_n_mat - rho_p_mat
            lo_viol = float(-np.min(np.linalg.eigvalsh(0.5 * (lo_diff + lo_diff.conj().T))))
            hi_viol = float(-np.min(np.linalg.eigvalsh(0.5 * (hi_diff + hi_diff.conj().T))))
            max_op_ineq_viol = max(max_op_ineq_viol, lo_viol, hi_viol)
            # Periodicity of matrix modular unitary at T_h = 2 pi / h via spectral functional calculus on U_N
            t_per = 2.0 * math.pi / h_step
            phi_n = -t_per * math.log(tr_b)
            mod_u_mat = (u_chk * np.exp(1j * t_per * np.log(b_ev / tr_b))) @ u_chk.conj().T
            phase_ref_mat = np.exp(1j * phi_n) * np.eye(n_dim, dtype=np.complex128)
            per_err = float(norm(mod_u_mat - phase_ref_mat, ord=2))
            max_per_unitary_err = max(max_per_unitary_err, per_err)
            assert lo_viol <= 1e-15 and hi_viol <= 1e-15 and per_err < 1e-14
            periodic_rows.append({
                "N_dim": n_dim,
                "h": h_step,
                "tr_B": tr_b,
                "lo_ineq_viol": lo_viol,
                "hi_ineq_viol": hi_viol,
                "periodic_unitary_op_err": per_err,
            })

    # 7. Two-by-two matrix algebra counterexample to automatic ultraproduct inclusion without
    #    a state-preserving conditional expectation:
    #    Let A = Mat_2(C), B = span{I_2, sigma_x} (2D abelian subalgebra), and rho_n = diag(1 - eps_n, eps_n).
    #    (a) Restricted state rho_n|_B is the faithful tracial state (1/2) I_2 for ALL n (independent of eps_n!),
    #        so the ultraproduct of (B, rho_n|_B) has dimension 2.
    #    (b) Yet in ambient A, a_n = |1><1| lies in the Ocneanu null ideal I_omega since
    #        ||a_n||_{rho_n}^# = sqrt(2 eps_n) -> 0, while x = sigma_x in B pushes a_n OUT of I_omega:
    #        ||rho_n^{1/2} (sigma_x a_n)||_2 = sqrt(1 - eps_n) -> 1 != 0!
    #    (c) Simultaneously, at fixed faithful rho = diag(0.7, 0.3), no rho-preserving conditional
    #        expectation onto B exists: E_tr fails state preservation and Accardi-Cecchini E_rho fails
    #        B-invariance (E_rho(sigma_x) = 2 sqrt(0.21) sigma_x != sigma_x).
    sig_x = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sig_z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    e11 = np.array([[0.0, 0.0], [0.0, 1.0]], dtype=np.complex128)
    mat2_seq_rows = []
    for eps_n in (1e-2, 1e-4, 1e-6, 1e-8):
        rho_n = np.diag([1.0 - eps_n, eps_n]).astype(np.complex128)
        sq_n = np.diag([math.sqrt(1.0 - eps_n), math.sqrt(eps_n)]).astype(np.complex128)
        # Restricted state on B = span{I, sigma_x}: Tr(rho_n * I) = 1, Tr(rho_n * sigma_x) = 0
        tr_b_sx = float(abs(np.trace(rho_n @ sig_x)))
        a_sharp = math.sqrt(float(norm(e11 @ sq_n) ** 2 + norm(sq_n @ e11) ** 2))
        xa = sig_x @ e11
        xa_left = float(norm(sq_n @ xa))
        xa_right = float(norm(xa @ sq_n))
        assert tr_b_sx < 1e-15
        assert abs(a_sharp - math.sqrt(2.0 * eps_n)) < 1e-14
        assert abs(xa_left - math.sqrt(1.0 - eps_n)) < 1e-14
        mat2_seq_rows.append({
            "eps_n": eps_n,
            "a_n_sharp_norm": a_sharp,
            "sigma_x_a_n_left_norm": xa_left,
            "sigma_x_a_n_right_norm": xa_right,
        })
    assert mat2_seq_rows[-1]["a_n_sharp_norm"] < 2e-4 and mat2_seq_rows[-1]["sigma_x_a_n_left_norm"] > 0.9999
    # Fixed faithful state rho_f = diag(0.7, 0.3): E_tr state defect & Accardi-Cecchini E_rho fix defect
    p_f = 0.7
    rho_f = np.diag([p_f, 1.0 - p_f]).astype(np.complex128)
    sq_f = np.diag([math.sqrt(p_f), math.sqrt(1.0 - p_f)]).astype(np.complex128)
    e_tr_sz = 0.5 * (sig_z + sig_x @ sig_z @ sig_x)  # = 0
    etr_state_err = float(abs(np.trace(rho_f @ e_tr_sz) - np.trace(rho_f @ sig_z)))
    # Accardi-Cecchini E_rho(X) on B = span{I, sigma_x} where rho_f|_B = (1/2) I_2 => rho_B^{-1/2} = sqrt(2) I_2:
    # E_rho(X) = 2 * E_tr(rho_f^{1/2} X rho_f^{1/2})
    mid_sx = sq_f @ sig_x @ sq_f
    ac_sx = 2.0 * 0.5 * (mid_sx + sig_x @ mid_sx @ sig_x)
    ac_scale = float(np.real(ac_sx[0, 1]))
    ac_fix_err = float(norm(ac_sx - sig_x))
    assert abs(etr_state_err - (2.0 * p_f - 1.0)) < 1e-14
    assert abs(ac_scale - 2.0 * math.sqrt(p_f * (1.0 - p_f))) < 1e-14
    assert ac_fix_err > 0.1
    mat2_counterexample = {
        "ocneanu_multiplier_failure_rows": mat2_seq_rows,
        "etr_state_preservation_defect": etr_state_err,
        "ac_sigma_x_contraction_factor": ac_scale,
        "ac_fix_defect_norm": ac_fix_err,
    }

    return {
        "strip_kernel_rel_err": strip_err,
        "banach_proj_norm": max_proj_norm,
        "banach_f_approx_norm": max_f_norm,
        "banach_max_pointwise_violation": max_pointwise_viol,
        "strong_star_max_violation": max_strong_star_viol,
        "takesaki_decoupled_leak": max_takesaki_leak,
        "takesaki_modular_ham_diff": takesaki_k_diff,
        "trivial_inclusion_rel_unitary_err": max_triv_unitary_err,
        "finite_dim_borchers_sigma_min": borchers_sigma_min,
        "non_cyclicity_orthogonality_err": max_ip_noncyc,
        "reeh_schlieder_blowup": rs_rows,
        "reeh_schlieder_d16_zero_err_saturation_norm": r_min_zero,
        "reeh_schlieder_d16_zero_err_resid": zero_err_resid,
        "periodic_state_nogo_max_unitary_err": max_per_unitary_err,
        "periodic_state_nogo_max_op_ineq_viol": max_op_ineq_viol,
        "periodic_state_nogo_rows": periodic_rows,
        "mat2_no_ce_ultraproduct_counterexample": mat2_counterexample,
    }


def main():
    print("=== 16F YUKAWA LOG BOUND, NONSTANDARD TRICHOTOMY, LOEB DEFECT & ULTRAPRODUCT HSMI ===")
    yuk = verify_all_n_yukawa_log_bound()
    print(
        f"[PASS] Gaussian trial (Omega=lambda=1): a={yuk['a_opt_11']:.8f}, "
        f"e_0={yuk['e0_11']:.8f}, c_0={yuk['c0_111']:.6f} < 8.0"
    )
    print(
        f"[PASS] Explicit log bound margin >= {yuk['min_explicit_margin']:.5f} across x in [1e-8,1e8], "
        f"Virial sign err={yuk['max_virial_sign_err']:.2e}"
    )
    max_dc = max(r["cancel_err"] for r in yuk["d_cancellation"])
    print(f"[PASS] All-N d=N^2-1 Yukawa cancellation (N=2,3,5,10,100): max err = {max_dc:.2e}")

    tri = verify_nonstandard_trichotomy_and_loeb()
    print(
        f"[PASS] 3-Phase trichotomy: Phase I w(1e-6)={tri['phase_1'][-1]['w']:.2e}, "
        f"Phase II w(1e-6)={tri['phase_2'][-1]['w']:.2e} & delta_1<={tri['phase_2'][-1]['delta_1_ub']:.2e}, "
        f"Phase III w_sc(1e-6)={tri['phase_3'][-1]['w_self_consistent']:.3f} <= ceil={tri['phase_3'][-1]['w_log_ceiling']:.3f}"
    )
    print(
        f"[PASS] Polynomial blow-up refuted at Omega=1e-12: Omega^(-1/4)={tri['poly_refutation_at_1e_12']['poly_alpha_025']:.1f} "
        f">> log ceiling={tri['poly_refutation_at_1e_12']['ceiling']:.2f}"
    )
    print(
        f"[PASS] BFSS parity bound (y<=0 => c_3 >= 15/(16x) = {tri['bfss_parity_c3_lb_x1']:.4f} at x=1) & "
        f"two-atom witness (s1=1e-9, s2=2): c_3={tri['two_atom_spectral_witness'][-1]['c3']:.6f} > 0.9375, "
        f"G_zero={tri['two_atom_spectral_witness'][-1]['G_zero']:.3e}, delta_1={tri['two_atom_spectral_witness'][-1]['delta_1']:.3e}"
    )
    print(
        f"[PASS] Loeb 2-atom UV defect: Delta_UV={tri['loeb_uv_defect'][-1]['delta_uv']:.4f}, "
        f"Sigma_1 err={tri['loeb_uv_defect'][-1]['sigmas']['n1']['err']:.2e}, "
        f"Sigma_50={tri['loeb_uv_defect'][-1]['sigmas']['n50']['sigma_n']:.6f} -> 0.5"
    )

    hsmi = verify_ultraproduct_hsmi_obstructions()
    print(
        f"[PASS] Strip-kernel rel err={hsmi['strip_kernel_rel_err']:.2e} | "
        f"Banach proj contraction {hsmi['banach_proj_norm']:.5f} <= {hsmi['banach_f_approx_norm']:.5f} | "
        f"strong* viol={hsmi['strong_star_max_violation']:+.2e}"
    )
    print(
        f"[PASS] Takesaki kill leak={hsmi['takesaki_decoupled_leak']:.2e}, "
        f"triv-incl rel-unitary err={hsmi['trivial_inclusion_rel_unitary_err']:.2e}, "
        f"fin-dim Borchers sigma_min={hsmi['finite_dim_borchers_sigma_min']:.6f} (=1), "
        f"non-cyclicity ortho={hsmi['non_cyclicity_orthogonality_err']:.2e}"
    )
    print(
        f"[PASS] Reeh-Schlieder R_min(0.5 -> 0.05): {hsmi['reeh_schlieder_blowup'][0]['r_min_op_norm']:.2f} -> "
        f"{hsmi['reeh_schlieder_blowup'][-1]['r_min_op_norm']:.3e} | "
        f"finite d=16 zero-err saturation R_min(0)={hsmi['reeh_schlieder_d16_zero_err_saturation_norm']:.8e} "
        f"(resid={hsmi['reeh_schlieder_d16_zero_err_resid']:.2e})"
    )
    m2_ce = hsmi["mat2_no_ce_ultraproduct_counterexample"]
    print(
        f"[PASS] Discrete-spectrum periodic-state no-go: max ||(rho'_N)^{{i 2pi/h}} - e^{{i phi_N}} I||_op = "
        f"{hsmi['periodic_state_nogo_max_unitary_err']:.2e} | "
        f"2x2 matrix algebra counterexample: ||a_n||#={m2_ce['ocneanu_multiplier_failure_rows'][-1]['a_n_sharp_norm']:.2e}, "
        f"||rho_n^(1/2) sigma_x a_n||_2={m2_ce['ocneanu_multiplier_failure_rows'][-1]['sigma_x_a_n_left_norm']:.6f}, "
        f"E_rho fix defect={m2_ce['ac_fix_defect_norm']:.4f}"
    )

    summary = {
        "script": "verify_yukawa_trichotomy_loeb_hsmi.py",
        "all_n_yukawa_log_bound": yuk,
        "nonstandard_trichotomy_loeb": tri,
        "ultraproduct_hsmi_obstructions": hsmi,
        "all_checks_passed": bool(
            yuk["c0_111"] < 8.0
            and yuk["min_explicit_margin"] > 0.0
            and yuk["min_multi_T_physical_margin"] > 0.0
            and max_dc < 1e-10
            and yuk["max_virial_sign_err"] < 1e-14
            and tri["phase_3"][-1]["w_self_consistent"] <= tri["phase_3"][-1]["w_log_ceiling"]
            and tri["two_atom_spectral_witness"][-1]["c3"] > tri["bfss_parity_c3_lb_x1"]
            and hsmi["strip_kernel_rel_err"] < 1e-13
            and hsmi["banach_max_pointwise_violation"] <= 1e-14
            and hsmi["takesaki_decoupled_leak"] < 1e-14
            and hsmi["trivial_inclusion_rel_unitary_err"] < 1e-14
            and abs(hsmi["finite_dim_borchers_sigma_min"] - 1.0) < 1e-13
            and hsmi["reeh_schlieder_blowup"][-1]["r_min_op_norm"] > 1e5
            and hsmi["reeh_schlieder_d16_zero_err_resid"] < 1e-14
            and hsmi["periodic_state_nogo_max_unitary_err"] < 1e-14
            and m2_ce["ocneanu_multiplier_failure_rows"][-1]["sigma_x_a_n_left_norm"] > 0.9999
        ),
    }
    print("JSON_SUMMARY_START")
    print(json.dumps(summary, indent=2, sort_keys=True, ensure_ascii=True))
    print("JSON_SUMMARY_END")


if __name__ == "__main__":
    main()
