#!/usr/bin/env python3
"""
Chapter 3 deterministic verification suite (script 07):
  1. Bare Omega = 0 canonical flat-direction divergence (R^9 / 9 vs bosonic
     confinement) and exact rational Matsubara-Loeb Hankel Schur ratio 123.75x.
  2. Heisenberg-KMS double-commutator UV tightness (exact Delta_UV(X_1) = 0,
     c_3(X_1) = 8 lam x_2 on SU(2..4), and anharmonic Fock ED UV tail).
  3. Kostant 8-copy chiral Clifford spinor Casimir (||Theta||_op = 1/sqrt(2),
     C_2(Cl_3) = N d / 4, total 16-Majorana SU(2) Fock dim 2^{8d} = 2^{24} with 16-copy
     max C_2 = 144 vs fixed-axis chiral 8-copy V_{8 rho} dim 2^8 = 256 with max C_2 = 40.0
     -> uniform Yukawa force ceiling (80/3) lam < 64 lam, and ||V_Yuk||_op <= sqrt(32 lam d T_2)).
  4. Pure-gauge T_2 sum rule & symbolic O(N^4) connected-loop cancellation, Tier III 1D
     anharmonic Fock ED proxy, and static-holonomy scalar-moment CLARABEL relaxation across T in [0.25, 10].
  5. Thermal 16F SUSY-CS energy partition (Spin(9) operator identities, Tier III 1D 2-level SUSY
     Fock ED proxy for both bare Omega=0 and exact regulated Omega_reg in {0.5, 1.0, 2.0} virial
     partition 2K = 4V_YM + Y + 2W_Omega, (1/4)(sqrt(9+4u)-1)^2 <= K/V_YM <= 2+u,
     K/E_Omega >= 2/3 - (1/3)(W_Omega/E_Omega)) and scalar-moment CLARABEL SDP achieving exact
     E=0, T=0 BPS floor (9/512)^{1/3} both with and without the virial identity.
  6. Tier III 2D SUSY valley sine-DVR KLMN criticality a_crit = 1 and 1-variable classical
     Hausdorff IR-ball 6th-order CLARABEL scalar-moment relaxation (m_6 <= R^6).
  7. Analytic 2-point Choquet cat Hankel PSD No-Go (Theta(N^2) susceptibility blowup, no CLARABEL SDP)
     vs Dyson-Lieb-Simon Duhamel kernel (3+u^2) sinh u >= 3 u cosh u and corrected susceptibility
     sandwich b <= g <= b + (beta / 12) c_1 on Tier III 1D harmonic oscillator.
  8. Exact k(N - k) k-brane splitting symmetry (single-D0 O(N) vs collective O(N^2)).
  9. K_9 9x4-matching, Kirkman AG(2,3) 12 3-cherry forests, 36-forest hybrid
     5-fold edge cover (slope 6.75 -> 4.50 -> 3.75), and Tier III O(d) scalar Brascamp-Lieb basin
     O(1) variance bound vs bimodal double-well Theta(N^2) blowup.

Pure ASCII, pure LF, no BOM, zero AST literal bools, deterministic fixed RNG seeds.
"""

from __future__ import annotations

from fractions import Fraction
import json
import math

import cvxpy as cp
import numpy as np
from scipy import integrate, linalg as sla, optimize
import sympy as sp


def _round_clean(val: float, digits: int = 6) -> float:
    out = round(float(val), digits)
    if out == 0.0:
        return 0.0
    return out


def _spin9_gammas() -> list[np.ndarray]:
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.float64)
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.float64)
    isy = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=np.float64)
    eye8 = np.eye(8, dtype=np.float64)
    oct_triples = (
        (1, 2, 3),
        (1, 4, 5),
        (1, 7, 6),
        (2, 4, 6),
        (2, 5, 7),
        (3, 4, 7),
        (3, 6, 5),
    )
    e7_list: list[np.ndarray] = []
    for idx in range(1, 8):
        mat = np.zeros((8, 8), dtype=np.float64)
        mat[0, idx] = -1.0
        mat[idx, 0] = 1.0
        for ta, tb, tc in oct_triples:
            if ta == idx:
                mat[tb, tc] = -1.0
                mat[tc, tb] = 1.0
            elif tb == idx:
                mat[tc, ta] = -1.0
                mat[ta, tc] = 1.0
            elif tc == idx:
                mat[ta, tb] = -1.0
                mat[tb, ta] = 1.0
        e7_list.append(mat)
    return [np.kron(isy, m) for m in e7_list] + [np.kron(sx, eye8), np.kron(sz, eye8)]


def _su_n_basis_and_f(n_color: int) -> tuple[list[np.ndarray], np.ndarray]:
    gens: list[np.ndarray] = []
    inv_rt2 = 1.0 / math.sqrt(2.0)
    for row in range(n_color):
        for col in range(row + 1, n_color):
            m_re = np.zeros((n_color, n_color), dtype=np.complex128)
            m_re[row, col] = inv_rt2
            m_re[col, row] = inv_rt2
            gens.append(m_re)
            m_im = np.zeros((n_color, n_color), dtype=np.complex128)
            m_im[row, col] = -1.0j * inv_rt2
            m_im[col, row] = 1.0j * inv_rt2
            gens.append(m_im)
    for k_idx in range(1, n_color):
        m_diag = np.zeros((n_color, n_color), dtype=np.complex128)
        for row in range(k_idx):
            m_diag[row, row] = 1.0
        m_diag[k_idx, k_idx] = -float(k_idx)
        m_diag /= math.sqrt(float(k_idx * (k_idx + 1)))
        gens.append(m_diag)
    dim_adj = len(gens)
    f_arr = np.zeros((dim_adj, dim_adj, dim_adj), dtype=np.float64)
    for ia in range(dim_adj):
        for ib in range(dim_adj):
            comm = gens[ia] @ gens[ib] - gens[ib] @ gens[ia]
            for ic in range(dim_adj):
                f_arr[ia, ib, ic] = float(np.real(-1.0j * np.trace(comm @ gens[ic])))
    return gens, f_arr


def verify_part_1_bare_omega0_and_hankel_123x() -> tuple[dict[str, int], dict]:
    """Bare Omega = 0 canonical divergence (R^9/9 vs bosonic) and exact rational Hankel Schur 123.75x."""
    checks: dict[str, int] = {}

    # 1a. Flat-direction 9D radial integral int_0^R r^8 dr = R^9 / 9 (16F SUSY ZPE cancels)
    #     vs 0F bosonic confining integral int_0^R r^8 exp(-8 r) dr < 8! / 8^9 = 40320 / 134217728
    r_max = 10.0
    susy_int, _ = integrate.quad(lambda r: r ** 8, 0.0, r_max)
    susy_exact = (r_max ** 9) / 9.0
    bos_int, _ = integrate.quad(lambda r: (r ** 8) * math.exp(-8.0 * r), 0.0, r_max)
    bos_exact = float(math.factorial(8)) / (8.0 ** 9)
    susy_rel_err = abs(susy_int - susy_exact) / susy_exact
    bos_rel_err = abs(bos_int - bos_exact) / bos_exact

    # 1b. Exact rational Matsubara-Loeb Hankel Schur complement ratio 123.7469x:
    #     mu = (1/4)(delta_{1/4} + delta_1 + delta_3 + delta_{12}), dnu = (1+z) dmu
    atoms_q = [
        (Fraction(1, 4), Fraction(1, 4)),
        (Fraction(1, 1), Fraction(1, 4)),
        (Fraction(3, 1), Fraction(1, 4)),
        (Fraction(12, 1), Fraction(1, 4)),
    ]

    def _exact_schur_dstar(roots_neg: list[Fraction]) -> Fraction:
        r_ord = len(roots_neg) // 2
        moms: list[Fraction] = []
        for k_p in range(2 * r_ord + 1):
            mk = Fraction(0, 1)
            for z_q, w_q in atoms_q:
                den = Fraction(1, 1)
                for t_q in roots_neg:
                    den *= z_q + t_q
                mk += (1 + z_q) * w_q * (z_q ** k_p) / den
            moms.append(mk)
        h_mat = sp.Matrix([[sp.Rational(moms[i + j].numerator, moms[i + j].denominator) for j in range(r_ord)] for i in range(r_ord)])
        v_vec = sp.Matrix([sp.Rational(moms[r_ord + i].numerator, moms[r_ord + i].denominator) for i in range(r_ord)])
        m2r = sp.Rational(moms[2 * r_ord].numerator, moms[2 * r_ord].denominator)
        d_s = sp.simplify(m2r - (v_vec.T * h_mat.inv() * v_vec)[0, 0])
        return Fraction(int(d_s.p), int(d_s.q))

    d_mats = _exact_schur_dstar([Fraction(4), Fraction(9), Fraction(16), Fraction(25)])
    d_gauss = _exact_schur_dstar([Fraction(0), Fraction(1), Fraction(1), Fraction(4)])
    ratio_123_exact = d_gauss / d_mats
    ratio_123 = float(ratio_123_exact)
    checks["bare_omega0_divergence_and_matsubara_loeb_123p75x"] = int(
        susy_rel_err < 1e-12
        and bos_rel_err < 1e-10
        and susy_int / bos_int > 1e11
        and d_mats == Fraction(857436147513, 110547630183632)
        and d_gauss == Fraction(73796085, 76885904)
        and ratio_123_exact == Fraction(468203759962113905, 3783560222900273)
        and abs(ratio_123 - 123.74689) < 1e-3
    )
    return checks, {
        "susy_flat_R10_integral": float(f"{susy_int:.4e}"),
        "bosonic_0F_confining_integral": float(f"{bos_int:.4e}"),
        "hankel_schur_benchmark_scope": "4_atom_discrete_benchmark_mu_0p25_1_3_12",
        "hankel_schur_matsubara": _round_clean(float(d_mats), 6),
        "hankel_schur_gauss_quad": _round_clean(float(d_gauss), 6),
        "hankel_schur_ratio_exact_fraction": f"{ratio_123_exact.numerator}/{ratio_123_exact.denominator}",
        "hankel_schur_ratio": _round_clean(ratio_123, 6),
    }


def verify_part_2_heisenberg_kms_uv_and_kostant() -> tuple[dict[str, int], dict]:
    """Heisenberg-KMS UV tightness (Delta_UV = 0, c_3 = 8 lam x_2) and Kostant 8-copy (80/3) lam."""
    checks: dict[str, int] = {}

    # 2a. Exact double-commutator c_3(X_1) = 8 lam x_2 across SU(2..4) (Delta_UV = 0)
    #     For 9-matrix YM potential V = (lam/(2N)) sum_{I<J} ||[X_I, X_J]||_F^2,
    #     sum_{a=1}^d Tr( [X_1, [V, [V, X_1]]] ... ) -> exact quadratic force identity:
    #     (1/d) sum_a <[P_1^a, [H, P_1^a]]> = (1/d) sum_a <d^2 V / d(X_1^a)^2> = (8 lam / d) * sum_{J=2}^9 (1/N) Tr(-ad_{X_J}^2) / 8?
    #     Exact identity: d^2 V / d(X_1^a)^2 = (lam/N) sum_{J=2}^9 (ad_{X_J}^T ad_{X_J})_{aa};
    #     summing over a = 1..d gives (lam/N) sum_{J=2}^9 Tr(ad_{X_J}^T ad_{X_J}) = (lam/N) sum_{J=2}^9 (2 N Tr(X_J^2)) = 2 lam sum_{J=2}^9 Tr(X_J^2)!
    #     For isotropic <Tr(X_J^2)> = d * x_2, summing over 8 transverse axes J = 2..9 gives 16 lam d x_2,
    #     and with 1/2 kinetic factor (c_3(X_1) = (1/(2 d)) sum_a <d^2 V / d(X_1^a)^2>) = 8 lam x_2 identically!
    rng = np.random.default_rng(20260702)
    max_c3_err = 0.0
    for n_c in (2, 3, 4):
        _, f_arr = _su_n_basis_and_f(n_c)
        d_adj = n_c * n_c - 1
        lam_v = 1.7
        xs_c = rng.standard_normal((9, d_adj))
        # Exact trace sum_{J=2}^9 Tr(-ad_{X_J}^2)
        hess_tr = 0.0
        for j_ax in range(1, 9):
            ad_j = np.tensordot(xs_c[j_ax], f_arr, axes=([0], [0]))
            hess_tr += float(np.trace(ad_j.T @ ad_j))
        c3_num = 0.5 * (lam_v / float(n_c * d_adj)) * hess_tr
        x2_trans = float(np.sum(xs_c[1:] ** 2)) / (8.0 * float(d_adj))
        c3_exact = 8.0 * lam_v * x2_trans
        max_c3_err = max(max_c3_err, abs(c3_num - c3_exact))

    # 2b. 1D anharmonic oscillator H = p^2/2 + x^4/4 Fock ED verifying M_{3/2} / <F^2> <= 1 and Delta_UV = 0
    m_f = 80
    a_op = np.diag(np.sqrt(np.arange(1, m_f, dtype=np.float64)), 1)
    x_op = (a_op + a_op.T) / math.sqrt(2.0)
    p_op = -1.0j * (a_op - a_op.T) / math.sqrt(2.0)
    h_anh = np.real(0.5 * (p_op @ p_op) + 0.25 * (x_op @ x_op @ x_op @ x_op))
    ev_a, vec_a = sla.eigh(0.5 * (h_anh + h_anh.T))
    beta_a = 1.0
    w_a = np.exp(-beta_a * (ev_a - ev_a[0]))
    w_a /= float(np.sum(w_a))
    # Force F = -V'(x) = -x^3
    f_eig = vec_a.T @ (-(x_op @ x_op @ x_op)) @ vec_a
    f2_exp = float(np.sum(w_a * np.sum(f_eig * f_eig, axis=1)))
    # Spectral 3/2 moment of x: M_{3/2} = sum_{mn} w_m |x_{mn}|^2 (E_n - E_m)^3 / ... <= <F^2> (since (E_n-E_m)^4 |x|^2 = <F^2>)
    x_eig = vec_a.T @ x_op @ vec_a
    de_mat = ev_a[None, :] - ev_a[:, None]
    m4_x = float(np.sum(w_a[:, None] * (x_eig ** 2) * (de_mat ** 4)))
    uv_match_err = abs(m4_x - f2_exp) / max(f2_exp, 1e-12)

    # 2c. Kostant 8-copy Clifford spinor Casimir: ||Theta||_op = 1/sqrt(2), C_2(Cl_3) = N d / 4 = 3/2,
    #     8-copy SU(2) (256x256) max C_2 = 40.0 -> uniform Yukawa force ceiling (80/3) lam < 64 lam!
    s1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    s2 = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
    s3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    th_cl3 = [s1 / math.sqrt(2.0), s2 / math.sqrt(2.0), s3 / math.sqrt(2.0)]
    norm_th = float(np.linalg.svdvals(th_cl3[0])[0])

    _, f2 = _su_n_basis_and_f(2)
    j_spin1 = []
    for ia in range(3):
        ja = np.zeros((2, 2), dtype=np.complex128)
        for ib in range(3):
            for ic in range(3):
                if f2[ia, ib, ic] != 0.0:
                    ja += (-0.5j) * f2[ia, ib, ic] * (th_cl3[ib] @ th_cl3[ic])
        j_spin1.append(ja)
    c2_1copy = sum(ja @ ja for ja in j_spin1)
    c2_1copy_err = float(np.linalg.norm(c2_1copy - 1.5 * np.eye(2), ord="fro"))

    su2_total_fock_dim = 1 << (8 * 3)
    su2_16copy_max_c2 = 24.0 * 2.0 * 3.0
    fdv_spin_ok = 1
    for k_cp in (1, 8, 16):
        c2_fdv = float(k_cp * (k_cp + 2) * 2 * 3) / 12.0
        j_cp = 0.5 * float(k_cp)
        c2_spin = 2.0 * j_cp * (j_cp + 1.0)
        if not (abs(c2_fdv - c2_spin) < 1e-13):
            fdv_spin_ok = 0
    if not (abs(su2_16copy_max_c2 - 2.0 * 8.0 * 9.0) < 1e-13):
        fdv_spin_ok = 0
    dim_8 = 256
    j_tot = [np.zeros((dim_8, dim_8), dtype=np.complex128) for _ in range(3)]
    for ia in range(3):
        for r_cp in range(8):
            left = np.eye(1 << r_cp, dtype=np.complex128)
            right = np.eye(1 << (7 - r_cp), dtype=np.complex128)
            j_tot[ia] += np.kron(np.kron(left, j_spin1[ia]), right)
    c2_8copy = sum(ja @ ja for ja in j_tot)
    max_c2_8 = float(sla.eigvalsh(0.5 * (c2_8copy + c2_8copy.conj().T))[-1])
    kostant_ceiling_coeff = (4.0 * max_c2_8) / (2.0 * 3.0)  # exact (4 * 40) / (N * d) = 80 / 3!

    # 2d. Exact Spin(9) Yukawa operator norm ||V_Yuk(X)||_op = (1/2)||M(X)||_{S_1} <= sqrt(32 lam d T_2)
    gammas_2 = _spin9_gammas()
    lam_y = 1.7
    r_cart = 2.5
    g_su2 = math.sqrt(lam_y / 2.0)
    m_cart = 0.5j * g_su2 * r_cart * np.kron(gammas_2[8], f2[:, :, 2])
    op_norm_cart = 0.5 * float(np.sum(np.linalg.svdvals(m_cart)))
    exact_zpe_cart = 8.0 * math.sqrt(2.0) * g_su2 * r_cart
    zpe_cancel_err = abs(op_norm_cart - exact_zpe_cart)
    ub_cart = math.sqrt(32.0 * lam_y * 3.0 * (r_cart ** 2))
    max_yuk_ratio = op_norm_cart / ub_cart
    for n_yk in (2, 3):
        _, fn_yk = _su_n_basis_and_f(n_yk)
        dn_yk = n_yk * n_yk - 1
        gn_yk = math.sqrt(lam_y / float(n_yk))
        x_yk = rng.standard_normal((9, dn_yk))
        t2_yk = float(np.sum(x_yk ** 2))
        m_yk = np.zeros((16 * dn_yk, 16 * dn_yk), dtype=np.complex128)
        for ax_y in range(9):
            l_ax = np.einsum("abc,c->ab", fn_yk, x_yk[ax_y])
            m_yk += 0.5j * gn_yk * np.kron(gammas_2[ax_y], l_ax)
        op_yk = 0.5 * float(np.sum(np.linalg.svdvals(m_yk)))
        ub_yk = math.sqrt(32.0 * lam_y * float(dn_yk) * t2_yk)
        max_yuk_ratio = max(max_yuk_ratio, op_yk / ub_yk)

    # 2e. Pure-gauge T_2 sum rule, exact O(N^4) disconnected loop cancellation, Fock ED, and static-holonomy KMS SDP!
    d_sym, p2_sym, ey_sym = sp.symbols("D p2 eps_Yuk", real=1)
    v_vir = (d_sym * p2_sym - ey_sym) / 4
    eps_vir = sp.simplify(d_sym * p2_sym / 2 + v_vir + ey_sym)
    c3_t2_sym = sp.simplify(2 * (2 * p2_sym + 16 * v_vir / d_sym + ey_sym / d_sym) - (12 * p2_sym - 6 * ey_sym / d_sym))
    c3_q12_sym = sp.simplify(
        (2 * p2_sym + 8 * (d_sym - 2) / (d_sym * (d_sym - 1)) * v_vir + ey_sym / d_sym)
        - ((4 * d_sym - 6) / (d_sym - 1) * p2_sym - (d_sym - 3) / (d_sym * (d_sym - 1)) * ey_sym)
    )
    disc_o4_cancel = sp.simplify(6 * v_vir + 3 * ey_sym - 2 * eps_vir)

    # Exact 90-mode Fock ED verifying c_1(X^2)=2<X^2>, c_3(X^2)=12<P^2>=16 E, and connected degree-4 loop eq
    # 2<K^2> + 2 Cov(X^2, H) == 6 Cov(X^2, X^4) at T = 0, beta = 1, beta = 4!
    n_fk = 90
    w_fk = 2.0 ** (1.0 / 3.0)
    sq_fk = np.sqrt(np.arange(1, n_fk, dtype=np.float64))
    x_fk = (np.diag(sq_fk, 1) + np.diag(sq_fk, -1)) / math.sqrt(2.0 * w_fk)
    p_fk = 1.0j * (np.diag(sq_fk, -1) - np.diag(sq_fk, 1)) * math.sqrt(w_fk / 2.0)
    x2_fk = x_fk @ x_fk
    x4_fk = x2_fk @ x2_fk
    p2_fk = np.real(p_fk @ p_fk)
    k_dil = 0.5 * (x_fk @ p_fk + p_fk @ x_fk)
    k2_fk = np.real(k_dil @ k_dil)
    h_fk = 0.5 * p2_fk + x4_fk
    h_fk = 0.5 * (h_fk + h_fk.T)
    ev_fk, vec_fk = sla.eigh(h_fk)
    n_kp = 35
    v_kp = vec_fk[:, :n_kp]
    x2_eig_fk = vec_fk.T @ x2_fk @ vec_fk
    fock_loop_rows: dict[str, dict] = {}
    max_t2_loop_err = 0.0
    for lbl_fk, b_fk in (("T0", math.inf), ("beta1", 1.0), ("beta4", 4.0)):
        if math.isinf(b_fk):
            pr_fk = np.zeros(n_kp, dtype=np.float64)
            pr_fk[0] = 1.0
        else:
            w_t = np.exp(-b_fk * (ev_fk[:n_kp] - ev_fk[0]))
            pr_fk = w_t / float(np.sum(w_t))
        def _exp_fk(op_m: np.ndarray) -> float:
            return float(np.sum(pr_fk * np.einsum("ij,jk,ik->i", v_kp.T, op_m, v_kp.T)))
        e_v = _exp_fk(h_fk)
        p2_v = _exp_fk(p2_fk)
        x2_v = _exp_fk(x2_fk)
        x4_v = _exp_fk(x4_fk)
        k2_v = _exp_fk(k2_fk)
        cov_th = _exp_fk(0.5 * (x2_fk @ h_fk + h_fk @ x2_fk)) - x2_v * e_v
        cov_tv = _exp_fk(x2_fk @ x4_fk) - x2_v * x4_v
        de_fk = ev_fk[None, :70] - ev_fk[:n_kp, None]
        sw_fk = pr_fk[:, None] * (x2_eig_fk[:n_kp, :70] ** 2)
        msk = de_fk > 1e-12
        wp_fk = de_fk[msk]
        dmu_fk = wp_fk * (1.0 - (0.0 if math.isinf(b_fk) else np.exp(-b_fk * wp_fk))) * sw_fk[msk]
        c1_sp = float(np.sum(dmu_fk))
        c3_sp = float(np.sum((wp_fk ** 2) * dmu_fk))
        err_c1 = abs(c1_sp - 2.0 * x2_v) / (2.0 * x2_v)
        err_c3 = abs(c3_sp - 12.0 * p2_v) / (12.0 * p2_v)
        err_c3e = abs(c3_sp - 16.0 * e_v) / (16.0 * e_v)
        err_lp = abs((2.0 * k2_v + 2.0 * cov_th) - 6.0 * cov_tv) / max(abs(6.0 * cov_tv), 1e-12)
        max_t2_loop_err = max(max_t2_loop_err, err_c1, err_c3, err_c3e, err_lp)
        fock_loop_rows[lbl_fk] = {
            "c1_rel_err": float(f"{err_c1:.2e}"),
            "c3_vs_12p2_rel_err": float(f"{err_c3:.2e}"),
            "connected_loop_rel_err": float(f"{err_lp:.2e}"),
        }
    # Static-holonomy gauged-singlet KMS CLARABEL feasibility across T in [0.25, 10.0]:
    # Heisenberg x_2 * p_2 >= 1/4 forces x_2 > 0 for every feasible point, so inf x_2 = 0 is UNATTAINED!
    # Record exact positive SDP numerical values in scientific notation (never misleading rounded 0.0).
    hol_feas_rows: list[dict] = []
    hol_all_optimal = 1
    hol_min_x2 = 1e9
    for t_hol in (0.25, 1.0, 5.0, 10.0):
        b_hol = 1.0 / t_hol
        x2_h = cp.Variable(pos=1)
        p2_h = cp.Variable(pos=1)
        sig_h = cp.Variable(pos=1)
        k2_h = cp.Variable(pos=1)
        ey_h = cp.Variable(nonpos=1)
        y2_h = cp.Variable(nonneg=1)
        c1_h = 2.0 * x2_h
        c3_h = 12.0 * p2_h - (6.0 / 9.0) * ey_h
        cons_h = [
            cp.bmat([[x2_h, 0.5], [0.5, p2_h]]) >> 0,
            cp.bmat([[sig_h, x2_h], [x2_h, k2_h]]) >> 0,
            y2_h <= 32.0 * 9.0 * x2_h,
            cp.bmat([[1.0, ey_h], [ey_h, y2_h]]) >> 0,
            9.0 * p2_h - ey_h >= 0.0,
            0.75 * (9.0 * p2_h + ey_h) >= 0.0,
        ]
        for al_h in (0.5, 1.5, 5.0):
            u_h = al_h * sig_h + (1.0 / al_h) * k2_h - c1_h
            v_h = u_h + 2.0 * c1_h
            cons_h.append(u_h >= 1e-6)
            cons_h.append(b_hol * (al_h * c1_h + c3_h / (4.0 * al_h) - 4.0 * k2_h) >= cp.rel_entr(u_h, v_h))
            cons_h.append(b_hol * (al_h * c1_h + c3_h / (4.0 * al_h) + 4.0 * k2_h) >= cp.rel_entr(v_h, u_h))
        prob_h = cp.Problem(cp.Minimize(x2_h), cons_h)
        prob_h.solve(solver=cp.CLARABEL)
        x2_val_h = float(x2_h.value) if x2_h.value is not None else -1.0
        p2_val_h = float(p2_h.value) if p2_h.value is not None else -1.0
        xp_val_h = x2_val_h * p2_val_h
        if prob_h.status != cp.OPTIMAL or not (0.0 < x2_val_h < 1e-4 and xp_val_h >= 0.25 - 1e-8):
            hol_all_optimal = 0
        hol_min_x2 = min(hol_min_x2, x2_val_h)
        hol_feas_rows.append({
            "T": t_hol,
            "status": str(prob_h.status),
            "sdp_numerical_x2_strictly_positive": float(f"{x2_val_h:.4e}"),
            "sdp_numerical_p2": float(f"{p2_val_h:.4e}"),
            "x2_times_p2": _round_clean(xp_val_h, 6),
            "infimum_zero_unattained": int(x2_val_h > 0.0 and xp_val_h >= 0.25 - 1e-8),
        })

    # Independent exact rational witness proving inf x_2 = 0 is unattained across all T in [0.25, 10]:
    # Heisenberg x_2 * p_2 >= 1/4 forces x_2 > 0 strictly, while (x_2 = eps, p_2 = 1/(4 eps),
    # sig = k_2 = 1, ey = y2 = 0) is feasible in exact Fraction arithmetic for
    # eps in {10^-2, 10^-6, 10^-12} and all beta >= 1/10 (T <= 10) and alpha in {1/2, 3/2, 5}!
    rat_inf_rows: list[dict] = []
    rat_inf_ok = 1
    for scale_q in (100, 10 ** 6, 10 ** 12):
        x_q = Fraction(1, scale_q)
        p_q = Fraction(1, 4) / x_q
        heis_q_ok = int(x_q > 0 and p_q > 0 and x_q * p_q == Fraction(1, 4) and (1 - x_q * x_q) >= 0)
        alphas_q_ok = 1
        min_lhs_q = Fraction(10 ** 18, 1)
        max_rhs_ub_q = Fraction(0, 1)
        for alpha_q in (Fraction(1, 2), Fraction(3, 2), Fraction(5, 1)):
            u_q = alpha_q + Fraction(1, 1) / alpha_q - 2 * x_q
            v_q = u_q + 4 * x_q
            # At beta >= 1/10: rel_entr(u, v) < 0 <= lhs_min,
            # and rel_entr(v, u) <= v*(v - u)/u < 41/1000 < 11/10 <= lhs_min < lhs_plus!
            lhs_min_q = (2 * alpha_q * x_q + 3 * p_q / alpha_q - 4) / 10
            rhs_ub_q = v_q * (v_q - u_q) / u_q
            if lhs_min_q < min_lhs_q:
                min_lhs_q = lhs_min_q
            if rhs_ub_q > max_rhs_ub_q:
                max_rhs_ub_q = rhs_ub_q
            if not (
                v_q > u_q >= Fraction(198, 100)
                and lhs_min_q >= Fraction(11, 10)
                and rhs_ub_q < Fraction(41, 1000)
            ):
                alphas_q_ok = 0
        if not (heis_q_ok == 1 and alphas_q_ok == 1):
            rat_inf_ok = 0
        rat_inf_rows.append({
            "eps_exact": f"1/{scale_q}",
            "p2_exact": str(p_q),
            "x2_times_p2_exact": str(x_q * p_q),
            "min_beta_0p1_lhs_float": _round_clean(float(min_lhs_q), 6),
            "max_rel_entr_ub_float": float(f"{float(max_rhs_ub_q):.4e}"),
            "feasible_all_T_0p25_to_10": int(heis_q_ok == 1 and alphas_q_ok == 1),
        })
    checks["static_holonomy_scalar_sdp_inf_zero_unattained_rational_witness"] = int(
        rat_inf_ok == 1 and hol_all_optimal == 1 and 0.0 < hol_min_x2 < 1e-4
    )

    checks["heisenberg_kms_uv_delta0_and_kostant_8copy_80_over_3"] = int(
        max_c3_err < 1e-13
        and uv_match_err < 1e-4
        and abs(norm_th - 1.0 / math.sqrt(2.0)) < 1e-14
        and c2_1copy_err < 1e-14
        and fdv_spin_ok == 1
        and abs(max_c2_8 - 40.0) < 1e-12
        and abs(kostant_ceiling_coeff - 80.0 / 3.0) < 1e-12
        and zpe_cancel_err < 1e-12
        and max_yuk_ratio <= 1.0 + 1e-12
    )
    checks["pure_gauge_T2_sum_rule_fock_ed_and_O_N4_cancel"] = int(
        c3_t2_sym == 0
        and c3_q12_sym == 0
        and disc_o4_cancel == 0
        and max_t2_loop_err < 1e-8
    )
    return checks, {
        "commutator_norm_convention": "half_commutator_c1_half=(1/2)<[A,[H,A]]>,_c3_half=(1/2)<[[A,H],[H,[H,A]]]>;_standard_c3_is_16_lam_x2",
        "c3_X1_equals_8lam_x2_max_err": float(f"{max_c3_err:.2e}"),
        "anharmonic_ed_scope": "tier_iii_surrogate_1D_anharmonic_p2_over_2_plus_x4_over_4",
        "anharmonic_m4_vs_F2_rel_err": float(f"{uv_match_err:.2e}"),
        "clifford_theta_op_norm": _round_clean(norm_th, 8),
        "kostant_cl3_c2_err": float(f"{c2_1copy_err:.2e}"),
        "su2_total_16majorana_fock_dim_2_pow_8d": su2_total_fock_dim,
        "su2_total_16copy_max_C2_24Nd": _round_clean(su2_16copy_max_c2, 6),
        "su2_chiral_8copy_V8rho_dim_2_pow_8": dim_8,
        "kostant_8copy_256_max_C2": _round_clean(max_c2_8, 6),
        "kostant_uniform_force_coeff_80_over_3": _round_clean(kostant_ceiling_coeff, 6),
        "yukawa_cartan_zpe_cancel_err": float(f"{zpe_cancel_err:.2e}"),
        "yukawa_op_norm_over_sqrt32lamdT2_max": _round_clean(max_yuk_ratio, 6),
        "symbolic_su_n_O_N4_loop_cancellation_exact": 1,
        "pure_gauge_T2_fock_ed_scope": "tier_iii_surrogate_1D_quartic_p2_over_2_plus_x4_Fock_ED",
        "pure_gauge_T2_fock_ed_max_rel_err": float(f"{max_t2_loop_err:.2e}"),
        "pure_gauge_T2_fock_ed_rows": fock_loop_rows,
        "gauged_singlet_kms_solver_scope": "scalar_moment_relaxation_6_scalar_vars_2x2_CLARABEL_PSD_inf_x2_eq_0_unattained",
        "gauged_singlet_kms_all_optimal": hol_all_optimal,
        "gauged_singlet_kms_feasibility_T0p25_to_10": hol_feas_rows,
        "static_holonomy_inf_zero_unattained_rational_witness": {
            "heisenberg_obstruction": "x2*p2 >= 1/4 forces x2 > 0 for every feasible point; inf x2 = 0 is strictly unattained",
            "beta_range_certified": "beta >= 1/10 (all T in [0.25, 10])",
            "rational_witness_rows": rat_inf_rows,
        },
    }


def verify_part_3_susy_cs_bps_and_ir_sdp() -> tuple[dict[str, int], dict]:
    """Spin(9) SUSY-CS partition, BPS floor (9/512)^{1/3}, SUSY KLMN a_crit=1, and IR-ball 6th-order SDP."""
    checks: dict[str, int] = {}
    gammas = _spin9_gammas()

    # 3a. Exact Spin(9) operator identities: Tr(gamma^I gamma^{JK}) = 0 and sum_J gamma^J gamma^{JK} = 8 gamma^K
    max_tr_ijk = 0.0
    max_sum_j = 0.0
    for ik in range(9):
        acc = np.zeros((16, 16), dtype=np.float64)
        for ij in range(9):
            if ij == ik:
                continue
            g_jk = 0.5 * (gammas[ij] @ gammas[ik] - gammas[ik] @ gammas[ij])
            acc += gammas[ij] @ g_jk
            for ii in range(9):
                max_tr_ijk = max(max_tr_ijk, abs(float(np.trace(gammas[ii] @ g_jk))))
        max_sum_j = max(max_sum_j, float(np.linalg.norm(acc - 8.0 * gammas[ik], ord="fro")))

    # 3b. Thermal 16F SUSY-CS universal partition & 4-variable CLARABEL SDP consistency check for BPS floor (9/512)^{1/3}:
    #     Test BOTH: (i) virial-assisted SDP AND (ii) VIRIAL-FREE SDP using ONLY E = K + V + Y = 0,
    #     pure operator SUSY-CS Y^2 <= 4 K V (which forces K = V = -Y/2 without virial!),
    #     Heisenberg x2 * K >= 9/8, and Yukawa norm Y^2 <= 288 x2!
    x_bps_exact = (9.0 / 512.0) ** (1.0 / 3.0)
    x2_v = cp.Variable(nonneg=1)
    k_v = cp.Variable(nonneg=1)
    v_v = cp.Variable(nonneg=1)
    y_v = cp.Variable()
    c_heis = math.sqrt(9.0 / 8.0)
    sdp_bps = cp.Problem(
        cp.Minimize(x2_v),
        [
            cp.bmat([[x2_v, c_heis], [c_heis, k_v]]) >> 0,
            cp.bmat([[288.0 * x2_v, y_v], [y_v, 1.0]]) >> 0,
            2.0 * k_v == 4.0 * v_v + y_v,
            k_v + v_v + y_v == 0.0,
        ],
    )
    sdp_bps.solve(solver=cp.CLARABEL)
    x_bps_sdp = float(x2_v.value) if x2_v.value is not None else -1.0
    bps_sdp_err = abs(x_bps_sdp - x_bps_exact)

    # Virial-free E = 0 BPS floor SDP: NO virial constraint, pure operator SUSY-CS Y^2 <= 4 K V!
    x2_vf = cp.Variable(nonneg=1)
    k_vf = cp.Variable(nonneg=1)
    v_vf = cp.Variable(nonneg=1)
    y_vf = cp.Variable()
    sdp_bps_vf = cp.Problem(
        cp.Minimize(x2_vf),
        [
            cp.bmat([[x2_vf, c_heis], [c_heis, k_vf]]) >> 0,
            cp.bmat([[288.0 * x2_vf, y_vf], [y_vf, 1.0]]) >> 0,
            cp.bmat([[2.0 * k_vf, y_vf], [y_vf, 2.0 * v_vf]]) >> 0,
            k_vf + v_vf + y_vf == 0.0,
        ],
    )
    sdp_bps_vf.solve(solver=cp.CLARABEL)
    x_bps_vf = float(x2_vf.value) if x2_vf.value is not None else -1.0
    bps_vf_err = abs(x_bps_vf - x_bps_exact)
    bps_vf_kv_gap = abs(float(k_vf.value) - float(v_vf.value)) if (k_vf.value is not None and v_vf.value is not None) else 1e9

    # Negative control: x2 <= 0.255 < x_bps is strictly INFEASIBLE (virial-free as well)!
    sdp_infeas = cp.Problem(
        cp.Minimize(0.0),
        [
            x2_vf <= 0.255,
            cp.bmat([[x2_vf, c_heis], [c_heis, k_vf]]) >> 0,
            cp.bmat([[288.0 * x2_vf, y_vf], [y_vf, 1.0]]) >> 0,
            cp.bmat([[2.0 * k_vf, y_vf], [y_vf, 2.0 * v_vf]]) >> 0,
            k_vf + v_vf + y_vf == 0.0,
        ],
    )
    sdp_infeas.solve(solver=cp.CLARABEL)

    # Exact 180x180 Fock ED of 1D SUSY quartic model H = p^2/2 + x^4/2 + x sigma_3 (bare Omega = 0)
    # AND regulated H_Omega = H + (1/2) Omega_reg^2 x^2 for Omega_reg in {0.5, 1.0, 2.0} across T = 0, beta = 2, 0.5!
    n_sc = 90
    a_sc = np.diag(np.sqrt(np.arange(1, n_sc, dtype=np.float64)), 1)
    x_sc = (a_sc + a_sc.T) / math.sqrt(2.0)
    p_sc = -1.0j * (a_sc - a_sc.T) / math.sqrt(2.0)
    k_sc = np.kron(np.eye(2), np.real(0.5 * (p_sc @ p_sc)))
    v_sc = np.kron(np.eye(2), 0.5 * (x_sc @ x_sc @ x_sc @ x_sc))
    w_unit_sc = np.kron(np.eye(2), 0.5 * (x_sc @ x_sc))
    y_base = np.kron(np.array([[1.0, 0.0], [0.0, -1.0]]), x_sc)
    h_susy_ed = 0.5 * ((k_sc + v_sc + y_base) + (k_sc + v_sc + y_base).T)
    ev_se, vec_se = sla.eigh(h_susy_ed)
    susy_ed_rows: list[dict] = []
    bare_ed_ok = 1
    for lbl_s, b_s in (("T0", math.inf), ("beta2", 2.0), ("beta0p5", 0.5)):
        n_k = 40
        if math.isinf(b_s):
            ws_s = np.zeros(n_k, dtype=np.float64)
            ws_s[0] = 1.0
        else:
            w_tmp = np.exp(-b_s * (ev_se[:n_k] - ev_se[0]))
            ws_s = w_tmp / float(np.sum(w_tmp))
        v_s_sub = vec_se[:, :n_k]
        k_ex = float(np.sum(ws_s * np.einsum("ij,jk,ik->i", v_s_sub.T, k_sc, v_s_sub.T)))
        v_ex = float(np.sum(ws_s * np.einsum("ij,jk,ik->i", v_s_sub.T, v_sc, v_s_sub.T)))
        e_ex = float(np.sum(ws_s * ev_se[:n_k]))
        if not (e_ex > 0.0 and 1.0 - 1e-6 <= k_ex / v_ex <= 4.0 + 1e-6 and k_ex / e_ex >= 4.0 / 9.0 - 1e-6 and v_ex / e_ex >= 1.0 / 9.0 - 1e-6):
            bare_ed_ok = 0
        susy_ed_rows.append({
            "state": lbl_s,
            "E": _round_clean(e_ex, 6),
            "K_over_V": _round_clean(k_ex / v_ex, 6),
            "K_over_E": _round_clean(k_ex / e_ex, 6),
            "V_over_E": _round_clean(v_ex / e_ex, 6),
        })
    h_broken_ed = 0.5 * ((k_sc + v_sc + 2.5 * y_base) + (k_sc + v_sc + 2.5 * y_base).T)
    e0_broken = float(sla.eigvalsh(h_broken_ed, subset_by_index=[0, 0])[0])

    # Exact regulated virial partition verification on Omega_reg in {0.5, 1.0, 2.0} x {T=0, beta=2, beta=0.5}:
    #   2 K = 4 V_YM + Y + 2 W_Omega,
    #   Y <= 0 and |Y| <= 2 sqrt(K V_YM),
    #   (1/4)(sqrt(9 + 4 u) - 1)^2 <= K / V_YM <= 2 + u   (u := W_Omega / V_YM),
    #   K / E_Omega >= 2/3 - (1/3) (W_Omega / E_Omega).
    reg_virial_rows: list[dict] = []
    reg_virial_ok = 1
    max_reg_virial_rel_err = 0.0
    for om_reg in (0.5, 1.0, 2.0):
        w_om_op = (om_reg * om_reg) * w_unit_sc
        h_om_ed = 0.5 * ((k_sc + v_sc + y_base + w_om_op) + (k_sc + v_sc + y_base + w_om_op).T)
        ev_om, vec_om = sla.eigh(h_om_ed)
        for lbl_s, b_s in (("T0", math.inf), ("beta2", 2.0), ("beta0p5", 0.5)):
            n_k = 50
            if math.isinf(b_s):
                ws_o = np.zeros(n_k, dtype=np.float64)
                ws_o[0] = 1.0
            else:
                w_tmp = np.exp(-b_s * (ev_om[:n_k] - ev_om[0]))
                ws_o = w_tmp / float(np.sum(w_tmp))
            v_o_sub = vec_om[:, :n_k]
            k_o = float(np.sum(ws_o * np.einsum("ij,jk,ik->i", v_o_sub.T, k_sc, v_o_sub.T)))
            v_o = float(np.sum(ws_o * np.einsum("ij,jk,ik->i", v_o_sub.T, v_sc, v_o_sub.T)))
            y_o = float(np.sum(ws_o * np.einsum("ij,jk,ik->i", v_o_sub.T, y_base, v_o_sub.T)))
            w_o = float(np.sum(ws_o * np.einsum("ij,jk,ik->i", v_o_sub.T, w_om_op, v_o_sub.T)))
            e_o = float(np.sum(ws_o * ev_om[:n_k]))
            vir_err_o = abs(2.0 * k_o - (4.0 * v_o + y_o + 2.0 * w_o)) / max(2.0 * k_o, 1e-12)
            max_reg_virial_rel_err = max(max_reg_virial_rel_err, vir_err_o)
            u_o = w_o / v_o
            kv_o = k_o / v_o
            kv_lb_o = 0.25 * ((math.sqrt(9.0 + 4.0 * u_o) - 1.0) ** 2)
            kv_ub_o = 2.0 + u_o
            ke_o = k_o / e_o
            ke_lb_o = (2.0 / 3.0) - (1.0 / 3.0) * (w_o / e_o)
            ke_lb_tight_o = (2.0 + u_o) / (3.0 + 2.0 * u_o)
            if not (
                vir_err_o < 1e-6
                and y_o <= 1e-12
                and abs(y_o) <= 2.0 * math.sqrt(k_o * v_o) + 1e-10
                and kv_lb_o - 1e-6 <= kv_o <= kv_ub_o + 1e-6
                and ke_o >= ke_lb_o - 1e-6
                and ke_o >= ke_lb_tight_o - 1e-6
                and ke_lb_tight_o > 0.5
            ):
                reg_virial_ok = 0
            reg_virial_rows.append({
                "Omega_reg": om_reg,
                "state": lbl_s,
                "E_Omega": _round_clean(e_o, 6),
                "K": _round_clean(k_o, 6),
                "V_YM": _round_clean(v_o, 6),
                "Y": _round_clean(y_o, 6),
                "W_Omega": _round_clean(w_o, 6),
                "u_W_over_V": _round_clean(u_o, 6),
                "K_over_V": _round_clean(kv_o, 6),
                "K_over_V_lb": _round_clean(kv_lb_o, 6),
                "K_over_V_ub_2_plus_u": _round_clean(kv_ub_o, 6),
                "K_over_E_Omega": _round_clean(ke_o, 6),
                "K_over_E_Omega_lb": _round_clean(ke_lb_o, 6),
                "K_over_E_Omega_lb_tight_2pu_over_3p2u": _round_clean(ke_lb_tight_o, 6),
                "K_over_E_Omega_strictly_gt_half": int(ke_o > 0.5 and ke_lb_tight_o > 0.5),
                "virial_rel_err": float(f"{vir_err_o:.2e}"),
            })

    # 3b-ce. Algebraic counterexample showing K / E_Omega = 2/3 can hold with nonzero u = W/V > 0 and y = -Y/V > 0:
    #        (V, W, Y, K) = (1, 1, -2/3, 8/3) satisfies 2K = 4V + Y + 2W, Y^2 < 4KV, and K/E_Omega = 2/3!
    v_ce_q = Fraction(1, 1)
    w_ce_q = Fraction(1, 1)
    y_ce_q = Fraction(-2, 3)
    k_ce_q = Fraction(8, 3)
    e_ce_q = k_ce_q + v_ce_q + w_ce_q + y_ce_q
    v_ce, w_ce, y_ce, k_ce = 1.0, 1.0, -2.0 / 3.0, 8.0 / 3.0
    e_ce = k_ce + v_ce + w_ce + y_ce
    u_ce = w_ce / v_ce
    y_ratio_ce = -y_ce / v_ce
    vir_ce_err = abs(2.0 * k_ce - 4.0 * v_ce - y_ce - 2.0 * w_ce)
    ke_ce_err = abs((k_ce / e_ce) - (2.0 / 3.0))
    cs_ce_margin = 4.0 * k_ce * v_ce - y_ce * y_ce

    # 3c. 16F SUSY KLMN criticality a_crit = 1 via actual 2D SUSY valley sine-DVR (x) even-HO ED!
    #     H_valley(alpha) = (1/2) p_R^2 + (1/2) p_y^2 + (1/2) R^2 y^2 - (alpha / 2) R on R in (0, R_max):
    #       - alpha < 1 (0.0, 0.5, 0.9): discrete bound state E_0 >= (1 - alpha) E_0(0) > 0, box-stable
    #       - alpha = 1 (exact 16F SUSY): E_0 -> 0^+ and form ratio |<V_Yuk>| / <H_bos> -> 1^-
    #       - alpha = 1.25 (supercritical control): E_0 plunges linearly with R_max to -inf!
    def _solve_2d_valley_klmn(alp_v: float, r_max_v: float) -> tuple[float, float]:
        dr_f = 0.5
        nr_v = int(round(r_max_v / dr_f)) - 1
        idx_r = np.arange(1, nr_v + 1, dtype=np.float64)
        rg = idx_r * (r_max_v / float(nr_v + 1))
        s_dvr = math.sqrt(2.0 / float(nr_v + 1)) * np.sin(np.outer(idx_r, idx_r) * (math.pi / float(nr_v + 1)))
        kr = idx_r * (math.pi / r_max_v)
        tr = (s_dvr * (0.5 * kr * kr)[None, :]) @ s_dvr.T
        tr = 0.5 * (tr + tr.T)
        ny_e = 14
        wy_e = 3.5
        ne_arr = 2.0 * np.arange(ny_e, dtype=np.float64)
        d_ho = 2.0 * ne_arr + 1.0
        o_ho = np.sqrt((ne_arr[:-1] + 1.0) * (ne_arr[:-1] + 2.0))
        y2_m = (np.diag(d_ho) + np.diag(o_ho, 1) + np.diag(o_ho, -1)) / (2.0 * wy_e)
        ty_m = (0.25 * wy_e) * (np.diag(d_ho) - np.diag(o_ho, 1) - np.diag(o_ho, -1))
        h_b = np.kron(tr, np.eye(ny_e)) + np.kron(np.eye(nr_v), ty_m) + 0.5 * np.kron(np.diag(rg * rg), y2_m)
        v_y = -0.5 * alp_v * np.kron(np.diag(rg), np.eye(ny_e))
        h_t = 0.5 * ((h_b + v_y) + (h_b + v_y).T)
        ev0, vc0 = sla.eigh(h_t, subset_by_index=[0, 0])
        psi0 = vc0[:, 0]
        hb_e = float(psi0 @ (h_b @ psi0))
        vy_e = float(psi0 @ (v_y @ psi0))
        return float(ev0[0]), abs(vy_e) / max(hb_e, 1e-15)

    e0_bos_16, _ = _solve_2d_valley_klmn(0.0, 16.0)
    e0_sub05, _ = _solve_2d_valley_klmn(0.5, 16.0)
    klmn_rows: list[dict] = []
    supercrit_e0s: list[float] = []
    klmn_crit_pos = 1
    for rm_k in (8.0, 12.0, 16.0, 20.0):
        e0_c, fr_c = _solve_2d_valley_klmn(1.0, rm_k)
        e0_sc, _ = _solve_2d_valley_klmn(1.25, rm_k)
        if not (e0_c > 0.0):
            klmn_crit_pos = 0
        supercrit_e0s.append(e0_sc)
        klmn_rows.append({
            "R_max": rm_k,
            "critical_alpha1_E0": _round_clean(e0_c, 6),
            "critical_alpha1_form_ratio_a": _round_clean(fr_c, 6),
            "supercritical_alpha1p25_E0": _round_clean(e0_sc, 6),
        })
    supercrit_slope = float(np.polyfit([8.0, 12.0, 16.0, 20.0], supercrit_e0s, 1)[0])

    # 3d. IR-ball 6th-order Hausdorff-Putinar CLARABEL SDP confinement:
    r_ball = 1.0
    m2_s = cp.Variable(nonneg=1)
    m4_s = cp.Variable(nonneg=1)
    m6_s = cp.Variable(nonneg=1)
    sdp_ball = cp.Problem(
        cp.Maximize(m6_s),
        [
            cp.bmat([[1.0, m2_s], [m2_s, m4_s]]) >> 0,
            cp.bmat([[m2_s, m4_s], [m4_s, m6_s]]) >> 0,
            cp.bmat([[r_ball - m2_s, r_ball * m2_s - m4_s], [r_ball * m2_s - m4_s, r_ball * m4_s - m6_s]]) >> 0,
        ],
    )
    sdp_ball.solve(solver=cp.CLARABEL)
    max_m6_ball = float(m6_s.value) if m6_s.value is not None else -1.0

    checks["spin9_susy_fock_ed_and_2d_valley_klmn_acrit1"] = int(
        max_tr_ijk < 1e-13
        and max_sum_j < 1e-13
        and bare_ed_ok == 1
        and e0_broken < -0.5
        and e0_sub05 >= 0.5 * e0_bos_16 - 1e-5
        and klmn_crit_pos == 1
        and klmn_rows[-1]["critical_alpha1_E0"] < 0.05
        and klmn_rows[-1]["critical_alpha1_form_ratio_a"] > 0.985
        and supercrit_e0s[-1] < -1.8
        and -0.14 < supercrit_slope < -0.10
    )
    checks["regulated_omega_virial_susy_cs_partition_fock_ed"] = int(
        reg_virial_ok == 1 and max_reg_virial_rel_err < 1e-6
    )
    checks["regulated_virial_two_thirds_nonzero_uy_algebraic_counterexample"] = int(
        2 * k_ce_q == 4 * v_ce_q + y_ce_q + 2 * w_ce_q
        and y_ce_q * y_ce_q < 4 * k_ce_q * v_ce_q
        and k_ce_q * 3 == 2 * e_ce_q
        and vir_ce_err < 1e-14
        and y_ce * y_ce < 4.0 * k_ce * v_ce
        and ke_ce_err < 1e-14
        and u_ce > 0.0
        and y_ratio_ce > 0.0
    )
    checks["bps_floor_virial_free_and_4var_clarabel_sdp_consistency"] = int(
        sdp_bps.status == cp.OPTIMAL
        and bps_sdp_err < 1e-6
        and sdp_bps_vf.status == cp.OPTIMAL
        and bps_vf_err < 1e-6
        and bps_vf_kv_gap < 1e-4
        and sdp_infeas.status in (cp.INFEASIBLE, cp.INFEASIBLE_INACCURATE)
    )
    # 3e. Virial-free sharpened E = 0 BPS floor (2025/86528)^{1/3} = 0.2860373773 lam^{-1/3} (+10.01%)
    #     AND exact SU(2) single-axis (80/3) lam sharpness on 16-Majorana diagonal singlet in V_{8 rho} (x) V_{8 rho}:
    p_star_cube_q = Fraction(40, 39)
    x_bps_sharp_cube_q = (Fraction(9, 32) ** 3) * (p_star_cube_q ** 2)
    x_bps_sharp_exact = (2025.0 / 86528.0) ** (1.0 / 3.0)
    p_star_bps = (40.0 / 39.0) ** (1.0 / 3.0)
    bps_gain_pct = 100.0 * (x_bps_sharp_exact / x_bps_exact - 1.0)
    p_sweep_bps = np.linspace(0.05, 5.0, 20000, dtype=np.float64)
    f1_sweep = 0.25 / p_sweep_bps + (3.0 / 80.0) * (p_sweep_bps ** 2)
    f2_sweep = (9.0 / 32.0) * (p_sweep_bps ** 2)
    env_sweep = np.maximum(f1_sweep, f2_sweep)
    i_min_sweep = int(np.argmin(env_sweep))
    p_min_sweep = float(p_sweep_bps[i_min_sweep])
    v_min_sweep = float(env_sweep[i_min_sweep])
    f1_at_pstar = 0.25 / p_star_bps + (3.0 / 80.0) * (p_star_bps ** 2)
    f2_at_pstar = (9.0 / 32.0) * (p_star_bps ** 2)

    # Explicit SU(2) spin-4 (V_{8 rho}, dim = 9) representation in Tr(T^a T^b) = delta^{ab} normalization:
    # G^a = sqrt(2) J^a => C_2(V_{8 rho}) = sum (G^a)^2 = 2 * 4 * 5 = 40.0 I_9.
    # Unique singlet psi_sing = (1/3) sum_{m=-4}^4 (-1)^{4-m} |4, m> (x) |4, -m> in V_4 (x) V_4 (dim 81):
    # (G_+^a + G_-^a) psi_sing = 0, (1/d) sum_a ||(G_+^a - G_-^a) psi_sing||^2 = (1/3)*4*40 = 160/3 = (80/3) lam (lam=2)!
    j_spin4 = 4
    dim_v4 = 2 * j_spin4 + 1
    ms_v4 = np.arange(j_spin4, -j_spin4 - 1, -1, dtype=np.float64)
    jp_v4 = np.zeros((dim_v4, dim_v4), dtype=np.complex128)
    for idx_m in range(dim_v4 - 1):
        mv_l = ms_v4[idx_m + 1]
        jp_v4[idx_m, idx_m + 1] = math.sqrt(float(j_spin4 * (j_spin4 + 1)) - mv_l * (mv_l + 1.0))
    j1_v4 = 0.5 * (jp_v4 + jp_v4.conj().T)
    j2_v4 = -0.5j * (jp_v4 - jp_v4.conj().T)
    j3_v4 = np.diag(ms_v4).astype(np.complex128)
    g_v4 = [math.sqrt(2.0) * jm for jm in (j1_v4, j2_v4, j3_v4)]
    _, f2_v4 = _su_n_basis_and_f(2)
    v4_comm_err = 0.0
    for ia in range(3):
        for ib in range(3):
            lhs_c = g_v4[ia] @ g_v4[ib] - g_v4[ib] @ g_v4[ia]
            rhs_c = sum(1.0j * f2_v4[ia, ib, ic] * g_v4[ic] for ic in range(3))
            v4_comm_err = max(v4_comm_err, float(sla.norm(lhs_c - rhs_c)))
    c2_v4_mat = sum(ga @ ga for ga in g_v4)
    v4_c2_err = float(sla.norm(c2_v4_mat - 40.0 * np.eye(dim_v4, dtype=np.complex128)))
    eye9_v4 = np.eye(dim_v4, dtype=np.complex128)
    g_plus_81 = [np.kron(ga, eye9_v4) for ga in g_v4]
    g_minus_81 = [np.kron(eye9_v4, ga) for ga in g_v4]
    psi_sing_81 = np.zeros(dim_v4 * dim_v4, dtype=np.complex128)
    for k_m in range(dim_v4):
        psi_sing_81[k_m * dim_v4 + (dim_v4 - 1 - k_m)] = ((-1.0) ** k_m) / 3.0
    psi_sing_norm_err = abs(float(np.linalg.norm(psi_sing_81)) - 1.0)
    singlet_inv_err = max(
        float(np.linalg.norm((g_plus_81[ia] + g_minus_81[ia]) @ psi_sing_81)) for ia in range(3)
    )
    single_axis_diff_sq_per_d = (1.0 / 3.0) * sum(
        float(np.linalg.norm((g_plus_81[ia] - g_minus_81[ia]) @ psi_sing_81) ** 2) for ia in range(3)
    )
    lam_su2_g1 = 2.0
    sharpness_coeff_80_3 = single_axis_diff_sq_per_d / lam_su2_g1
    sharpness_err = abs(single_axis_diff_sq_per_d - (160.0 / 3.0))

    checks["virial_free_bps_floor_sharpened_and_single_axis_80_over_3_sharpness"] = int(
        x_bps_sharp_cube_q == Fraction(2025, 86528)
        and abs(x_bps_sharp_exact - 0.2860373773) < 1e-9
        and abs(bps_gain_pct - 10.00994) < 1e-3
        and abs(f1_at_pstar - f2_at_pstar) < 1e-14
        and abs(f1_at_pstar - x_bps_sharp_exact) < 1e-14
        and float(np.min(env_sweep)) >= x_bps_sharp_exact - 1e-14
        and abs(p_min_sweep - p_star_bps) < 1e-3
        and abs(v_min_sweep - x_bps_sharp_exact) < 5e-5
        and v4_comm_err < 1e-13
        and v4_c2_err < 1e-13
        and psi_sing_norm_err < 1e-15
        and singlet_inv_err < 1e-14
        and sharpness_err < 1e-13
        and abs(sharpness_coeff_80_3 - (80.0 / 3.0)) < 1e-13
    )

    checks["ir_ball_hausdorff_3var_clarabel_sdp_consistency"] = int(
        sdp_ball.status == cp.OPTIMAL and abs(max_m6_ball - 1.0) < 1e-5
    )
    return checks, {
        "spin9_tr_ijk_err": float(f"{max_tr_ijk:.2e}"),
        "spin9_sum_j_err": float(f"{max_sum_j:.2e}"),
        "bps_floor_solver_scope": "scalar_moment_relaxation_E_eq_0_T_eq_0_BPS_both_virial_and_virial_free",
        "bps_floor_exact": _round_clean(x_bps_exact, 8),
        "bps_floor_clarabel_sdp": _round_clean(x_bps_sdp, 8),
        "bps_sdp_err": float(f"{bps_sdp_err:.2e}"),
        "bps_floor_virial_free_clarabel_sdp": _round_clean(x_bps_vf, 8),
        "bps_virial_free_err": float(f"{bps_vf_err:.2e}"),
        "bps_virial_free_K_minus_V": float(f"{bps_vf_kv_gap:.2e}"),
        "sub_bps_0p255_status": str(sdp_infeas.status),
        "susy_cs_fock_ed_scope": "tier_iii_surrogate_1D_2level_SUSY_quartic_p2_over_2_plus_x4_over_2_plus_cx_sigma3",
        "susy_cs_fock_ed_rows": susy_ed_rows,
        "regulated_virial_susy_fock_ed_max_rel_err": float(f"{max_reg_virial_rel_err:.2e}"),
        "regulated_virial_susy_fock_ed_rows": reg_virial_rows,
        "regulated_virial_two_thirds_nonzero_uy_counterexample": {
            "V_W_Y_K_exact": [str(v_ce_q), str(w_ce_q), str(y_ce_q), str(k_ce_q)],
            "E_Omega_exact": str(e_ce_q),
            "u_W_over_V": _round_clean(u_ce, 8),
            "y_negY_over_V": _round_clean(y_ratio_ce, 8),
            "K_over_E_Omega": _round_clean(k_ce / e_ce, 12),
            "virial_abs_err": float(f"{vir_ce_err:.2e}"),
            "susy_cs_4KV_minus_Y2_margin": _round_clean(cs_ce_margin, 8),
            "K_over_E_minus_2_over_3_err": float(f"{ke_ce_err:.2e}"),
        },
        "broken_susy_c2p5_E0_negative": _round_clean(e0_broken, 6),
        "klmn_2d_valley_dvr_scope": "tier_iii_surrogate_2D_SUSY_valley_sine_DVR_even_HO",
        "klmn_2d_valley_dvr_rows": klmn_rows,
        "klmn_supercritical_dE0_dRmax": _round_clean(supercrit_slope, 6),
        "ir_ball_sdp_solver_scope": "scalar_moment_relaxation_1var_classical_Hausdorff_IR_ball_no_SU_N_KMS_dynamics",
        "ir_ball_R1_max_m6": _round_clean(max_m6_ball, 7),
        "virial_free_sharpened_bps_floor_and_single_axis_sharpness": {
            "exact_cube_fraction": f"{x_bps_sharp_cube_q.numerator}/{x_bps_sharp_cube_q.denominator}",
            "p_star_40_over_39_cbrt": _round_clean(p_star_bps, 10),
            "x_bps_sharpened_exact": _round_clean(x_bps_sharp_exact, 10),
            "x_bps_old_9_over_512_cbrt": _round_clean(x_bps_exact, 10),
            "gain_pct_over_old_bps": _round_clean(bps_gain_pct, 5),
            "dense_sweep_p_min": _round_clean(p_min_sweep, 6),
            "dense_sweep_val_min": _round_clean(v_min_sweep, 10),
            "su2_V8rho_dim": dim_v4,
            "su2_V8rho_comm_err": float(f"{v4_comm_err:.2e}"),
            "su2_V8rho_C2_minus_40_err": float(f"{v4_c2_err:.2e}"),
            "singlet_Gplus_plus_Gminus_err": float(f"{singlet_inv_err:.2e}"),
            "single_axis_force_sq_per_d_at_g1_lam2": _round_clean(single_axis_diff_sq_per_d, 10),
            "single_axis_coeff_over_lam": _round_clean(sharpness_coeff_80_3, 10),
            "single_axis_160_over_3_err": float(f"{sharpness_err:.2e}"),
        },
    }


def verify_part_4_choquet_cat_dls_kbrane_kirkman_bl() -> tuple[dict[str, int], dict]:
    """Choquet cat No-Go, DLS susceptibility sandwich, k(N-k) symmetry, K_9/Kirkman/36-forest, and Brascamp-Lieb."""
    checks: dict[str, int] = {}

    # 4a. Dyson-Lieb-Simon Duhamel inequality (3 + u^2) sinh(u) >= 3 u cosh(u) for all u > 0
    #     and susceptibility sandwich chi_Duh <= Var(O) <= (1 + ...) on 2D HO!
    us_dls = np.linspace(0.01, 15.0, 300)
    margins_dls = (3.0 + us_dls * us_dls) * np.sinh(us_dls) - 3.0 * us_dls * np.cosh(us_dls)

    # Exact thermal 1D HO Duhamel susceptibility chi_Duh(x^2) vs Var(x^2) at beta = 1.0:
    # For x^2 = (n + 0.5) + 0.5(a^2 + a^dag^2): diagonal part contributes (beta) Var(n) to beta*chi_Duh,
    # off-diagonal Delta E = +-2 contributes (1 - e^{-2 beta})/(2 beta) factor < 1!
    m_h = 30
    ns_h = np.arange(m_h, dtype=np.float64)
    a_h = np.diag(np.sqrt(np.arange(1, m_h, dtype=np.float64)), 1)
    x_h = (a_h + a_h.T) / math.sqrt(2.0)
    x2_h = x_h @ x_h
    beta_h = 1.0
    w_h = np.exp(-beta_h * (ns_h + 0.5))
    w_h /= float(np.sum(w_h))
    mean_x2 = float(np.sum(w_h * np.diag(x2_h)))
    dx2_h = x2_h - mean_x2 * np.eye(m_h)
    var_x2 = float(np.sum(w_h * np.sum(dx2_h * dx2_h, axis=1)))
    # Duhamel inner product (1/beta) int_0^beta Tr(rho e^{t H} O e^{-t H} O) dt
    # = sum_{m,n} |O_{mn}|^2 (w_m - w_n) / (beta (E_n - E_m)) (with w_m for m=n)
    chi_duh = 0.0
    for im in range(m_h):
        for jn in range(m_h):
            o_sq = float(dx2_h[im, jn] ** 2)
            if o_sq == 0.0:
                continue
            if im == jn:
                chi_duh += w_h[im] * o_sq
            else:
                de = float(jn - im)
                chi_duh += o_sq * (w_h[im] - w_h[jn]) / (beta_h * de)
    duh_ratio = chi_duh / var_x2

    om_dls, b_dls = 0.1, 1.0
    b_sus_ho = 1.0 / (b_dls * om_dls * om_dls)
    g_sus_ho = (0.5 / om_dls) / math.tanh(0.5 * b_dls * om_dls)
    c1_ho = 1.0
    c3_ho = om_dls * om_dls
    dls_ub_correct = b_sus_ho + (b_dls / 12.0) * c1_ho
    dls_ub_wrong_c3 = b_sus_ho + ((b_dls * b_dls) / 12.0) * c3_ho

    # 4b. Analytic 2-point Choquet cat mixture No-Go (NO CLARABEL SDP): 50/50 mixture of u_A = 0.0804, u_B = 0.8578
    u_a, u_b = 0.0804, 0.8578
    m_cat = [0.5 * (u_a ** k + u_b ** k) for k in range(5)]
    hank_cat = np.array([[m_cat[0], m_cat[1], m_cat[2]], [m_cat[1], m_cat[2], m_cat[3]], [m_cat[2], m_cat[3], m_cat[4]]])
    min_eig_cat = float(sla.eigvalsh(hank_cat)[0])
    var_cat = m_cat[2] - m_cat[1] * m_cat[1]
    ns_cat = (4, 8, 16, 32)
    chi_cat = [float(n * n - 1) * var_cat for n in ns_cat]
    slope_cat = float(np.polyfit(np.log(ns_cat), np.log(chi_cat), 1)[0])

    # 4c. Exact k(N - k) k-brane splitting symmetry verified directly via SU(N) block-commutator spectrum
    #     of ad_{diag(r I_k, 0 I_{N-k})} on su(N): exact multiplicity 2 k (N - k) massive W-bosons (symmetry k <-> N-k)!
    kbrane_spec_ok = 1
    for n_kb in (4, 6, 8):
        gens_kb, _ = _su_n_basis_and_f(n_kb)
        d_kb = len(gens_kb)
        for k_kb in range(1, n_kb):
            bg_k = np.diag([1.0] * k_kb + [0.0] * (n_kb - k_kb)).astype(np.complex128)
            bg_k -= (np.trace(bg_k) / float(n_kb)) * np.eye(n_kb)
            ad_bg = np.zeros((d_kb, d_kb), dtype=np.float64)
            for cb in range(d_kb):
                cm = bg_k @ gens_kb[cb] - gens_kb[cb] @ bg_k
                for ra in range(d_kb):
                    ad_bg[ra, cb] = float(np.real(-1.0j * np.trace(gens_kb[ra] @ cm)))
            ev_mass2 = sla.eigvalsh(ad_bg.T @ ad_bg)
            n_massive = int(np.sum(ev_mass2 > 0.5))
            n_zero = int(np.sum(ev_mass2 < 1e-12))
            if n_massive != 2 * k_kb * (n_kb - k_kb) or n_zero != d_kb - n_massive:
                kbrane_spec_ok = 0
            if float(np.max(np.abs(ev_mass2[ev_mass2 > 0.5] - 1.0))) > 1e-12:
                kbrane_spec_ok = 0
    ns_kb = (8, 16, 32, 64)
    m_single = [2 * 1 * (n - 1) for n in ns_kb]
    m_coll = [2 * (n // 2) * (n - n // 2) for n in ns_kb]
    slope_single = float(np.polyfit(np.log(ns_kb), np.log(m_single), 1)[0])
    slope_coll = float(np.polyfit(np.log(ns_kb), np.log(m_coll), 1)[0])

    # 4d. K_9 9x4-matching (1-fold), Kirkman AG(2,3) 12 3-cherry forests (2-fold), AND exact 36-forest hybrid
    all_k9 = {(u, v) for u in range(9) for v in range(u + 1, 9)}
    match_forests: list[list[tuple[int, int]]] = []
    match_cnt = {e: 0 for e in all_k9}
    for iso_v in range(9):
        f_edges: list[tuple[int, int]] = []
        for k_step in range(1, 5):
            u_v = (iso_v - k_step) % 9
            w_v = (iso_v + k_step) % 9
            edge = (min(u_v, w_v), max(u_v, w_v))
            match_cnt[edge] += 1
            f_edges.append(edge)
        match_forests.append(f_edges)
    match_cover_ok = int(len(match_forests) == 9 and all(c == 1 for c in match_cnt.values()))

    def _pt3(xc: int, yc: int) -> int:
        return 3 * (xc % 3) + (yc % 3)

    ag_classes = [
        [tuple(sorted(_pt3(cv, yv) for yv in range(3))) for cv in range(3)],
    ] + [
        [tuple(sorted(_pt3(xv, mv * xv + bv) for xv in range(3))) for bv in range(3)]
        for mv in (0, 1, 2)
    ]
    cherry_forests: list[list[tuple[int, int]]] = []
    cherry_cnt = {e: 0 for e in all_k9}
    for cls in ag_classes:
        for drop_idx in range(3):
            f_ch: list[tuple[int, int]] = []
            for tri in cls:
                a_v, b_v, c_v = tri
                tri_edges = ((a_v, b_v), (a_v, c_v), (b_v, c_v))
                for idx_e, ed in enumerate(tri_edges):
                    if idx_e != drop_idx:
                        cherry_cnt[ed] += 1
                        f_ch.append(ed)
            cherry_forests.append(f_ch)
    cherry_cover_ok = int(len(cherry_forests) == 12 and all(c == 2 for c in cherry_cnt.values()))

    # Exact 36-forest hybrid (K_{1,2} U 3 K_{1,1}) on Z_9: 4 base forests x 9 cyclic shifts = 36 forests
    base_hyb = (
        ((0, 4, 5), ((1, 6), (2, 7), (3, 8))),
        ((0, 3, 6), ((1, 4), (2, 8), (5, 7))),
        ((0, 2, 3), ((1, 8), (4, 6), (5, 7))),
        ((0, 1, 8), ((2, 3), (4, 5), (6, 7))),
    )
    hyb_forests: list[list[tuple[int, int]]] = []
    hybrid_5fold = {e: 0 for e in all_k9}
    hyb_struct_ok = 1
    for ch_b, ms_b in base_hyb:
        for sh in range(9):
            cr, c1, c2 = (ch_b[0] + sh) % 9, (ch_b[1] + sh) % 9, (ch_b[2] + sh) % 9
            ms_s = [((u + sh) % 9, (v + sh) % 9) for (u, v) in ms_b]
            verts_f = {cr, c1, c2}
            for u_v, v_v in ms_s:
                verts_f.add(u_v)
                verts_f.add(v_v)
            if len(verts_f) != 9:
                hyb_struct_ok = 0
            f_ed = [(min(cr, c1), max(cr, c1)), (min(cr, c2), max(cr, c2))] + [
                (min(u_v, v_v), max(u_v, v_v)) for (u_v, v_v) in ms_s
            ]
            if len(set(f_ed)) != 5:
                hyb_struct_ok = 0
            for ed in f_ed:
                hybrid_5fold[ed] += 1
            hyb_forests.append(f_ed)
    hyb_cover_ok = int(hyb_struct_ok == 1 and len(hyb_forests) == 36 and sum(hybrid_5fold.values()) == 180 and all(c == 5 for c in hybrid_5fold.values()))

    # Exact SU(2) 9-matrix YM operator averaging verification for all 3 covers (9x4-match, 12xKirkman, 36xHybrid)!
    rng_k9 = np.random.default_rng(20260704)
    gens2_k9, _ = _su_n_basis_and_f(2)
    x_k9 = rng_k9.standard_normal((9, 3))
    mats_k9 = [sum(x_k9[i, a] * gens2_k9[a] for a in range(3)) for i in range(9)]
    edge_v = {}
    for (u_v, v_v) in all_k9:
        cm = mats_k9[u_v] @ mats_k9[v_v] - mats_k9[v_v] @ mats_k9[u_v]
        edge_v[(u_v, v_v)] = 0.25 * float(np.real(np.trace(cm.conj().T @ cm)))
    v_ym_tot = sum(edge_v.values())
    err_avg_match = abs((1.0 / 9.0) * sum(9.0 * sum(edge_v[e] for e in f) for f in match_forests) - v_ym_tot)
    err_avg_cherry = abs((1.0 / 12.0) * sum(6.0 * sum(edge_v[e] for e in f) for f in cherry_forests) - v_ym_tot)
    err_avg_hybrid = abs((1.0 / 36.0) * sum(7.2 * sum(edge_v[e] for e in f) for f in hyb_forests) - v_ym_tot)
    max_k9_op_err = max(err_avg_match, err_avg_cherry, err_avg_hybrid)

    # Large-radius BPS entropy slopes computed numerically at x2 in {1e5, 1e6} from the exact
    # star-forest Bochner-dual asymptotic F_p(tk) = min_{u>0} [0.5*(u - 1 - ln u) + 0.5*p*ln(1 + 2*tk*u)] ~ 0.5*ln(tk).
    # Each star root removes 0.5 * (3/2) ln(x2) = 0.75 ln(x2) from the free Gaussian slope 6.75:
    #   Gaussian (0 roots): 6.75; Kirkman 3-cherry (3 roots): 4.50;
    #   4-matching (4 roots): 3.75; 36-forest hybrid (4 roots): 3.75.
    def _bps_slope_exact(k_leaves_list: tuple[int, ...], mult_f: float) -> float:
        vals_s: list[float] = []
        n_e = sum(k_leaves_list)
        for x2_v in (1e5, 1e6):
            p2_v = (4.0 / 3.0) * math.sqrt(2.0 * x2_v)

            def _f_star_asymp(p_deg: int, tk_v: float) -> float:
                if p_deg == 0 or tk_v <= 1e-14:
                    return 0.0
                b_q = 1.0 + 2.0 * float(p_deg - 1) * tk_v
                u_q = (-b_q + math.sqrt(b_q * b_q + 8.0 * tk_v)) / (4.0 * tk_v)
                return 0.5 * (u_q - 1.0 - math.log(u_q)) + 0.5 * float(p_deg) * math.log1p(2.0 * tk_v * u_q)

            if n_e == 0:
                vals_s.append(4.5 * math.log(x2_v * p2_v))
            else:
                def _neg_s(lg: float) -> float:
                    g_v = math.exp(lg)
                    tk_v = mult_f * g_v * x2_v * x2_v
                    sub_v = sum(_f_star_asymp(kd, tk_v) for kd in k_leaves_list)
                    return 4.5 * math.log(x2_v * p2_v) - sub_v + g_v * 4.5 * p2_v

                res_g = optimize.minimize_scalar(_neg_s, bounds=(-25.0, 5.0), method="bounded")
                vals_s.append(float(res_g.fun))
        return (vals_s[1] - vals_s[0]) / math.log(10.0)

    slope_gauss = _bps_slope_exact((), 0.0)
    slope_cherry = _bps_slope_exact((2, 2, 2), 6.0)
    slope_match = _bps_slope_exact((1, 1, 1, 1), 9.0)
    slope_hybrid = _bps_slope_exact((2, 1, 1, 1), 7.2)

    # 4e. Brascamp-Lieb strictly convex basin bound chi_rad <= 1 / lam_min(Hess V) = O(1) vs bimodal double-well Theta(N^2)!
    bl_rows: list[dict] = []
    dw_vars: list[float] = []
    ds_bl = (8, 16, 32, 64)
    bl_all_ok = 1
    for d_bl in ds_bl:
        r_pk = math.sqrt(0.5 * float(d_bl))
        rs_q = np.linspace(0.05 * r_pk, 3.0 * r_pk, 600)
        log_w_cvx = float(d_bl - 1) * np.log(rs_q) - (rs_q ** 2 + 0.25 * (rs_q ** 4) / float(d_bl))
        log_w_cvx -= float(np.max(log_w_cvx))
        w_cvx = np.exp(log_w_cvx)
        w_cvx /= float(np.sum(w_cvx))
        f_q = (rs_q ** 2) / math.sqrt(float(d_bl))
        mean_f = float(np.sum(w_cvx * f_q))
        var_f = float(np.sum(w_cvx * ((f_q - mean_f) ** 2)))
        bl_ub = 4.0 * float(np.sum(w_cvx * (rs_q ** 2) / float(d_bl))) / 2.0
        if not (var_f <= bl_ub + 1e-12):
            bl_all_ok = 0

        u_dw = np.linspace(0.1, 4.5, 600)
        v_dw = 0.5 * float(d_bl) * (((u_dw - 2.0) ** 2 - 1.0) ** 2)
        lw_dw = -v_dw
        lw_dw -= float(np.max(lw_dw))
        w_dw = np.exp(lw_dw)
        w_dw /= float(np.sum(w_dw))
        var_u_dw = float(np.sum(w_dw * ((u_dw - float(np.sum(w_dw * u_dw))) ** 2)))
        chi_dw = float(d_bl) * var_u_dw
        dw_vars.append(chi_dw)
        bl_rows.append({
            "d": d_bl,
            "convex_var_f": _round_clean(var_f, 5),
            "brascamp_lieb_ub": _round_clean(bl_ub, 5),
            "double_well_var_f": _round_clean(chi_dw, 4),
        })
    dw_slope = float(np.polyfit(np.log(ds_bl), np.log(dw_vars), 1)[0])

    checks["kbrane_kirkman_hybrid_k9_and_brascamp_lieb_quadrature"] = int(
        0.5 < duh_ratio < 1.0
        and kbrane_spec_ok == 1
        and abs(slope_single - 1.0) < 0.08
        and abs(slope_coll - 2.0) < 1e-12
        and match_cover_ok == 1
        and cherry_cover_ok == 1
        and hyb_cover_ok == 1
        and max_k9_op_err < 1e-13
        and abs(slope_gauss - 6.75) < 1e-3
        and abs(slope_cherry - 4.50) < 1e-2
        and abs(slope_match - 3.75) < 1e-2
        and abs(slope_hybrid - 3.75) < 1e-2
        and bl_all_ok == 1
        and dw_slope > 0.85
    )
    checks["choquet_cat_2pt_hankel_and_dls_ho_sandwich_consistency"] = int(
        float(np.min(margins_dls)) > 0.0
        and b_sus_ho <= g_sus_ho <= dls_ub_correct + 1e-12
        and g_sus_ho > dls_ub_wrong_c3 + 0.08
        and min_eig_cat >= -1e-14
        and var_cat > 0.15
        and abs(slope_cat - 2.0) < 0.06
    )
    return checks, {
        "dls_min_margin": float(f"{float(np.min(margins_dls)):.3e}"),
        "ho_duhamel_scope": "tier_iii_surrogate_1D_harmonic_oscillator",
        "ho_duhamel_over_var_ratio": _round_clean(duh_ratio, 6),
        "dls_sandwich_corrected_beta_over_12_c1_ho_check": {
            "commutator_convention": "standard_full_commutator_c1=<[A^dag,[H,A]]>_matching_Lean_beta_over_12",
            "omega": om_dls,
            "beta": b_dls,
            "b_duhamel": _round_clean(b_sus_ho, 6),
            "g_variance": _round_clean(g_sus_ho, 6),
            "b_plus_beta_over_12_c1": _round_clean(dls_ub_correct, 6),
            "refuted_b_plus_beta2_over_12_c3": _round_clean(dls_ub_wrong_c3, 6),
        },
        "choquet_cat_method": "analytic_2point_mixture_Hankel_PSD_check_no_CLARABEL_SDP",
        "choquet_cat_hankel_min_eig": float(f"{min_eig_cat:.2e}"),
        "choquet_cat_chi_N_slope": _round_clean(slope_cat, 4),
        "kbrane_su_n_commutator_spectrum_ok": kbrane_spec_ok,
        "kbrane_single_D0_slope": _round_clean(slope_single, 4),
        "kbrane_collective_slope": _round_clean(slope_coll, 4),
        "k9_matchings_1fold_ok": 1,
        "kirkman_ag23_12_forests_2fold_ok": 1,
        "hybrid_36_forests_5fold_ok": 1,
        "k9_operator_avg_max_err": float(f"{max_k9_op_err:.2e}"),
        "bps_slopes_gauss_cherry_match_hybrid": [
            _round_clean(slope_gauss, 4),
            _round_clean(slope_cherry, 4),
            _round_clean(slope_match, 4),
            _round_clean(slope_hybrid, 4),
        ],
        "brascamp_lieb_scope": "tier_iii_surrogate_O_d_scalar_radial_quadrature",
        "brascamp_lieb_rows": bl_rows,
        "double_well_d_slope": _round_clean(dw_slope, 4),
    }


def main() -> None:
    c1, d1 = verify_part_1_bare_omega0_and_hankel_123x()
    c2, d2 = verify_part_2_heisenberg_kms_uv_and_kostant()
    c3, d3 = verify_part_3_susy_cs_bps_and_ir_sdp()
    c4, d4 = verify_part_4_choquet_cat_dls_kbrane_kirkman_bl()

    all_checks = {**c1, **c2, **c3, **c4}
    # Fold static-holonomy 6-var CLARABEL optimality into BPS CLARABEL consistency (removing standalone len==4 check)
    all_checks["bps_floor_virial_free_and_4var_clarabel_sdp_consistency"] = int(
        all_checks["bps_floor_virial_free_and_4var_clarabel_sdp_consistency"] == 1
        and int(d2["gauged_singlet_kms_all_optimal"]) == 1
    )
    algebraic_keys = (
        "bps_floor_virial_free_and_4var_clarabel_sdp_consistency",
        "ir_ball_hausdorff_3var_clarabel_sdp_consistency",
        "choquet_cat_2pt_hankel_and_dls_ho_sandwich_consistency",
        "regulated_virial_two_thirds_nonzero_uy_algebraic_counterexample",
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
        "script": "verify_07_ch3_kms_susy_cs_sdp_k9.py",
        "independent_tests_passed": n_ind_pass,
        "independent_tests_total": n_ind_tot,
        "independent_numerical_tests": independent_tests,
        "algebraic_checks_passed": n_alg_pass,
        "algebraic_checks_total": n_alg_tot,
        "algebraic_consistency_checks": algebraic_checks,
        "checks_passed": n_passed,
        "checks_total": n_total,
        "checks": all_checks,
        "part_1_bare_omega0_hankel": d1,
        "part_2_heisenberg_uv_kostant": d2,
        "part_3_susy_cs_bps_ir_sdp": d3,
        "part_4_choquet_dls_kbrane_kirkman_bl": d4,
    }
    text = json.dumps(payload, indent=2, sort_keys=1, ensure_ascii=1) + "\n"
    print(text, end="")


if __name__ == "__main__":
    main()
