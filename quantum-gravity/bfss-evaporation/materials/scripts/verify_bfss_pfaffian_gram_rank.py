#!/usr/bin/env python3
"""
verify_bfss_pfaffian_gram_rank.py

Independent deterministic verification of finite-N 16F BFSS thermal Pfaffian
Gram-rank boundaries (r <= 5 non-negative, r <= 8 real, r = 6 rational negative
sign change lifted rigorously to all N >= 2 via SU(2) -> SU(N) block embedding
F_N = F_3 * (F_{2_R})^(N-2) * 1^((N-2)^2) with F_{2_R} = |det_{16}(T_+^(+))|^2 > 0,
r = 9 non-zero imaginary Pfaffian + exact zero-floating-point Q(sqrt(5)) Grassmann
all-(N >= 2) rank-9 complex-phase coefficient [y^9] Im ln F_N = 175/32 + (N-2)*(70 - (501/16)*sqrt(5))
in both positive-Yukawa and thermal (-V_Yuk) sign conventions), plus the exact SU(2)
Haar-projected all-order phase lower bound (c_2 = 1430/65536).

Strict hygiene: stdout only, zero disk writes, single-threaded deterministic,
zero warnings under `python3 -u -B -W error`.
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"

from fractions import Fraction
from functools import reduce
import math
import numpy as np
from scipy.linalg import expm


def build_clifford9():
    """Real symmetric 16x16 Spin(9) gamma matrices with prod(gamma_1..9) = -I_16."""
    J = np.array([[0, -1], [1, 0]], dtype=np.int64)
    X = np.array([[0, 1], [1, 0]], dtype=np.int64)
    Z = np.array([[1, 0], [0, -1]], dtype=np.int64)
    I2 = np.eye(2, dtype=np.int64)
    M = {"I": I2, "J": J, "X": X, "Z": Z}
    words = "JJII JXJI JXXJ JXZJ JZIJ JZJX JZJZ XIII ZIII".split()
    gs = [reduce(np.kron, [M[ch] for ch in w]) for w in words]
    I16 = np.eye(16, dtype=np.int64)
    for a, ga in enumerate(gs):
        assert np.array_equal(ga, ga.T), f"gamma_{a} not symmetric"
        for b, gb in enumerate(gs):
            assert np.array_equal(ga @ gb + gb @ ga, 2 * int(a == b) * I16)
    assert np.array_equal(reduce(np.matmul, gs), -I16), "orientation prod != -I16"
    return gs


def build_su2_adj():
    """Real skew-symmetric SU(2) adjoint generators L_a (v -> e_a x v)."""
    z = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 0]], dtype=np.int64)
    Ls = [np.roll(z, k, axis=(0, 1)) for k in (1, 2, 0)]
    for a in range(3):
        assert np.array_equal(Ls[a].T, -Ls[a])
    assert np.array_equal(Ls[0] @ Ls[1] - Ls[1] @ Ls[0], Ls[2])
    return Ls


def verify_algebraic_rank_symmetries(G, L, Kmat, hol_5):
    """Verify exact operator identities proving r <= 5 (F >= 0) and r <= 8 (F real)."""
    I48 = np.eye(48, dtype=np.int64)
    # 1) r <= 8: reflection along unused axis 9 (index 8) realizes X_1..8 -> -X_1..8
    # via SO(9) Spin lift R_8 = gamma_8 * (gamma_1..9) = -gamma_8 (since prod = -I).
    S_refl = np.kron(G[8], np.eye(3, dtype=np.int64))
    assert np.array_equal(S_refl @ S_refl, I48)
    assert np.array_equal(S_refl @ hol_5, hol_5 @ S_refl)
    for axis in range(8):
        for a in range(3):
            # S_refl * (gamma_axis x L_a) * S_refl = -(gamma_axis x L_a)
            assert np.array_equal(S_refl @ Kmat[axis][a] @ S_refl, -Kmat[axis][a])
    # Negative control: axis 9 (index 8) does NOT flip sign under S_refl
    assert np.array_equal(S_refl @ Kmat[8][0] @ S_refl, Kmat[8][0])

    # 2) r <= 5: 4 unused axes (indices 5,6,7,8) give J = gamma_5 gamma_6 (J^2 = -1)
    # and anti-linear Kramers C = (gamma_5 gamma_7 gamma_8) * conj, C^2 = -1.
    Jop = np.kron(G[5] @ G[6], np.eye(3, dtype=np.int64))
    Cop_lin = np.kron(G[5] @ G[7] @ G[8], np.eye(3, dtype=np.int64))
    assert np.array_equal(Jop @ Jop, -I48)
    assert np.array_equal(Cop_lin @ Cop_lin, -I48)  # real matrix => C^2 = Cop_lin^2 = -I
    # Anti-linear C commutes with i*J <=> Cop_lin * J = -J * Cop_lin (preserves +i eigenspace!)
    assert np.array_equal(Cop_lin @ Jop, -Jop @ Cop_lin)
    assert np.array_equal(Jop @ hol_5, hol_5 @ Jop)
    assert np.array_equal(Cop_lin @ hol_5, hol_5 @ Cop_lin)
    for axis in range(5):
        for a in range(3):
            A = Kmat[axis][a]
            # J commutes with i*A (since J commutes with A)
            assert np.array_equal(Jop @ A, A @ Jop)
            # C commutes with i*A <=> Cop_lin * A = -A * Cop_lin
            assert np.array_equal(Cop_lin @ A, -A @ Cop_lin)
    # Negative control: axis 6 (index 5) breaks J-commutation
    assert not np.array_equal(Jop @ Kmat[5][0], Kmat[5][0] @ Jop)


def det_bareiss_gaussian(re_mat, im_mat):
    """Exact fraction-free Bareiss determinant over Z[i]."""
    n = len(re_mat)
    a = [[(int(r), int(i)) for r, i in zip(row_r, row_i)] for row_r, row_i in zip(re_mat, im_mat)]
    sign = 1
    c, d = 1, 0
    for k in range(n - 1):
        piv = next((i for i in range(k, n) if a[i][k] != (0, 0)), None)
        if piv is None:
            return (0, 0)
        if piv != k:
            a[k], a[piv] = a[piv], a[k]
            sign = -sign
        e, f = a[k][k]
        z = c * c + d * d
        for i in range(k + 1, n):
            g, h = a[i][k]
            for j in range(k + 1, n):
                u, v = a[i][j]
                l_re, l_im = a[k][j]
                p = e * u - f * v - g * l_re + h * l_im
                q = e * v + f * u - g * l_im - h * l_re
                s, rem1 = divmod(p * c + q * d, z)
                t, rem2 = divmod(q * c - p * d, z)
                assert rem1 == 0 and rem2 == 0, "Bareiss non-exact division"
                a[i][j] = (s, t)
        c, d = e, f
    return (sign * a[-1][-1][0], sign * a[-1][-1][1])


def exact_pulse_pfaffian(pulses, t_val, hol_5, G, I48):
    """
    Exact rational determinant F^2 = det((I + O)/2) for a pulse train with y = log(t_val).
    Uses positive-Yukawa convention (+int h(A)); thermal (-V_Yuk) convention is exact complex conjugate.
    For len(pulses) <= 6, also computes exact signed F = det((I + g)/2) via J = gamma_6 gamma_7.
    """
    frac = Fraction(t_val)
    a, b = frac.numerator, frac.denominator
    x = I48.astype(object)
    y = np.zeros((48, 48), dtype=object)
    for A in pulses:
        A_obj = A.astype(object)
        C = (2 * a * b) * I48.astype(object) - ((a - b) ** 2) * (A_obj @ A_obj)
        D = (a * a - b * b) * A_obj
        x, y = C @ x - D @ y, D @ x + C @ y
    hol_obj = hol_5.astype(object)
    x, y = hol_obj @ x, hol_obj @ y
    denom = 5 * (2 * a * b) ** len(pulses)
    # Exact complex-orthogonality O^T O = I check
    assert np.array_equal(x.T @ x - y.T @ y, (denom * denom) * I48.astype(object))
    assert not np.any(x.T @ y + y.T @ x)

    re_int, im_int = det_bareiss_gaussian(denom * I48.astype(object) + x, y)
    scale48 = (2 * denom) ** 48
    re_q = Fraction(re_int, scale48)
    im_q = Fraction(im_int, scale48)

    signed_q = None
    if len(pulses) <= 6:
        J = np.kron(G[6] @ G[7], np.eye(3, dtype=np.int64))
        assert all(np.array_equal(A @ J, J @ A) for A in pulses)
        ix = [j for j, c_idx in enumerate(np.argmax(np.abs(J), axis=0)) if j < c_idx]
        assert len(ix) == 24
        sub = np.ix_(ix, ix)
        J_obj = J.astype(object)
        z_int, w_int = det_bareiss_gaussian(
            (denom * I48.astype(object) + x + y @ J_obj)[sub],
            (y - x @ J_obj)[sub],
        )
        signed_q = Fraction(z_int, (2 * denom) ** 24)
        assert w_int == 0 and im_int == 0 and signed_q * signed_q == re_q

    # Verify F^2 is an exact Gaussian-rational square
    norm_sq = re_q * re_q + im_q * im_q
    r_q = Fraction(math.isqrt(norm_sq.numerator), math.isqrt(norm_sq.denominator))
    assert r_q * r_q == norm_sq
    hp = (r_q + re_q) / 2
    hm = (r_q - re_q) / 2
    a_q = Fraction(math.isqrt(hp.numerator), math.isqrt(hp.denominator))
    b_q = Fraction(math.isqrt(hm.numerator), math.isqrt(hm.denominator)) * (1 if im_q > 0 else -1)
    assert a_q * a_q == hp and b_q * b_q == hm
    assert a_q * a_q - b_q * b_q == re_q and 2 * a_q * b_q == im_q
    return re_q, im_q, signed_q


def numeric_pulse_det(word, ys, Kmat, hol_5, I48, p11_convention=False):
    """Float64 check of det((I + O)/2). p11_convention flips X -> -X (conjugates F)."""
    sign = -1.0 if p11_convention else 1.0
    O = I48.astype(np.complex128)
    for axis, (col, r) in enumerate(zip(word, ys)):
        A = Kmat[axis][col].astype(np.float64)
        O = (I48 + 1j * sign * math.sinh(r) * A - (math.cosh(r) - 1.0) * (A @ A)) @ O
    return np.linalg.det((I48 + (hol_5 / 5.0) @ O) / 2.0)


def exact_9th_order_phase_series(As, L, hol_5, I48):
    """Exact rational extraction of [y^9] Im log F in +Yukawa (+175/32) and thermal (-175/32) conventions."""
    P = [I48.astype(object)]
    for A in As:
        A_obj = A.astype(object)
        P.append(np.zeros((48, 48), dtype=object))
        for j in range(len(P) - 1, 0, -1):
            P[j] = P[j] + A_obj @ P[j - 1]
    M = np.kron(np.eye(16, dtype=np.int64), 2 * np.eye(3, dtype=np.int64) + L[2]).astype(object)
    assert np.array_equal(M @ (5 * I48.astype(object) + hol_5.astype(object)), 4 * hol_5.astype(object))
    C = [None] + [M @ p for p in P[1:]]
    Q = [I48.astype(object)] + [np.zeros((48, 48), dtype=object) for _ in range(9)]
    terms_v00 = []
    for r in range(1, 10):
        Q_next = [None] * r
        for j in range(r, 10):
            acc = np.zeros((48, 48), dtype=object)
            for k in range(1, j - r + 2):
                acc = acc + C[k] @ Q[j - k]
            Q_next.append(acc)
        Q = Q_next
        tr9 = int(np.trace(Q[9]))
        terms_v00.append(Fraction(((-1) ** (r + 1)) * tr9, 2 * r * (4 ** r)))
    total_v00 = sum(terms_v00, Fraction(0))
    total_p11 = -total_v00
    assert total_v00 == Fraction(175, 32)
    assert total_p11 == Fraction(-175, 32)
    return terms_v00, total_v00, total_p11


def exact_su2_c2():
    """Exact rational integral c_2 = (2/pi) int_0^pi sin^2(a) cos^16(a) da = 1430/65536."""
    # int_0^pi cos^(2k)(a) da / pi = binom(2k, k) / 4^k
    def cos_even_avg(k):
        return Fraction(math.comb(2 * k, k), 4 ** k)
    c2 = 2 * (cos_even_avg(8) - cos_even_avg(9))
    assert c2 == Fraction(1430, 65536) == Fraction(715, 32768)
    return c2


def su2_all_order_phase_bounds(c2_frac):
    """All-order SU(2) Haar-projected phase lower bounds (box & smooth harmonic mass)."""
    c2 = float(c2_frac)
    box_rows = []
    for beta_R in (0.01, 0.05, 0.10):
        L_ub = 2.0 * beta_R
        D_ub = math.expm1(L_ub * L_ub)
        # J_9 = (sqrt(2) * L / 3) * sum_{k>=4} L^(2k)/k!
        exp_rem = math.exp(L_ub * L_ub) - sum((L_ub ** (2 * k)) / math.factorial(k) for k in range(4))
        J9_ub = (math.sqrt(2.0) * L_ub / 3.0) * exp_rem
        delta_ub = 2.0 * D_ub + J9_ub
        lb = c2 / (c2 + delta_ub)
        box_rows.append((beta_R, delta_ub, lb))

    # Smooth isotropic mass m^2 (single-state Gaussian singlet variational upper bound)
    d = 3
    D_dim = 9 * d
    smooth_rows = []
    for beta in (1e-3, 1e-5, 1e-7, 1e-12):
        for m2 in (1.0, math.sqrt(beta)):
            assert m2 > 8.0 * beta
            log_r = []
            for s in (1, 2):
                a = m2 - 4.0 * s * beta
                trial = D_dim * math.sqrt(a) / 2.0 + 9.0 * d / a
                lr = (4.0 * s * beta / a) * (
                    beta * trial - D_dim * math.log(2.0 * math.sinh(beta * math.sqrt(a) / 4.0))
                )
                log_r.append(lr)
            loss = 2.0 * math.expm1(log_r[0]) + (math.sqrt(2.0) / 3.0) * math.expm1(log_r[1])
            smooth_rows.append((beta, m2, c2 / (c2 + loss)))
    return box_rows, smooth_rows


def twisted_bridge_sanity(Kmat, hol_5, I48, beta=1.0, mass=1.8, npaths=128):
    """Fixed-holonomy SU(2) twisted oscillator bridge phase-loss sanity check."""
    rng = np.random.default_rng(7319)
    n_max = 32
    h = beta / n_max
    R = hol_5[:3, :3] / 5.0
    shift = np.zeros((n_max * 3, n_max * 3))
    shift[:-3, 3:] = np.eye((n_max - 1) * 3)
    shift[-3:, :3] = R.T
    kin = 2.0 * mass / math.sinh(mass * h)
    P_prec = kin * (2.0 * math.cosh(mass * h) * np.eye(n_max * 3) - shift - shift.T)
    gauss = rng.normal(size=(n_max * 3, npaths * 9))
    sample = np.linalg.solve(np.linalg.cholesky(P_prec).T, gauss)
    X = sample.T.reshape(npaths, 9, n_max, 3).transpose(0, 2, 1, 3)

    Kflat = np.reshape(Kmat, (27, 48 * 48)).astype(np.float64)
    s_grid = np.arange(1, 17)[:, None, None] / 16.0
    out = []
    for Nt in (8, 16, 32):
        fields = X[:, :: n_max // Nt, :, :]
        gram = fields.transpose(0, 1, 3, 2) @ fields
        ym = (beta / Nt) * np.sum(
            np.trace(gram, axis1=-2, axis2=-1) ** 2 - np.sum(gram ** 2, axis=(-1, -2)),
            axis=1,
        )
        assert np.all(ym >= -1e-12)
        F_vals = []
        worst_step = 0.0
        min_sv = 99.0
        mismatches = 0
        for x in fields:
            A = (x.reshape(Nt, 27) @ Kflat).reshape(Nt, 48, 48)
            # Thermal (-V_Yuk) sign (-i*sqrt(2)*beta/Nt * A)
            H = (-1j * math.sqrt(2.0) * beta / Nt) * A
            spec, V = np.linalg.eigh(H)
            P_mat = I48.astype(np.complex128)
            for v, z in zip(V, spec):
                P_mat = ((v * np.exp(s_grid * z)) @ v.conj().T) @ P_mat
            mat = (I48 + (hol_5 / 5.0) @ P_mat) / 2.0
            D_det = np.r_[float(Fraction(4, 5) ** 16), np.linalg.det(mat)]
            ph = np.unwrap(np.angle(D_det))
            mismatches += int(abs(ph[-1] - np.unwrap(np.angle(D_det[::2]))[-1]) > 0.1)
            worst_step = max(worst_step, float(np.max(np.abs(np.diff(ph)))))
            min_sv = min(min_sv, float(np.linalg.svd(mat[-1], compute_uv=False)[-1]))
            F_vals.append(math.sqrt(abs(D_det[-1])) * np.exp(0.5j * ph[-1]))
        F_arr = np.array(F_vals)
        W = np.abs(F_arr) * np.exp(-ym)
        loss = 0.5 * np.abs(1.0 - F_arr / np.abs(F_arr)) ** 2
        mean_loss = float((W @ loss) / W.sum())
        jack = ((W @ loss) - W * loss) / (W.sum() - W)
        se = float(math.sqrt((npaths - 1) / npaths * float(np.sum((jack - jack.mean()) ** 2))))
        ess = float((W.sum() ** 2) / (W @ W))
        out.append((Nt, mean_loss, se, ess, float(np.max(np.abs(np.angle(F_arr)))), worst_step, mismatches, min_sv))
    return out


def _build_suN_orthonormal_basis(n_col):
    """Real orthonormal basis of anti-Hermitian su(N) with <A, B> = -2 Tr(A B) = delta_{ab},
    starting with the upper-left su(2) generators T_a = diag(-i/2 sigma_a, 0_{N-2})."""
    basis = []
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sy = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    for sig_m in (sx, sy, sz):
        blk = np.zeros((n_col, n_col), dtype=np.complex128)
        blk[:2, :2] = -0.5j * sig_m
        basis.append(blk)
    for i in range(n_col):
        for j in range(i + 1, n_col):
            if i == 0 and j == 1:
                continue
            mat_sym = np.zeros((n_col, n_col), dtype=np.complex128)
            mat_sym[i, j] = -0.5j
            mat_sym[j, i] = -0.5j
            mat_skew = np.zeros((n_col, n_col), dtype=np.complex128)
            mat_skew[i, j] = -0.5
            mat_skew[j, i] = 0.5
            basis.append(mat_sym)
            basis.append(mat_skew)
    for k in range(2, n_col):
        vec = np.zeros(n_col, dtype=np.complex128)
        vec[:k] = 1.0
        vec[k] = -float(k)
        vec = (-1j / math.sqrt(2.0 * k * (k + 1.0))) * vec
        basis.append(np.diag(vec))
    dim_n = n_col * n_col - 1
    assert len(basis) == dim_n
    for a in range(dim_n):
        for b in range(dim_n):
            ip = -2.0 * np.trace(basis[a] @ basis[b])
            assert abs(ip - (1.0 if a == b else 0.0)) < 1e-13
    return basis


def _exact_q5i_fund_block_det(G, word6, t_frac):
    """Exact zero-floating-point algebraic determinant of the 16x16 fundamental +i block T_+^(+)
    over Q(sqrt(5), i) for rational t_frac. Exploits the exact even-pulse cancellation of sqrt(t)
    in O_+ = (1 / (64 t^3)) * prod_{k=0}^5 ((t+1) I_32 + (t-1) (gamma_k x sigma_{c_k})) in M_32(Q[i]).
    Returns (det_half_tuple, f2r_tuple, exact_pos_flag) where (a, b, c, d) = (a + b*sqrt(5)) + i*(c + d*sqrt(5))."""
    z0 = (Fraction(0), Fraction(0), Fraction(0), Fraction(0))
    z1 = (Fraction(1), Fraction(0), Fraction(0), Fraction(0))

    def qadd(x, y):
        return (x[0] + y[0], x[1] + y[1], x[2] + y[2], x[3] + y[3])

    def qsub(x, y):
        return (x[0] - y[0], x[1] - y[1], x[2] - y[2], x[3] - y[3])

    def qmul(x, y):
        a1, b1, c1, d1 = x
        a2, b2, c2, d2 = y
        return (
            a1 * a2 + 5 * b1 * b2 - c1 * c2 - 5 * d1 * d2,
            a1 * b2 + b1 * a2 - c1 * d2 - d1 * c2,
            a1 * c2 + 5 * b1 * d2 + c1 * a2 + 5 * d1 * b2,
            a1 * d2 + b1 * c2 + c1 * b2 + d1 * a2,
        )

    def qinv(x):
        a, b, c, d = x
        p = a * a + 5 * b * b + c * c + 5 * d * d
        q = 2 * (a * b + c * d)
        den = p * p - 5 * q * q
        assert den != 0
        ip = p / den
        iq = -q / den
        return (a * ip + 5 * b * iq, a * iq + b * ip, -(c * ip + 5 * d * iq), -(c * iq + d * ip))

    def is_strictly_pos_q5(a, b):
        if a > 0 and b >= 0:
            return 1
        if a <= 0 and b <= 0:
            return 0
        if a > 0 and b < 0:
            return int(a * a > 5 * b * b)
        return int(5 * b * b > a * a)

    t_f = Fraction(t_frac)
    re_o = [[Fraction(1 if i == j else 0) for j in range(32)] for i in range(32)]
    im_o = [[Fraction(0) for _ in range(32)] for _ in range(32)]
    tp = t_f + 1
    tm = t_f - 1
    for ax_k, col_j in enumerate(word6):
        gk = G[ax_k]
        new_re = [[Fraction(0) for _ in range(32)] for _ in range(32)]
        new_im = [[Fraction(0) for _ in range(32)] for _ in range(32)]
        for r in range(16):
            c = int(np.argmax(np.abs(gk[r])))
            gval = int(gk[r, c])
            for s in range(2):
                row = 2 * r + s
                for col_out in range(32):
                    vr = tp * re_o[row][col_out]
                    vi = tp * im_o[row][col_out]
                    if col_j == 0:
                        src = 2 * c + (1 - s)
                        vr += tm * gval * re_o[src][col_out]
                        vi += tm * gval * im_o[src][col_out]
                    elif col_j == 1:
                        src = 2 * c + (1 - s)
                        sgn = -1 if s == 0 else 1
                        vr += tm * gval * (-sgn * im_o[src][col_out])
                        vi += tm * gval * (sgn * re_o[src][col_out])
                    else:
                        src = 2 * c + s
                        sgn = 1 if s == 0 else -1
                        vr += tm * gval * sgn * re_o[src][col_out]
                        vi += tm * gval * sgn * im_o[src][col_out]
                    new_re[row][col_out] = vr
                    new_im[row][col_out] = vi
        re_o, im_o = new_re, new_im

    scale = Fraction(1, 64) / (t_f ** 3)
    u0_0 = (Fraction(0), Fraction(2, 5), Fraction(0), Fraction(-1, 5))
    u0_1 = (Fraction(0), Fraction(2, 5), Fraction(0), Fraction(1, 5))
    half = (Fraction(1, 2), Fraction(0), Fraction(0), Fraction(0))
    t32 = [[z0 for _ in range(32)] for _ in range(32)]
    for i in range(32):
        u_i = u0_0 if (i % 2 == 0) else u0_1
        for j in range(32):
            o_ij = (re_o[i][j] * scale, Fraction(0), im_o[i][j] * scale, Fraction(0))
            val = qmul(u_i, o_ij)
            if i == j:
                val = qadd(z1, val)
            t32[i][j] = qmul(half, val)

    # Exact +i eigenspace basis of J_6 = G[6] @ G[7]: v_j = (e_j - i*s_j*e_{c_j}) / sqrt(2)
    j16 = G[6] @ G[7]
    pairs = []
    for j in range(16):
        c_j = int(np.argmax(np.abs(j16[:, j])))
        if j < c_j:
            pairs.append((j, c_j, int(j16[c_j, j])))
    assert len(pairs) == 8

    t16 = [[z0 for _ in range(16)] for _ in range(16)]
    for p_idx, (j1, c1, s1_j) in enumerate(pairs):
        for b1 in range(2):
            r_out = 2 * p_idx + b1
            ra_idx = 2 * j1 + b1
            rb_idx = 2 * c1 + b1
            for q_idx, (j2, c2, s2_j) in enumerate(pairs):
                for b2 in range(2):
                    c_out = 2 * q_idx + b2
                    ca_idx = 2 * j2 + b2
                    cb_idx = 2 * c2 + b2
                    term1 = t32[ra_idx][ca_idx]
                    term2 = qmul((Fraction(0), Fraction(0), Fraction(s1_j), Fraction(0)), t32[rb_idx][ca_idx])
                    term3 = qmul((Fraction(0), Fraction(0), Fraction(-s2_j), Fraction(0)), t32[ra_idx][cb_idx])
                    term4 = qmul((Fraction(s1_j * s2_j), Fraction(0), Fraction(0), Fraction(0)), t32[rb_idx][cb_idx])
                    t16[r_out][c_out] = qmul(half, qadd(qadd(term1, term2), qadd(term3, term4)))

    # Exact Gaussian elimination over Q(sqrt(5), i)
    a_mat = [[t16[i][j] for j in range(16)] for i in range(16)]
    det_h = z1
    for k in range(16):
        piv = next((i for i in range(k, 16) if a_mat[i][k] != z0), None)
        if piv is None:
            return z0, z0, 0
        if piv != k:
            a_mat[k], a_mat[piv] = a_mat[piv], a_mat[k]
            det_h = qsub(z0, det_h)
        pv = a_mat[k][k]
        det_h = qmul(det_h, pv)
        inv_pv = qinv(pv)
        for i in range(k + 1, 16):
            if a_mat[i][k] == z0:
                continue
            fac = qmul(a_mat[i][k], inv_pv)
            for j in range(k + 1, 16):
                if a_mat[k][j] != z0:
                    a_mat[i][j] = qsub(a_mat[i][j], qmul(fac, a_mat[k][j]))

    f2r_q = qmul(det_h, det_h)
    im_zero = int(det_h[2] == 0 and det_h[3] == 0 and f2r_q[2] == 0 and f2r_q[3] == 0)
    pos_ok = int(im_zero and is_strictly_pos_q5(det_h[0], det_h[1]) and is_strictly_pos_q5(f2r_q[0], f2r_q[1]))
    return det_h, f2r_q, pos_ok


def verify_su2_to_suN_rank6_embedding(G, L, hol_5, word6, t_lo_frac, t_hi_frac):
    """
    Rigorous all-(N >= 2) algebraic & numerical verification of the SU(2) -> SU(N) rank-6
    Pfaffian sign-flip embedding:
      su(N) = 3 (+) 2_R^(+(N-2)) (+) 1^(+(N-2)^2),
      F_N(u_0, X^(2)) = F_3(u_0, X^(2)) * [F_{2_R}(u_0, X^(2))]^(N-2) * [F_1]^((N-2)^2).
    Proves F_1 = +1 and F_{2_R} = det_C(T_+) = [det_C(T_+^(+))]^2 >= 0 via generator-level
    quaternionic Kramers symmetries K_9 = (gamma_9 x eps) o conj (all r <= 8) and
    K_7 = (gamma_7 x eps) o conj (preserving +i eigenspace of J_6 = gamma_7 gamma_8 x I_2 for r <= 6),
    certifies exact zero-floating-point Q(sqrt(5), i) positivity at t in {1, 2, 3, t_lo, t_hi},
    checks the 201-point grid sample minimum min_sv(T_+) = 0.495160 on t in [1, 3] paired
    with the analytic Lipschitz derivative bound ||T_+'(t)||_2 <= (3/2) t^2 <= 13.5
    (max half-step shift <= 0.0675 << 0.495160; interval positivity is not needed for the
    endpoint sign-flip proof), checks full 16(N^2-1)x16(N^2-1) determinants for N = 2, 3, 4
    under both +V_Yuk and thermal -V_Yuk signs, and confirms persistence under an
    off-block-diagonal rank-6 perturbation in su(3)^6.
    """
    phi = math.acos(3.0 / 5.0)
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sy = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    t_fund = [-0.5j * s_m for s_m in (sx, sy, sz)]
    u0_fund = expm(phi * t_fund[2])
    eps_quat = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=np.complex128)

    j6_16 = (G[6] @ G[7]).astype(np.float64)
    ev_j6, ec_j6 = np.linalg.eigh(1j * j6_16)
    p_plus_16 = ec_j6[:, ev_j6 > 0.0]
    assert p_plus_16.shape == (16, 8)
    p_plus_fund = np.kron(p_plus_16, np.eye(2, dtype=np.complex128))

    # Quaternionic Kramers operators K_9 (r <= 8) and K_7 (r <= 6, preserving +i of J_6)
    k_op_9 = np.kron(G[8].astype(np.float64), eps_quat)
    k_op_7 = np.kron(G[6].astype(np.float64), eps_quat)
    assert float(np.max(np.abs(k_op_9 @ k_op_9 + np.eye(32)))) < 1e-14
    assert float(np.max(np.abs(k_op_7 @ k_op_7 + np.eye(32)))) < 1e-14
    k7_sub = p_plus_fund.conj().T @ k_op_7 @ p_plus_fund.conj()
    assert float(np.max(np.abs(k7_sub @ k7_sub.conj().T - np.eye(16)))) < 1e-14
    assert float(np.max(np.abs(k7_sub @ k7_sub.conj() + np.eye(16)))) < 1e-14

    # Exact generator-level Kramers commutation across ALL r <= 8 (K_9) and r <= 6 (K_7) generators + holonomy
    u0_32 = np.kron(np.eye(16, dtype=np.complex128), u0_fund)
    max_gen_kramers_err = max(
        float(np.max(np.abs(k_op_9 @ u0_32.conj() - u0_32 @ k_op_9))),
        float(np.max(np.abs(k_op_7 @ u0_32.conj() - u0_32 @ k_op_7))),
    )
    for ax_g in range(8):
        for col_g in range(3):
            gen_g = 1j * np.kron(G[ax_g].astype(np.float64), t_fund[col_g])
            max_gen_kramers_err = max(max_gen_kramers_err, float(np.max(np.abs(k_op_9 @ gen_g.conj() - gen_g @ k_op_9))))
            if ax_g < 6:
                max_gen_kramers_err = max(max_gen_kramers_err, float(np.max(np.abs(k_op_7 @ gen_g.conj() - gen_g @ k_op_7))))
    assert max_gen_kramers_err < 1e-14
    # Negative controls: axis 9 breaks K_9; axis 7 breaks K_7
    gen_ax8 = 1j * np.kron(G[8].astype(np.float64), t_fund[0])
    gen_ax6 = 1j * np.kron(G[6].astype(np.float64), t_fund[0])
    assert float(np.max(np.abs(k_op_9 @ gen_ax8.conj() - gen_ax8 @ k_op_9))) > 0.5
    assert float(np.max(np.abs(k_op_7 @ gen_ax6.conj() - gen_ax6 @ k_op_7))) > 0.5

    def eval_fund_block(t_val, thermal_sign=1.0):
        r_v = math.log(t_val)
        o_f = np.eye(32, dtype=np.complex128)
        for ax_k, col_j in enumerate(word6):
            o_f = expm(1j * thermal_sign * r_v * np.kron(G[ax_k].astype(np.float64), t_fund[col_j])) @ o_f
        t_mat = 0.5 * (np.eye(32, dtype=np.complex128) + u0_32 @ o_f)
        t_half = p_plus_fund.conj().T @ t_mat @ p_plus_fund
        return t_mat, t_half

    # Check exact free value F_{2_R}(t=1) = cos^32(phi/4) = ((sqrt(5)+2)/(2*sqrt(5)))^16
    t_free, th_free = eval_fund_block(1.0)
    f2r_free_exact = ((math.sqrt(5.0) + 2.0) / (2.0 * math.sqrt(5.0))) ** 16
    f2r_free_num = float(np.real(np.linalg.det(t_free)))
    assert abs(f2r_free_num - f2r_free_exact) < 1e-13

    # Exact zero-floating-point Q(sqrt(5), i) algebraic certification at t in {1, 2, 3, t_lo, t_hi}
    exact_q5_rows = []
    max_q5_vs_f64_err = 0.0
    for lbl_q, tf_q in [
        ("t=1", Fraction(1)),
        ("t=2", Fraction(2)),
        ("t_lo", t_lo_frac),
        ("t_hi", t_hi_frac),
        ("t=3", Fraction(3)),
    ]:
        dh_q, f2r_q, pos_ok = _exact_q5i_fund_block_det(G, word6, tf_q)
        assert pos_ok == 1
        dh_val = float(dh_q[0]) + float(dh_q[1]) * math.sqrt(5.0)
        f2r_val = float(f2r_q[0]) + float(f2r_q[1]) * math.sqrt(5.0)
        tm_chk, _ = eval_fund_block(float(tf_q))
        f2r_f64 = float(np.real(np.linalg.det(tm_chk)))
        rel_q_err = abs(f2r_val - f2r_f64) / abs(f2r_val)
        max_q5_vs_f64_err = max(max_q5_vs_f64_err, rel_q_err)
        assert rel_q_err < 1e-12
        exact_q5_rows.append((lbl_q, float(tf_q), dh_val, f2r_val, rel_q_err))

    # 201-point grid sample minimum audit on t in [1.0, 3.0] paired with analytic Lipschitz bound:
    # Each factor U_k(t) = exp(ln(t) A_k) with Hermitian A_k = i (gamma_k x t_fund[c_k]) has eigenvalues +-1/2,
    # so ||U_k(t)||_2 = t^(1/2) and ||U_k'(t)||_2 = ||(1/t) A_k U_k(t)||_2 <= (1/2) t^(-1/2).
    # Product rule over 6 factors + unitary u0_32 and prefactor 1/2 yields ||T_+'(t)||_2 <= (3/2) t^2 <= 13.5 on [1, 3].
    # Half-step dt/2 = 0.005 => max singular-value shift <= 13.5 * 0.005 = 0.0675 << 0.495160!
    min_sv_2r = 1e9
    min_det_half_2r = 1e9
    max_kramers_err = max_gen_kramers_err
    max_deriv_ratio = 0.0
    max_deriv_norm = 0.0
    a_gens_6 = [1j * np.kron(G[ax_k].astype(np.float64), t_fund[col_j]) for ax_k, col_j in enumerate(word6)]
    t_grid_201 = np.linspace(1.0, 3.0, 201)
    dt_half = 0.5 * float(t_grid_201[1] - t_grid_201[0])
    for tv in t_grid_201:
        t_fl = float(tv)
        tm, th = eval_fund_block(t_fl)
        min_sv_2r = min(min_sv_2r, float(np.linalg.svd(tm, compute_uv=False)[-1]))
        dh = np.linalg.det(th)
        assert abs(dh.imag) < 1e-12 * max(1.0, abs(dh.real))
        min_det_half_2r = min(min_det_half_2r, float(dh.real))
        # Exact operator-norm check of analytic derivative T_+'(t) against (3/2) t^2
        r_v = math.log(t_fl)
        u_facs = [expm(r_v * ag) for ag in a_gens_6]
        o_prime = np.zeros((32, 32), dtype=np.complex128)
        for idx_d in range(6):
            term_d = np.eye(32, dtype=np.complex128)
            for idx_m in range(6):
                fac_m = (a_gens_6[idx_m] @ u_facs[idx_m]) / t_fl if idx_m == idx_d else u_facs[idx_m]
                term_d = fac_m @ term_d
            o_prime = o_prime + term_d
        tp_norm = float(np.linalg.svd(0.5 * u0_32 @ o_prime, compute_uv=False)[0])
        lip_ub_t = 1.5 * (t_fl ** 2)
        assert tp_norm <= lip_ub_t + 1e-12
        max_deriv_norm = max(max_deriv_norm, tp_norm)
        max_deriv_ratio = max(max_deriv_ratio, tp_norm / lip_ub_t)
        if abs(t_fl - 2.0) < 1e-12 or abs(t_fl - 3.0) < 1e-12:
            max_kramers_err = max(
                max_kramers_err,
                float(np.max(np.abs(k_op_9 @ tm.conj() - tm @ k_op_9))),
                float(np.max(np.abs(k7_sub @ th.conj() - th @ k7_sub))),
            )
    lip_ub_max = 1.5 * (3.0 ** 2)
    max_halfstep_shift = lip_ub_max * dt_half
    cert_cont_sv_lb = min_sv_2r - max_halfstep_shift
    assert abs(min_sv_2r - 0.495160) < 1e-5
    assert abs(lip_ub_max - 13.5) < 1e-12
    assert abs(max_halfstep_shift - 0.0675) < 1e-12
    assert cert_cont_sv_lb > 0.42
    assert min_det_half_2r > 0.64
    assert max_kramers_err < 1e-13

    # Precompute F_3 and F_{2_R} at the 4 witness points t in {2.0, 2.71240, 2.71265, 3.0}
    t_witnesses = [2.0, 2.71240, 2.71265, 3.0]
    p_plus_3 = np.kron(p_plus_16, np.eye(3, dtype=np.complex128))
    f_adj3_map = {}
    f2r_map = {}
    for tv in t_witnesses:
        r_v = math.log(tv)
        o_3 = np.eye(48, dtype=np.complex128)
        for ax_k, col_j in enumerate(word6):
            o_3 = expm(1j * r_v * np.kron(G[ax_k].astype(np.float64), L[col_j].astype(np.float64))) @ o_3
        m_3 = 0.5 * (np.eye(48, dtype=np.complex128) + (hol_5 / 5.0) @ o_3)
        f_adj3_val = np.linalg.det(p_plus_3.conj().T @ m_3 @ p_plus_3)
        assert abs(f_adj3_val.imag) < 1e-9 * max(1.0, abs(f_adj3_val.real))
        f_adj3_map[tv] = float(f_adj3_val.real)

        tm_p, th_p = eval_fund_block(tv, thermal_sign=+1.0)
        tm_m, _ = eval_fund_block(tv, thermal_sign=-1.0)
        f2r_p = np.linalg.det(tm_p)
        f2r_m = np.linalg.det(tm_m)
        dh_p = np.linalg.det(th_p)
        assert abs(f2r_p.imag) < 1e-12 * abs(f2r_p.real)
        assert abs(f2r_p - f2r_m) < 1e-12 * abs(f2r_p)
        assert abs(f2r_p.real - (dh_p.real ** 2)) < 1e-11 * abs(f2r_p.real)
        f2r_map[tv] = float(f2r_p.real)

    # Full 16(N^2-1) x 16(N^2-1) direct SU(N) verification for N = 2, 3, 4 (both +V_Yuk and thermal -V_Yuk!)
    sun_rows = []
    max_thermal_diff = 0.0
    off_slice_su3 = {}
    for n_col in (2, 3, 4):
        dim_n = n_col * n_col - 1
        bas = _build_suN_orthonormal_basis(n_col)
        l_adj_all = []
        for a_col in range(dim_n if n_col == 3 else 3):
            mat_ad = np.zeros((dim_n, dim_n), dtype=np.float64)
            for b_col in range(dim_n):
                comm = bas[a_col] @ bas[b_col] - bas[b_col] @ bas[a_col]
                for c_col in range(dim_n):
                    val = -2.0 * np.trace(bas[c_col] @ comm)
                    assert abs(val.imag) < 1e-13
                    mat_ad[c_col, b_col] = float(val.real)
            assert float(np.max(np.abs(mat_ad + mat_ad.T))) < 1e-13
            if a_col < 3:
                assert float(np.max(np.abs(mat_ad[:3, :3] - L[a_col]))) < 1e-13
            l_adj_all.append(mat_ad)
        l_adj_n = l_adj_all[:3]

        u_emb = np.eye(n_col, dtype=np.complex128)
        u_emb[:2, :2] = u0_fund
        r_adj_n = np.zeros((dim_n, dim_n), dtype=np.float64)
        for b_col in range(dim_n):
            img = u_emb @ bas[b_col] @ u_emb.conj().T
            for c_col in range(dim_n):
                val = -2.0 * np.trace(bas[c_col] @ img)
                assert abs(val.imag) < 1e-13
                r_adj_n[c_col, b_col] = float(val.real)
        assert float(np.max(np.abs(r_adj_n - expm(phi * l_adj_n[2])))) < 1e-13

        p_plus_n = np.kron(p_plus_16, np.eye(dim_n, dtype=np.complex128))
        i_tot = np.eye(16 * dim_n, dtype=np.complex128)
        r_tot = np.kron(np.eye(16, dtype=np.complex128), r_adj_n)
        for tv in t_witnesses:
            r_v = math.log(tv)
            o_n = i_tot.copy()
            for ax_k, col_j in enumerate(word6):
                o_n = expm(1j * r_v * np.kron(G[ax_k].astype(np.float64), l_adj_n[col_j])) @ o_n
            m_tot = 0.5 * (i_tot + r_tot @ o_n)
            f_n = np.linalg.det(p_plus_n.conj().T @ m_tot @ p_plus_n)
            det_full = np.linalg.det(m_tot)
            # Also verify thermal -V_Yuk sign gives identical real F_N at bracket endpoints
            if tv in (2.71240, 2.71265):
                o_th = i_tot.copy()
                for ax_k, col_j in enumerate(word6):
                    o_th = expm(-1j * r_v * np.kron(G[ax_k].astype(np.float64), l_adj_n[col_j])) @ o_th
                m_th = 0.5 * (i_tot + r_tot @ o_th)
                f_th = np.linalg.det(p_plus_n.conj().T @ m_th @ p_plus_n)
                max_thermal_diff = max(max_thermal_diff, abs(f_th - f_n) / abs(f_n))
            prod_pred = f_adj3_map[tv] * (f2r_map[tv] ** (n_col - 2))
            rel_fact_err = abs(f_n.real - prod_pred) / abs(prod_pred)
            rel_sq_err = abs((f_n ** 2) - det_full) / abs(det_full)
            rel_im = abs(f_n.imag) / abs(f_n.real)
            assert rel_im < 1e-9
            assert rel_fact_err < 1e-9
            assert rel_sq_err < 1e-9
            if tv <= 2.71241:
                assert f_n.real > 0.0
            else:
                assert f_n.real < 0.0
            sun_rows.append((n_col, 16 * dim_n, tv, float(f_n.real), f2r_map[tv], rel_fact_err, rel_sq_err))

        # Off-block-diagonal perturbation in su(3)^6 (eps_off = 0.05) confirming open-neighborhood persistence
        if n_col == 3:
            for tv in (2.71240, 2.71265):
                r_v = math.log(tv)
                o_off = i_tot.copy()
                for ax_k, col_j in enumerate(word6):
                    gen_off = l_adj_all[col_j] + 0.05 * l_adj_all[3 + (ax_k % 5)]
                    o_off = expm(1j * r_v * np.kron(G[ax_k].astype(np.float64), gen_off)) @ o_off
                m_off = 0.5 * (i_tot + r_tot @ o_off)
                f_off = np.linalg.det(p_plus_n.conj().T @ m_off @ p_plus_n)
                det_off = np.linalg.det(m_off)
                assert abs(f_off.imag) < 1e-9 * abs(f_off.real)
                assert abs((f_off ** 2) - det_off) / abs(det_off) < 1e-9
                off_slice_su3[tv] = float(f_off.real)
            assert off_slice_su3[2.71240] > 0.0 and off_slice_su3[2.71265] < 0.0

    assert max_thermal_diff < 1e-9
    return {
        "f2r_free_exact": f2r_free_exact,
        "f2r_free_num": f2r_free_num,
        "min_sv_2r_path": min_sv_2r,
        "min_det_half_2r_path": min_det_half_2r,
        "lip_deriv_ub_max": lip_ub_max,
        "max_deriv_norm": max_deriv_norm,
        "max_deriv_ratio": max_deriv_ratio,
        "max_halfstep_shift": max_halfstep_shift,
        "cert_cont_sv_lb": cert_cont_sv_lb,
        "max_kramers_err": max_kramers_err,
        "max_q5_vs_f64_err": max_q5_vs_f64_err,
        "exact_q5_rows": exact_q5_rows,
        "max_thermal_diff": max_thermal_diff,
        "off_slice_su3": off_slice_su3,
        "f2r_map": f2r_map,
        "sun_rows": sun_rows,
    }


def verify_all_n_rank9_q5_grassmann_and_poly(G, L, word9):
    """
    Exact zero-floating-point algebraic Q(sqrt(5)) verification of the all-(N >= 2)
    rank-9 complex-phase coefficient along word9 = (1, 2, 3)^3 (cos(theta)=3/5,
    sin(theta)=4/5, gamma^1...gamma^9 = -I_16, positive-Yukawa convention):
      B = D * [prod_{j=9}^1 (1 + e_j L_{c_j}) - 1],
      A = -8 * sum_{k=1}^9 ((-1)^(k+1) / k) * [e_9 ... e_1] tr_R(B^k),
    evaluated in exact Grassmann algebra over Q(sqrt(5)) (pure Fraction pairs (p, q)
    representing p + q*sqrt(5)) on BOTH:
      - Adjoint triplet 3 (D = 1/2 I + 1/4 L_3): confirms k=1..9 terms
        (-4, 13/2, 26, -1171/32, 121/8, -25/16, 0, 0, 0) summing to +175/32;
      - Real doublet 2_R (left quaternion E_j, L_j = E_j/2, D = (1/2)[I + (sqrt(5)-2) E_3]):
        proves exact 70 - (501/16)*sqrt(5) (~ -0.01687854546...),
    giving [y^9] Im ln F_N = 175/32 + (N - 2)*(70 - (501/16)*sqrt(5)) != 0 for ALL finite N >= 2
    (rational nonzero at N=2, irrational nonzero for all integers N >= 3; sign-flipped under thermal -V_Yuk).
    Independently cross-checks the doublet coefficient via direct degree-9 truncated matrix-polynomial
    multiplication of the 32x32 complex doublet exponential product (including all repeated-axis terms!).
    """
    z0_q5 = (Fraction(0), Fraction(0))

    def q5_add(x, y):
        return (x[0] + y[0], x[1] + y[1])

    def q5_mul(x, y):
        return (x[0] * y[0] + 5 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])

    def mat_q5_mul(a_m, b_m):
        d = len(a_m)
        out = [[z0_q5 for _ in range(d)] for _ in range(d)]
        for i in range(d):
            for r in range(d):
                air = a_m[i][r]
                if air == z0_q5:
                    continue
                for j in range(d):
                    brj = b_m[r][j]
                    if brj != z0_q5:
                        out[i][j] = q5_add(out[i][j], q5_mul(air, brj))
        return out

    def mat_q5_add(a_m, b_m):
        d = len(a_m)
        return [[q5_add(a_m[i][j], b_m[i][j]) for j in range(d)] for i in range(d)]

    def mat_q5_sub(a_m, b_m):
        d = len(a_m)
        return [[(a_m[i][j][0] - b_m[i][j][0], a_m[i][j][1] - b_m[i][j][1]) for j in range(d)] for i in range(d)]

    def gsign(ma, mb):
        # Canonical decreasing order e_9 ... e_1: count inversions (a in ma, b in mb) with a < b
        inv = 0
        rem = mb
        while rem:
            lsb = rem & -rem
            inv += (ma & (lsb - 1)).bit_count()
            rem ^= lsb
        return -1 if (inv & 1) else 1

    def eval_grassmann_q5(L_q5, D_q5, word_seq):
        """Exact Grassmann algebra over Q(sqrt(5)) taking and returning pure (Fraction, Fraction) pairs."""
        d = len(D_q5)
        full_mask = (1 << 9) - 1
        # Exact common denominator extraction (pure Fraction -> exact Z[sqrt(5)] isomorphism, zero float)
        l_den = 1
        for mat_l in L_q5:
            for row in mat_l:
                for p_v, q_v in row:
                    assert q_v == 0
                    l_den = math.lcm(l_den, p_v.denominator)
        d_den = 1
        for row in D_q5:
            for p_v, q_v in row:
                d_den = math.lcm(d_den, p_v.denominator, q_v.denominator)

        l_int = [
            [[int(mat_l[i][j][0] * l_den) for j in range(d)] for i in range(d)]
            for mat_l in L_q5
        ]
        d_int = [
            [(int(D_q5[i][j][0] * d_den), int(D_q5[i][j][1] * d_den)) for j in range(d)]
            for i in range(d)
        ]

        # Build P_scaled[m] = l_den^|m| * [e_m] prod_{j=9}^1 (1 + e_j L_{c_j})
        p_scaled = {0: [[1 if i == j else 0 for j in range(d)] for i in range(d)]}
        for j in range(9):
            bit = 1 << j
            lj = l_int[word_seq[j]]
            new_p = dict(p_scaled)
            for mask, mat_m in p_scaled.items():
                prod = [
                    [sum(lj[i][r] * mat_m[r][c] for r in range(d)) for c in range(d)]
                    for i in range(d)
                ]
                new_p[mask | bit] = prod
            p_scaled = new_p

        # Build B_scaled[m] = d_den * l_den^|m| * B[m] in Z[sqrt(5)] (flat d*d arrays of ints)
        b_p = {}
        b_q = {}
        for mask, mat_m in p_scaled.items():
            if mask == 0:
                continue
            mp_arr = [0] * (d * d)
            mq_arr = [0] * (d * d)
            for i in range(d):
                for c in range(d):
                    sp_v = 0
                    sq_v = 0
                    for r in range(d):
                        mr = mat_m[r][c]
                        if mr:
                            dp, dq = d_int[i][r]
                            sp_v += dp * mr
                            sq_v += dq * mr
                    mp_arr[i * d + c] = sp_v
                    mq_arr[i * d + c] = sq_v
            b_p[mask] = mp_arr
            b_q[mask] = mq_arr

        cur_p = dict(b_p)
        cur_q = dict(b_q)
        terms = []
        for k in range(1, 10):
            tr_p = sum(cur_p[full_mask][i * d + i] for i in range(d)) if full_mask in cur_p else 0
            tr_q = sum(cur_q[full_mask][i * d + i] for i in range(d)) if full_mask in cur_q else 0
            # Exact division by (d_den^k * l_den^9) restores exact (Fraction, Fraction) in Q(sqrt(5))
            scale = Fraction(-8 * ((-1) ** (k + 1)), k * (d_den ** k) * (l_den ** 9))
            terms.append((scale * tr_p, scale * tr_q))
            if k == 9:
                break
            nxt_p = {}
            nxt_q = {}
            if k == 8:
                rp = [0] * (d * d)
                rq = [0] * (d * d)
                for ma, ap in cur_p.items():
                    mb = full_mask ^ ma
                    if mb == 0 or mb not in b_p:
                        continue
                    aq = cur_q[ma]
                    bp = b_p[mb]
                    bq = b_q[mb]
                    sgn = gsign(ma, mb)
                    for i in range(d):
                        id_off = i * d
                        for c in range(d):
                            sp_v = 0
                            sq_v = 0
                            for r in range(d):
                                a_p = ap[id_off + r]
                                a_q = aq[id_off + r]
                                b_pv = bp[r * d + c]
                                b_qv = bq[r * d + c]
                                sp_v += a_p * b_pv + 5 * a_q * b_qv
                                sq_v += a_p * b_qv + a_q * b_pv
                            rp[id_off + c] += sgn * sp_v
                            rq[id_off + c] += sgn * sq_v
                nxt_p[full_mask] = rp
                nxt_q[full_mask] = rq
            else:
                for ma, ap in cur_p.items():
                    if ma == full_mask:
                        continue
                    aq = cur_q[ma]
                    comp = full_mask ^ ma
                    mb = comp
                    while mb:
                        bp = b_p[mb]
                        bq = b_q[mb]
                        mc = ma | mb
                        sgn = gsign(ma, mb)
                        if mc not in nxt_p:
                            nxt_p[mc] = [0] * (d * d)
                            nxt_q[mc] = [0] * (d * d)
                        rp = nxt_p[mc]
                        rq = nxt_q[mc]
                        for i in range(d):
                            id_off = i * d
                            for c in range(d):
                                sp_v = 0
                                sq_v = 0
                                for r in range(d):
                                    a_p = ap[id_off + r]
                                    a_q = aq[id_off + r]
                                    b_pv = bp[r * d + c]
                                    b_qv = bq[r * d + c]
                                    sp_v += a_p * b_pv + 5 * a_q * b_qv
                                    sq_v += a_p * b_qv + a_q * b_pv
                                rp[id_off + c] += sgn * sp_v
                                rq[id_off + c] += sgn * sq_v
                        mb = (mb - 1) & comp
            cur_p, cur_q = nxt_p, nxt_q

        tot_p = sum((t_v[0] for t_v in terms), Fraction(0))
        tot_q = sum((t_v[1] for t_v in terms), Fraction(0))
        return terms, (tot_p, tot_q)

    # 1. Adjoint triplet 3 over Q(sqrt(5)): D = (1/2) I_3 + (1/4) L_3
    eye3_q5 = [[(Fraction(1 if i == j else 0), Fraction(0)) for j in range(3)] for i in range(3)]
    l3_q5 = [
        [[(Fraction(int(l_mat[i, j])), Fraction(0)) for j in range(3)] for i in range(3)]
        for l_mat in L
    ]
    r3_mat = (5 * np.eye(3, dtype=np.int64) + 4 * L[2] + 2 * (L[2] @ L[2]))
    r3_q5 = [[(Fraction(int(r3_mat[i, j]), 5), Fraction(0)) for j in range(3)] for i in range(3)]
    d3_q5 = [
        [(Fraction(1 if i == j else 0, 2) + Fraction(int(L[2][i, j]), 4), Fraction(0)) for j in range(3)]
        for i in range(3)
    ]
    # Verify exact D_3 (I + R_3) = R_3 and [L_1, L_2] = L_3 in Q(sqrt(5))
    assert mat_q5_mul(d3_q5, mat_q5_add(eye3_q5, r3_q5)) == r3_q5
    assert mat_q5_sub(mat_q5_mul(l3_q5[0], l3_q5[1]), mat_q5_mul(l3_q5[1], l3_q5[0])) == l3_q5[2]

    trip_terms, trip_tot = eval_grassmann_q5(l3_q5, d3_q5, word9)
    expected_trip_terms = [
        (Fraction(-4), Fraction(0)),
        (Fraction(13, 2), Fraction(0)),
        (Fraction(26), Fraction(0)),
        (Fraction(-1171, 32), Fraction(0)),
        (Fraction(121, 8), Fraction(0)),
        (Fraction(-25, 16), Fraction(0)),
        (Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(0)),
        (Fraction(0), Fraction(0)),
    ]
    assert trip_terms == expected_trip_terms
    assert trip_tot == (Fraction(175, 32), Fraction(0))

    # 2. Real doublet 2_R over Q(sqrt(5)): left quaternion multiplication E_1, E_2, E_3, L_j = E_j / 2,
    #    R = (2/sqrt(5)) I_4 + (1/sqrt(5)) E_3, D = (1/2)[I_4 + (sqrt(5) - 2) E_3]
    e1_q = [[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]]
    e2_q = [[0, 0, -1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, -1, 0, 0]]
    e3_q = [[0, 0, 0, -1], [0, 0, -1, 0], [0, 1, 0, 0], [1, 0, 0, 0]]
    eye4_q5 = [[(Fraction(1 if i == j else 0), Fraction(0)) for j in range(4)] for i in range(4)]
    neg_eye4_q5 = [[(Fraction(-1 if i == j else 0), Fraction(0)) for j in range(4)] for i in range(4)]
    e_q5 = [
        [[(Fraction(e_m[i][j]), Fraction(0)) for j in range(4)] for i in range(4)]
        for e_m in (e1_q, e2_q, e3_q)
    ]
    l2_q5 = [
        [[(Fraction(e_m[i][j], 2), Fraction(0)) for j in range(4)] for i in range(4)]
        for e_m in (e1_q, e2_q, e3_q)
    ]
    # Verify exact quaternion relations E_j^2 = -I_4, E_1 E_2 = E_3, and su(2) [L_1, L_2] = L_3
    for ej_m in e_q5:
        assert mat_q5_mul(ej_m, ej_m) == neg_eye4_q5
    assert mat_q5_mul(e_q5[0], e_q5[1]) == e_q5[2]
    assert mat_q5_sub(mat_q5_mul(l2_q5[0], l2_q5[1]), mat_q5_mul(l2_q5[1], l2_q5[0])) == l2_q5[2]

    r2_q5 = [
        [(Fraction(0), Fraction(2 if i == j else 0, 5) + Fraction(e3_q[i][j], 5)) for j in range(4)]
        for i in range(4)
    ]
    d2_q5 = [
        [(Fraction(1 if i == j else 0, 2) - Fraction(e3_q[i][j]), Fraction(e3_q[i][j], 2)) for j in range(4)]
        for i in range(4)
    ]
    # Verify exact D_{2_R} (I + R_{2_R}) = R_{2_R} in Q(sqrt(5))
    assert mat_q5_mul(d2_q5, mat_q5_add(eye4_q5, r2_q5)) == r2_q5

    doub_terms, doub_tot = eval_grassmann_q5(l2_q5, d2_q5, word9)
    assert doub_tot == (Fraction(70), Fraction(-501, 16))
    doub_float = float(doub_tot[0]) + float(doub_tot[1]) * math.sqrt(5.0)
    assert abs(doub_float - (-0.01687854546216272)) < 1e-14

    # 3. All-(N >= 2) algebraic non-vanishing proof over Q(sqrt(5)):
    #    c_9(N) = 175/32 + (N - 2) * (70 - (501/16)*sqrt(5)) = p_N + q_N * sqrt(5)
    #    - N = 2: p_2 = 175/32 != 0, q_2 = 0 (strictly nonzero rational).
    #    - All integer N >= 3: q_N = -(501/16)*(N - 2) != 0; since sqrt(5) is irrational
    #      (5 is not a square in Z), p_N + q_N*sqrt(5) == 0 is impossible for ANY integer N >= 3!
    #    - Thermal (-V_Yuk) flips y -> -y => y^9 -> -y^9, multiplying c_9(N) by -1.
    sqrt5_irrational = bool(math.isqrt(5) ** 2 != 5)
    assert sqrt5_irrational
    assert trip_tot[0] != 0 and trip_tot[1] == 0
    assert doub_tot[1] != 0
    sample_n_rows = []
    for n_val in (2, 3, 4, 326, 327):
        p_n = trip_tot[0] + (n_val - 2) * doub_tot[0]
        q_n = trip_tot[1] + (n_val - 2) * doub_tot[1]
        val_pos = float(p_n) + float(q_n) * math.sqrt(5.0)
        val_th = -val_pos
        if n_val == 2:
            assert p_n == Fraction(175, 32) and q_n == 0
        else:
            assert q_n != 0 and abs(val_pos) > 1e-5
        sample_n_rows.append((n_val, p_n, q_n, val_pos, val_th))

    # 4. Independent cross-check of the doublet coefficient via direct degree-9 truncated
    #    matrix-polynomial multiplication of the 32x32 complex doublet exponential product
    #    O_+(y) = prod_{j=9}^1 exp(i y gamma_j x t_fund[c_j]) (explicitly retaining ALL
    #    repeated-axis powers y^2..y^9 in each exponential!).
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sy = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    t_fund = [-0.5j * s_m for s_m in (sx, sy, sz)]
    u0_fund = (2.0 / math.sqrt(5.0)) * np.eye(2, dtype=np.complex128) - (1.0j / math.sqrt(5.0)) * sz
    u0_32 = np.kron(np.eye(16, dtype=np.complex128), u0_fund)
    i32 = np.eye(32, dtype=np.complex128)
    d32 = np.linalg.solve(i32 + u0_32, u0_32)

    def poly_mul_32(p_seq, q_seq, max_deg=9):
        out = [np.zeros((32, 32), dtype=np.complex128) for _ in range(max_deg + 1)]
        for i_d in range(max_deg + 1):
            for j_d in range(max_deg + 1 - i_d):
                out[i_d + j_d] = out[i_d + j_d] + (p_seq[i_d] @ q_seq[j_d])
        return out

    def _eval_doublet_poly32(yuk_sign):
        o_poly = [i32.copy()] + [np.zeros((32, 32), dtype=np.complex128) for _ in range(9)]
        for j_idx in range(9):
            a_j = (1j * yuk_sign) * np.kron(G[j_idx].astype(np.float64), t_fund[word9[j_idx]])
            exp_j = [i32.copy()]
            cur_pow = i32.copy()
            fact_v = 1.0
            for deg_v in range(1, 10):
                cur_pow = cur_pow @ a_j
                fact_v *= float(deg_v)
                exp_j.append(cur_pow / fact_v)
            o_poly = poly_mul_32(exp_j, o_poly, 9)

        b_poly = [np.zeros((32, 32), dtype=np.complex128)] + [d32 @ o_poly[d_v] for d_v in range(1, 10)]
        bk_poly = list(b_poly)
        tr_log9 = 0.0j
        for k_ord in range(1, 10):
            tr_log9 += (((-1) ** (k_ord + 1)) / float(k_ord)) * complex(np.trace(bk_poly[9]))
            if k_ord < 9:
                bk_poly = poly_mul_32(bk_poly, b_poly, 9)
        return float(tr_log9.imag), float(tr_log9.real)

    poly_doub_im, poly_doub_re = _eval_doublet_poly32(1.0)
    poly_doub_th_im, poly_doub_th_re = _eval_doublet_poly32(-1.0)
    poly_doub_err = abs(poly_doub_im - doub_float)
    poly_doub_th_err = abs(poly_doub_th_im - (-doub_float))
    poly_doub_flip_err = abs(poly_doub_im + poly_doub_th_im)
    assert abs(poly_doub_re) < 1e-12
    assert abs(poly_doub_th_re) < 1e-12
    assert poly_doub_err < 1e-12
    assert poly_doub_th_err < 1e-12
    assert poly_doub_flip_err < 1e-12

    return {
        "triplet_terms": trip_terms,
        "triplet_total": trip_tot,
        "doublet_terms": doub_terms,
        "doublet_total": doub_tot,
        "doublet_float": doub_float,
        "poly32_doublet_imag": poly_doub_im,
        "poly32_doublet_real": poly_doub_re,
        "poly32_doublet_err": poly_doub_err,
        "poly32_doublet_thermal_imag": poly_doub_th_im,
        "poly32_doublet_thermal_real": poly_doub_th_re,
        "poly32_doublet_thermal_err": poly_doub_th_err,
        "poly32_doublet_signflip_err": poly_doub_flip_err,
        "sample_n_rows": sample_n_rows,
    }


def main():
    G = build_clifford9()
    L = build_su2_adj()
    I48 = np.eye(48, dtype=np.int64)
    Kmat = [[np.kron(g, l) for l in L] for g in G]
    hol_5 = np.kron(
        np.eye(16, dtype=np.int64),
        5 * np.eye(3, dtype=np.int64) + 4 * L[2] + 2 * (L[2] @ L[2]),
    )

    print("=== 16F BFSS PFAFFIAN GRAM-RANK BOUNDARIES & PHASE SERIES ===")
    verify_algebraic_rank_symmetries(G, L, Kmat, hol_5)
    print("[PASS] Algebraic symmetries verified: r<=5 Kramers (C^2=-1 => F>=0), r<=8 SO(9) reflection (F real).")

    word9 = [0, 1, 2] * 3
    word6 = [1, 2, 1, 0, 0, 2]
    pulses6 = [Kmat[k][j] for k, j in enumerate(word6)]
    pulses9 = [Kmat[k][j] for k, j in enumerate(word9)]

    cases = [
        ("free_r0", word9, 0, 2),
        ("rank5", word9, 5, 2),
        ("rank6_pos", word6, 6, 2),
        ("rank6_neg", word6, 6, 3),
        ("rank8_real", word9, 8, 2),
        ("rank9_cplx", word9, 9, 2),
    ]
    print("\n--- Exact 48x48 Gaussian-Integer Bareiss Verification ---")
    exact_res = {}
    for name, w_seq, r_dim, t_val in cases:
        ps = [Kmat[k][j] for k, j in enumerate(w_seq[:r_dim])]
        re_q, im_q, signed_q = exact_pulse_pfaffian(ps, t_val, hol_5, G, I48)
        f2_v00 = complex(float(re_q), float(im_q))
        num_v00 = numeric_pulse_det(w_seq[:r_dim], [math.log(t_val)] * r_dim, Kmat, hol_5, I48, p11_convention=False)
        num_p11 = numeric_pulse_det(w_seq[:r_dim], [math.log(t_val)] * r_dim, Kmat, hol_5, I48, p11_convention=True)
        rel_v00 = abs(num_v00 - f2_v00) / abs(num_v00)
        rel_p11 = abs(num_p11 - f2_v00.conjugate()) / abs(num_p11)
        assert rel_v00 < 1e-11 and rel_p11 < 1e-11
        exact_res[name] = (re_q, im_q, signed_q)
        s_str = f"{float(signed_q):+.6f}" if signed_q is not None else "N/A(r>6)"
        print(
            f"  {name:10s} (r={r_dim}, t={t_val}): signed_F={s_str:>13s} | "
            f"F^2_P11=({f2_v00.real:+.6e}, {-f2_v00.imag:+.6e}i) | rel_err={max(rel_v00, rel_p11):.2e}"
        )

    assert exact_res["rank5"][2] > 0
    assert exact_res["rank6_pos"][2] > 0 and exact_res["rank6_neg"][2] < 0
    assert exact_res["rank8_real"][1] == 0
    assert exact_res["rank9_cplx"][1] != 0

    # Exact 12-step rational bisection for r=6 zero crossing
    lo, hi = Fraction(2), Fraction(3)
    for _ in range(12):
        mid = (lo + hi) / 2
        _, _, s_mid = exact_pulse_pfaffian(pulses6, mid, hol_5, G, I48)
        if s_mid > 0:
            lo = mid
        else:
            hi = mid
    _, _, s_lo = exact_pulse_pfaffian(pulses6, lo, hol_5, G, I48)
    _, _, s_hi = exact_pulse_pfaffian(pulses6, hi, hol_5, G, I48)
    assert s_lo > 0 and s_hi < 0
    print(
        f"[PASS] r=6 exact sign-change node bracket: t in [{float(lo):.11f}, {float(hi):.11f}] "
        f"(F_lo={float(s_lo):+.4f}, F_hi={float(s_hi):+.4f})"
    )

    # All-(N >= 2) SU(2) -> SU(N) rank-6 Pfaffian sign-flip embedding proof & direct N=2,3,4 check
    emb = verify_su2_to_suN_rank6_embedding(G, L, hol_5, word6, lo, hi)
    print("\n--- All-(N >= 2) SU(2) -> SU(N) Rank-6 Pfaffian Sign-Flip Embedding ---")
    print(
        f"  [PASS] Algebraic branching su(N) = 3 (+) 2_R^(+(N-2)) (+) 1^(+(N-2)^2): "
        f"generator/matrix Kramers K_9/K_7 max err={emb['max_kramers_err']:.1e}, "
        f"F_2R(t=1)={emb['f2r_free_num']:.10f} (exact cos^32(phi/4)={emb['f2r_free_exact']:.10f})"
    )
    q5_summary = ", ".join(f"{lbl}:F_2R={fv:.6f}" for lbl, _, _, fv, _ in emb["exact_q5_rows"])
    print(
        f"  [PASS] Exact algebraic Q(sqrt(5),i) 16x16 det_half > 0 (im==0, zero float): "
        f"{q5_summary} (max rel err vs f64={emb['max_q5_vs_f64_err']:.2e})"
    )
    print(
        f"  [PASS] 201-point grid sample minimum on t in [1, 3]: "
        f"min_sv_grid(T_+)={emb['min_sv_2r_path']:.6f}, min_det_grid(T_+^(+))={emb['min_det_half_2r_path']:.6f}; "
        f"analytic Lipschitz bound ||T_+'(t)||_2 <= (3/2) t^2 <= {emb['lip_deriv_ub_max']:.1f} "
        f"(max grid ||T_+'||_2={emb['max_deriv_norm']:.4f}, half-step shift <= {emb['max_halfstep_shift']:.4f} << {emb['min_sv_2r_path']:.6f} "
        f"=> continuous lb {emb['cert_cont_sv_lb']:.6f} > 0; interval positivity not needed for endpoint sign-flip proof)"
    )
    for n_col, dim_m, tv, fn_val, f2r_val, rel_f, rel_s in emb["sun_rows"]:
        print(
            f"  SU({n_col}) ({dim_m:3d}x{dim_m:3d}) t={tv:.5f}: F_N={fn_val:+.10e} | "
            f"F_2R={f2r_val:+.8f} | fact_err={rel_f:.2e} | sq_err={rel_s:.2e}"
        )
    print(
        f"  [PASS] Full SU(2..4) thermal -V_Yuk vs +V_Yuk max rel diff={emb['max_thermal_diff']:.2e}; "
        f"off-slice su(3)^6 (eps=0.05) persists: F(2.71240)={emb['off_slice_su3'][2.71240]:+.4e} > 0, "
        f"F(2.71265)={emb['off_slice_su3'][2.71265]:+.4e} < 0"
    )
    print(
        "  [PASS] Exact factorization F_N = F_3 * (F_2R)^(N-2) * 1^((N-2)^2) with exact Q(sqrt(5),i) F_2R > 0 "
        "proves r=6 real sign flip at t_* in [2.71240234375, 2.71264648438] for ALL finite N >= 2!"
    )

    # Exact 9th-order phase series + small-y float64 check (thermal convention: -175/32)
    terms_v00, tot_v00, tot_p11 = exact_9th_order_phase_series(pulses9, L, hol_5, I48)
    print(f"\n--- Exact 9th-Order [y^9] Im log F ---")
    print(f"  Positive-Yukawa terms: {[str(x) for x in terms_v00]}")
    print(f"  Exact sum: +Yukawa = {tot_v00} ({float(tot_v00):+.6f}) | thermal (-V_Yuk) = {tot_p11} ({float(tot_p11):+.6f})")
    for y in (0.2, 0.1, 0.05, 0.03, 0.01):
        d_p11 = numeric_pulse_det(word9, [y] * 9, Kmat, hol_5, I48, p11_convention=True)
        coeff = math.atan2(d_p11.imag, d_p11.real) / (2.0 * (y ** 9))
        print(f"  float64 y={y:.2f}: arg(F_th^2)/(2y^9) = {coeff:+.6f} (exact thermal = {float(tot_p11):+.6f})")

    # Exact zero-float Q(sqrt(5)) Grassmann all-(N >= 2) rank-9 complex-phase proof & 32x32 poly cross-check
    r9_alln = verify_all_n_rank9_q5_grassmann_and_poly(G, L, word9)
    print("\n--- Exact Q(sqrt(5)) Grassmann All-(N >= 2) Rank-9 Complex-Phase Coefficient ---")
    print(
        f"  [PASS] Adjoint triplet 3 (D = 1/2 + 1/4 L_3) k=1..9 terms: "
        f"{[str(p) for p, _ in r9_alln['triplet_terms']]} -> sum = {r9_alln['triplet_total'][0]} "
        f"(+{r9_alln['triplet_total'][1]}*sqrt(5))"
    )
    print(
        f"  [PASS] Real doublet 2_R (L_j = E_j/2, D = (1/2)[1 + (sqrt(5)-2) E_3]) k=1..9 terms: "
        f"{[f'({p})+({q})*sqrt(5)' for p, q in r9_alln['doublet_terms']]}"
    )
    print(
        f"  [PASS] Exact doublet sum = {r9_alln['doublet_total'][0]} + ({r9_alln['doublet_total'][1]})*sqrt(5) "
        f"= {r9_alln['doublet_float']:+.12f} | 32x32 deg-9 matrix-poly (incl. repeated axes): "
        f"+V_Yuk={r9_alln['poly32_doublet_imag']:+.12f} (Re={r9_alln['poly32_doublet_real']:+.2e}, err={r9_alln['poly32_doublet_err']:.2e}), "
        f"thermal -V_Yuk={r9_alln['poly32_doublet_thermal_imag']:+.12f} (err={r9_alln['poly32_doublet_thermal_err']:.2e}, flip_err={r9_alln['poly32_doublet_signflip_err']:.2e})"
    )
    for n_v, p_n, q_n, v_pos, v_th in r9_alln["sample_n_rows"]:
        print(
            f"  SU({n_v:3d}): [y^9] Im ln F_N = ({p_n}) + ({q_n})*sqrt(5) = {v_pos:+.10f} "
            f"(thermal -V_Yuk = {v_th:+.10f}) != 0"
        )
    print(
        "  [PASS] All-N algebraic non-vanishing: [y^9] Im ln F_N = 175/32 + (N-2)*(70 - (501/16)*sqrt(5)) != 0 "
        "for ALL finite N >= 2 (rational nonzero at N=2; irrational nonzero for all integers N >= 3; thermal flips sign)."
    )

    # All-order SU(2) Haar-projected average phase bounds
    c2 = exact_su2_c2()
    box_rows, smooth_rows = su2_all_order_phase_bounds(c2)
    print(f"\n--- All-Order SU(2) Haar-Projected Phase Lower Bound (c_2 = {c2} = {float(c2):.8f}) ---")
    for bR, d_ub, lb in box_rows:
        print(f"  Box beta*R={bR:.2f}: delta_ub={d_ub:.6e} -> <e^(i phi)>_|F| >= {lb:.6f}")
    for beta, m2, lb in smooth_rows:
        print(f"  Smooth beta={beta:.0e}, m^2={m2:.2e}: <e^(i phi)>_|F| >= {lb:.8f}")

    # Fixed-holonomy twisted oscillator bridge sanity check
    tr_rows = twisted_bridge_sanity(Kmat, hol_5, I48)
    print("\n--- Fixed-Holonomy SU(2) Twisted Bridge Sanity Check (beta=1, m=1.8, 128 paths) ---")
    for Nt, ml, se, ess, mang, wstep, mism, msv in tr_rows:
        print(
            f"  Nt={Nt:2d}: phase_loss={ml:.5e}+/-{se:.2e} | ESS={ess:6.2f} | "
            f"max|arg F|={mang:.4f} | max_step={wstep:.4f} | sign_mism={mism} | min_sv={msv:.4f}"
        )

    print("\n[SCOPE NOTE] Exact Gram-rank boundaries, r=6 sign flip, and r=9 complex-phase onset hold for all finite N >= 2 (via SU(2)->SU(N) embedding F_N = F_3 * (F_2R)^(N-2)); SU(2) Haar bound is NOT uniform in N and does not resolve planar Omega->0+.")
    print("ALL 16F BFSS PFAFFIAN GRAM-RANK & PHASE BOUND CHECKS PASSED.")


if __name__ == "__main__":
    main()
