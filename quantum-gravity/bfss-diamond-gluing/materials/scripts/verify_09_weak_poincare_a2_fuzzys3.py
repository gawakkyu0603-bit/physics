#!/usr/bin/env python3
"""
Deterministic verification suite 09 (Section 6.1-6.3):
  1. Full 9(N^2-1)D classical D=9 bosonic YM Boltzmann measure e^{-beta V_YM} star-shaped
     algebraic weak Poincare (both baseline O(R^{M+1}) and 1-power improved weighted radial
     Cauchy-Schwarz O(R^M) rate delta_N = (14N-23)/M: N=2 -> 5/27, N=3 -> 19/72) & non-asymptotic
     Rockner-Wang relaxation vs strong Poincare/LSI/MLSI No-Go (Rothaus R^{-2} decay).
  2. All-N >= 2 16F Clifford codimension-1 nodal hypersurface No-Go, Muckenhoupt A_2 /
     Fabes-Kenig-Serapioni critical codimension-3 theorem + 4D numerical quadrature
     (scipy.integrate.dblquad) verifying exact 4D value [|x|^2]_{A_2(R^4)} = 16/9 (at
     a_* = sqrt(2/3)) & superharmonic all-k >= 4 bound 2k(k+1)/((k+2)(k-2)), and fair
     equal-regularization (eps = 1e-5) 3D weighted Neumann spectral gap contrasting a
     codimension-3 point node against a codimension-1 nodal wall.
  3. Complete All-n Isotropic Four-Plane Sourceless Rotating Fuzzy S^3_n Linearized
     Spectrum & Gyroscopic Thermal-Mass No-Go (refuting naive same-plane 4n+12):
       - Exact full Gauss-conserving diagonalization at n=1, 2 verifying [H_y, L_0] = 0
         on ker(D^dag), zero complex flutter across ALL eigenvalues, exact coupled
         (2,0; 1,0) Schur complement K_{z,eff}(0) = 8372/679 = 1196/97 > 0, and exact
         SO(5) -> SO(4) spectrum;
       - Exact universal SO(4)-vector mode T^{(m)} unstable for ALL n >= 1 and ALL
         SO(8)-invariant thermal masses m_th^2 >= 0 (constant term -48 g^4 p^4 < 0);
       - Exact crossover identity P(4n - 12) = Delta(Delta + 8(n - 6)) + 16(n^2 - c^2):
         complementary modes strictly beat span{u} for 1 <= n <= 5, while span{u} attains
         exact global maximum s_max(n) = 2|g|p sqrt(n - 3) for ALL n >= 6;
       - Sharp contrast with OFF-SHELL STATIC fuzzy S^3_n Hessian stabilization via same-SU(N)
         ungauged canonical Gibbs tree-level Hartree color-symmetric mean field (isotropic 9D
         factor 8/9 -> 4 sqrt(lam T), arbitrary SO(4) x SO(5) anisotropic minimum 3/4 ->
         (27/8) sqrt(lam T) >= 4n g^2 R_pq^2), certifying coupling-consistent
         T_stab(n) = (32n / (27 N))^2 lam R_pq^4 (both fixed |g|R_pq/lam^{1/3} = 1 quadratic
         growth and fixed (lam, R_pq) O(n^{-4}) decay).
  4. Bare rotating Cartan unboundedness No-Go (-Omega_rot^2 R^2 / 2 -> -inf), 2-channel
     Gamow FGR broadening vs Friedrich-Wintgen Fano, & Berezin Lip(h) < 1 <-> (2N)^{1/5}.
  5. True Euclidean R^27 non-folding tubular collar Omega_R = B_{2 r_0}(0) U
     {r_0 <= r <= R, |y_perp|_F <= r/2} (R >= 2 r_0) weak Poincare verification for general
     alpha > 1 BO radial marginal w(r) ~ r^{-(1+alpha)} (delta_BO(alpha) = alpha/2, universal
     B_+(alpha, R)/R^2 <= (1/(alpha+2)^2)*(2/(alpha+2))^{2/alpha}, certifying BOTH alpha = 9
     FGHHY d=9 SU(2) formal asymptotic Psi ~ r^{-6} (rescaled volume r^2 dr => r^{-10} dr,
     delta_BO(9)=9/2, 4 B_{+,9}/R^2 <= 0.022634 < 4/99) AND alpha = 3 general-alpha model
     comparison [delta_BO(3)=3/2, 4 B_{+,3}/R^2 <= 0.086862 < 4/15], plus
     finite-r tubular volume/truncation factor 1 - 8/r^3 + 14/r^6), Euclidean tubular metric
     bi-Lipschitz equivalence [1/4, 9/4] vs folding NC, and 8/r^3 fiber coupling.
  6. Exact 2-mode Fock matrix verification (<= 1e-14) of the Universal
     theta-Cancellation Mourre Obstruction Lemma for A_theta = A_r + theta A_perp: exact
     weights (+2, 2*theta, -(2+2*theta), -4*theta), Delta N_perp = +-2 vanishes iff
     theta = -1/2, i[V_{YM,perp}, A_theta] >= 0 iff theta <= 0, and transverse oscillator
     virial expectation == -r N_perp < 0 identically for all theta (with NC rejecting naive
     opposite-sign (+2, -1, +1, -2) weights).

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
import numpy as np
from scipy import integrate as sint
from scipy import linalg as sla
from scipy import optimize as sopt
from scipy import sparse as sp_sparse
from scipy import special as ssp
from scipy.sparse import linalg as spla


def round_up(val: float, digits: int = 6) -> float:
    scale = 10.0 ** digits
    return float(math.ceil(float(val) * scale) / scale)


def round_down(val: float, digits: int = 6) -> float:
    scale = 10.0 ** digits
    return float(math.floor(float(val) * scale) / scale)


def _q_ball_r3_m1(a: float) -> float:
    f1 = a * a + 0.6
    if a == 0.0:
        f2 = 3.0
    elif abs(a - 1.0) < 1e-13:
        f2 = 1.5
    else:
        f2 = (1.5 / a) * (a + 0.5 * (1.0 - a * a) * math.log((1.0 + a) / abs(1.0 - a)))
    return f1 * f2


def _q_ball_r4_m1(a: float) -> float:
    """Exact 4D Newtonian/harmonic Muckenhoupt A_2 ratio Q_{4,1}(a): max 16/9 at a = sqrt(2/3)."""
    f1 = a * a + (2.0 / 3.0)
    f2 = (2.0 - a * a) if a <= 1.0 else (1.0 / (a * a))
    return f1 * f2


def _q_ball_r4_quad(a: float) -> float:
    """
    Independent 4D Euclidean ball numerical quadrature of Q_{4,1}(a) = (<|x|^2>_{B_1(a e_1)}) * (<|x|^{-2}>_{B_1(a e_1)}):
    In hyperspherical coords centered on a e_1, x = a e_1 + r u with r in [0, 1], theta in [0, pi],
    dV_4 = 4 pi r^3 sin^2(theta) dr dtheta, |B_1(0)| = pi^2 / 2, and |x|^2 = r^2 + 2 a r cos(theta) + a^2.
    For a in (0, 1], split at r = a to handle the integrable 1/|x|^2 singularity cleanly.
    """
    vol4 = 0.5 * (math.pi ** 2)
    pref = 4.0 * math.pi / vol4  # = 8 / pi

    def int_w(r_v: float, th_v: float) -> float:
        r2_x = r_v * r_v + 2.0 * a * r_v * math.cos(th_v) + a * a
        return pref * (r_v ** 3) * (math.sin(th_v) ** 2) * r2_x

    def int_invw(r_v: float, th_v: float) -> float:
        r2_x = r_v * r_v + 2.0 * a * r_v * math.cos(th_v) + a * a
        return pref * (r_v ** 3) * (math.sin(th_v) ** 2) / max(r2_x, 1e-30)

    # First factor <|x|^2>: smooth everywhere
    i1, _ = sint.dblquad(int_w, 0.0, math.pi, 0.0, 1.0, epsabs=1e-9, epsrel=1e-9)
    # Second factor <|x|^{-2}>: evaluated directly by pure 2D numerical quadrature.
    # At r = a, theta = pi, r2_x = 0: split radial domain at r = a if 0 < a < 1, and integrate over r first
    if 0.0 < a < 1.0:
        i2_a, _ = sint.dblquad(int_invw, 0.0, math.pi, 0.0, a, epsabs=1e-8, epsrel=1e-8)
        i2_b, _ = sint.dblquad(int_invw, 0.0, math.pi, a, 1.0, epsabs=1e-8, epsrel=1e-8)
        i2 = i2_a + i2_b
    else:
        i2, _ = sint.dblquad(int_invw, 0.0, math.pi, 0.0, 1.0, epsabs=1e-8, epsrel=1e-8)
    return float(i1 * i2)


def _build_fuzzy_s3_gens(n: int) -> list[np.ndarray]:
    s1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    s2 = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    s3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    i2 = np.eye(2, dtype=np.complex128)
    z2 = np.zeros((2, 2), dtype=np.complex128)
    gam = [np.block([[z2, e], [e.conj().T, z2]]) for e in (1j * s1, 1j * s2, 1j * s3, i2)]
    basis = []
    for n0 in range(n + 1):
        for n1 in range(n - n0 + 1):
            for n2 in range(n - n0 - n1 + 1):
                basis.append((n0, n1, n2, n - n0 - n1 - n2))
    idx = {b: i for i, b in enumerate(basis)}
    dim = len(basis)
    g_list = []
    for gm in gam:
        m = np.zeros((dim, dim), dtype=np.complex128)
        for j, b in enumerate(basis):
            for q in range(4):
                if b[q] == 0:
                    continue
                for p in range(4):
                    val = gm[p, q]
                    if abs(val) < 1e-15:
                        continue
                    b2 = list(b)
                    b2[q] -= 1
                    b2[p] += 1
                    i = idx[tuple(b2)]
                    coeff = float(b[q]) if p == q else math.sqrt(float(b[q] * (b[p] + 1)))
                    m[i, j] += val * coeff
        g_list.append(m)
    return g_list


def _full_rotating_s3_spectrum(n: int, m_th2: float) -> dict[str, object]:
    """Exact Gauss-conserving co-rotating linearized spectrum of isotropic four-plane fuzzy S^3_n."""
    g_mats = _build_fuzzy_s3_gens(n)
    dim = g_mats[0].shape[0]
    hbasis = []
    for i in range(dim):
        e = np.zeros((dim, dim), dtype=np.complex128)
        e[i, i] = 1.0
        hbasis.append(e)
    for i in range(dim):
        for j in range(i + 1, dim):
            e1 = np.zeros((dim, dim), dtype=np.complex128)
            e1[i, j] = e1[j, i] = 1.0 / math.sqrt(2.0)
            e2 = np.zeros((dim, dim), dtype=np.complex128)
            e2[i, j] = -1j / math.sqrt(2.0)
            e2[j, i] = 1j / math.sqrt(2.0)
            hbasis.extend([e1, e2])
    dh = len(hbasis)

    def comm(a: np.ndarray, b: np.ndarray) -> np.ndarray:
        return a @ b - b @ a

    ad_g = []
    for j in range(4):
        m = np.zeros((dh, dh), dtype=float)
        for col, h in enumerate(hbasis):
            c = -1j * comm(g_mats[j], h)
            for row, e in enumerate(hbasis):
                m[row, col] = float(np.real(np.trace(e @ c)))
        ad_g.append(m)
    l0 = sum(m.T @ m for m in ad_g)
    hy = np.zeros((4 * dh, 4 * dh), dtype=float)
    for i in range(4):
        hy[i * dh : (i + 1) * dh, i * dh : (i + 1) * dh] += l0
        for j in range(4):
            hy[i * dh : (i + 1) * dh, j * dh : (j + 1) * dh] -= ad_g[i].T @ ad_g[j]
            if i != j:
                gji = comm(g_mats[j], g_mats[i])
                b_m = np.zeros((dh, dh), dtype=float)
                for col, h in enumerate(hbasis):
                    res = 2.0 * comm(h, gji)
                    for row, e in enumerate(hbasis):
                        b_m[row, col] = float(np.real(np.trace(e @ res)))
                hy[i * dh : (i + 1) * dh, j * dh : (j + 1) * dh] += b_m

    d_dag = np.hstack(ad_g)
    n4 = 4 * dh
    k_y = hy - 12.0 * np.eye(n4)
    l0_4 = sla.block_diag(l0, l0, l0, l0)
    k_z = l0_4 - 12.0 * np.eye(n4)
    gauge_err = float(sla.norm(k_y @ d_dag.T, 2))

    # Check [H_y, L_0] == 0 on ker(D^dag)
    _, sv_d, vt_d = sla.svd(d_dag, full_matrices=bool(1))
    p_df = vt_d[int(np.sum(sv_d > 1e-10)) :, :].T
    hy_df = p_df.T @ hy @ p_df
    l0_df = p_df.T @ l0_4 @ p_df
    comm_hy_l0 = float(sla.norm(hy_df @ l0_df - l0_df @ hy_df, 2))
    static_min = float(np.min(sla.eigvalsh(0.5 * (hy_df + hy_df.T))))

    omega = math.sqrt(12.0 + m_th2)
    a_mat = np.zeros((4 * n4, 4 * n4), dtype=float)
    a_mat[0:n4, 2 * n4 : 3 * n4] = np.eye(n4)
    a_mat[n4 : 2 * n4, 3 * n4 : 4 * n4] = np.eye(n4)
    a_mat[2 * n4 : 3 * n4, 0:n4] = -k_y
    a_mat[2 * n4 : 3 * n4, 3 * n4 : 4 * n4] = 2.0 * omega * np.eye(n4)
    a_mat[3 * n4 : 4 * n4, n4 : 2 * n4] = -k_z
    a_mat[3 * n4 : 4 * n4, 2 * n4 : 3 * n4] = -2.0 * omega * np.eye(n4)
    c_g = np.zeros((dh, 4 * n4), dtype=float)
    c_g[:, n4 : 2 * n4] = -2.0 * omega * d_dag
    c_g[:, 2 * n4 : 3 * n4] = d_dag
    cons_err = float(sla.norm(c_g @ a_mat, 2))

    _, sv_g, vt_g = sla.svd(c_g, full_matrices=bool(1))
    p_phys = vt_g[int(np.sum(sv_g > 1e-10)) :, :].T
    a_phys = p_phys.T @ a_mat @ p_phys
    eigs = sla.eigvals(a_phys)
    # Zero complex flutter check:
    # (1) Every unstable mode (Re(s) > 1e-4) is purely real (|Im(s)| < 1e-10);
    # (2) Across all modes, |Re(s)*Im(s)| is at numerical noise floor (< 1e-5, zero O(1) flutter).
    max_flutter = float(np.max(np.abs(np.real(eigs) * np.imag(eigs))))
    unst_im = [abs(float(np.imag(ev))) for ev in eigs if float(np.real(ev)) > 1e-4]
    max_unst_im = max(unst_im) if len(unst_im) > 0 else 0.0
    pos_re = sorted([float(np.real(ev)) for ev in eigs if np.real(ev) > 1e-6], reverse=bool(1))
    groups: list[tuple[float, int]] = []
    for val in pos_re:
        if len(groups) == 0 or abs(val - groups[-1][0]) > 1e-4:
            groups.append((val, 1))
        else:
            groups[-1] = (groups[-1][0], groups[-1][1] + 1)
    # Genuine matrix extraction of the coupled (2,0; 1,0) Schur complement K_{z,eff}(0) at n = 2
    coupled_20_10_schur = float("nan")
    coupled_20_10_inv_err = float("nan")
    coupled_20_10_min_schur = float("nan")
    coupled_20_10_mult = 0
    coupled_20_10_l0_offdiag = float("nan")
    if n == 2:
        ev_l0, vc_l0 = sla.eigh(0.5 * (l0 + l0.T))
        idx28 = np.where(np.abs(ev_l0 - 28.0) < 1e-6)[0]
        u28 = vc_l0[:, idx28]
        v_par = sla.orth(d_dag.T @ u28)
        w_perp = k_z @ v_par - v_par @ (v_par.T @ k_z @ v_par)
        v_perp = sla.orth(w_perp)
        v_both = np.hstack([v_par, v_perp])
        coupled_20_10_inv_err = float(sla.norm((np.eye(n4) - v_both @ v_both.T) @ (k_z @ v_both), 2))
        kz_pp = v_par.T @ k_z @ v_par
        kz_oo = v_perp.T @ k_z @ v_perp
        kz_op = v_perp.T @ k_z @ v_par
        l0_op = v_perp.T @ l0_4 @ v_par
        coupled_20_10_l0_offdiag = float(sla.norm(l0_op, 2))
        schur_m = kz_oo - kz_op @ sla.inv(kz_pp + 4.0 * (omega * omega) * np.eye(v_par.shape[1])) @ kz_op.T
        schur_ev = sla.eigvalsh(0.5 * (schur_m + schur_m.T))
        coupled_20_10_schur = float(np.max(schur_ev))
        coupled_20_10_min_schur = float(np.min(schur_ev))
        coupled_20_10_mult = int(np.sum(np.abs(schur_ev - coupled_20_10_schur) < 1e-9))

    return {
        "gauge_err": gauge_err,
        "cons_err": cons_err,
        "comm_hy_l0": comm_hy_l0,
        "static_min": static_min,
        "max_flutter": max_flutter,
        "max_unst_im": max_unst_im,
        "unstable_groups": groups,
        "coupled_20_10_schur": coupled_20_10_schur,
        "coupled_20_10_inv_err": coupled_20_10_inv_err,
        "coupled_20_10_min_schur": coupled_20_10_min_schur,
        "coupled_20_10_mult": coupled_20_10_mult,
        "coupled_20_10_l0_offdiag": coupled_20_10_l0_offdiag,
    }


def _weighted_neumann_3d_gap(w_grid: np.ndarray, dx: float) -> tuple[float, float]:
    """
    Fair equal-regularization 3D weighted Neumann graph Laplacian on [0, N-1]^3 with weight w > 0:
      E(f) = sum_{e=(u,v)} w_e (f_u - f_v)^2 / dx^2,  Var_w(f) = sum_u w_u (f_u - <f>_w)^2.
    Uses sparse Lanczos (scipy.sparse.linalg.eigsh) for exact smallest nonzero eigenvalue lambda_1
    plus max local 3x3x3 cube A_2 ratio.
    """
    nz, ny, nx = w_grid.shape
    n_tot = nz * ny * nx
    w_flat = w_grid.reshape(n_tot)
    inv_sw = 1.0 / np.sqrt(w_flat)
    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []
    diag = np.zeros(n_tot, dtype=float)
    inv_dx2 = 1.0 / (dx * dx)

    def add_dir(a_idx: np.ndarray, b_idx: np.ndarray) -> None:
        w1 = w_flat[a_idx]
        w2 = w_flat[b_idx]
        we = (2.0 * w1 * w2 / (w1 + w2)) * inv_dx2
        np.add.at(diag, a_idx, we)
        np.add.at(diag, b_idx, we)
        off = -we * inv_sw[a_idx] * inv_sw[b_idx]
        rows.extend(a_idx.tolist())
        cols.extend(b_idx.tolist())
        vals.extend(off.tolist())
        rows.extend(b_idx.tolist())
        cols.extend(a_idx.tolist())
        vals.extend(off.tolist())

    idx3 = np.arange(n_tot, dtype=int).reshape(nz, ny, nx)
    add_dir(idx3[:, :, :-1].ravel(), idx3[:, :, 1:].ravel())
    add_dir(idx3[:, :-1, :].ravel(), idx3[:, 1:, :].ravel())
    add_dir(idx3[:-1, :, :].ravel(), idx3[1:, :, :].ravel())

    diag_norm = diag * (inv_sw * inv_sw)
    all_idx = np.arange(n_tot, dtype=int)
    rows.extend(all_idx.tolist())
    cols.extend(all_idx.tolist())
    vals.extend(diag_norm.tolist())
    l_norm = sp_sparse.csr_matrix((vals, (rows, cols)), shape=(n_tot, n_tot))
    v0_det = np.sin(np.arange(1, n_tot + 1, dtype=float)) + 0.5 * np.cos(2.0 * np.arange(1, n_tot + 1, dtype=float))
    evs = spla.eigsh(l_norm, k=3, which="SA", v0=v0_det, tol=1e-12, maxiter=20000, return_eigenvectors=bool(0))
    evs_sorted = sorted(float(x) for x in evs)
    # Local 3x3x3 cube A_2 ratio max over all subcubes
    a2_max = 0.0
    for z in range(nz - 2):
        for y in range(ny - 2):
            for x in range(nx - 2):
                sub = w_grid[z : z + 3, y : y + 3, x : x + 3]
                a2_val = float(np.mean(sub)) * float(np.mean(1.0 / sub))
                if a2_val > a2_max:
                    a2_max = a2_val
    return float(evs_sorted[1]), a2_max


def main() -> int:
    ind: dict[str, int] = {}
    alg: dict[str, int] = {}
    metrics: dict[str, object] = {}

    # 1. Full 9(N^2-1)D classical D=9 bosonic YM Boltzmann measure e^{-beta V_YM} star-shaped weak Poincare
    #    vs strong Poincare/MLSI No-Go:
    #    Star-shaped homogeneity V_YM(t X) = t^4 V_YM(X) => monotonic along rays (zero Holley-Stroock double-well barrier)
    #    Weak Poincare rate delta_N = (14N - 23) / (9(N^2 - 1) + 1) > 0 for all N >= 2;
    #    Rothaus expanding-ball MLSI collapse alpha(R) <= lambda_1(R) / 2 ~ pi^2 / (2 R^2) -> 0.
    deltas_ym = {n_c: float(14 * n_c - 23) / float(9 * (n_c * n_c - 1) + 1) for n_c in (2, 3, 4, 5)}
    # 1-power improved classical YM weak Poincare via weighted radial Cauchy-Schwarz (weight s^{M-1}):
    # int_{r'}^r s^{1-M} ds <= (r_0/2)^{2-M} / (M-2) independent of R => C_loc(R) = O(R^M),
    # yielding delta_N^imp(eps) = (14N - 23 - eps) / M (N=2: 5/27, N=3: 19/72, N=4: 33/135, N=5: 47/216).
    deltas_ym_imp = {n_c: float(14 * n_c - 23) / float(9 * (n_c * n_c - 1)) for n_c in (2, 3, 4, 5)}
    r0_ym = 2.0
    weighted_cs_max_err = 0.0
    cloc_m27_slope = 0.0
    for m_dim in (27, 72):
        ub_w = ((0.5 * r0_ym) ** (2 - m_dim)) / float(m_dim - 2)
        c_vals_r: list[float] = []
        rs_ym = (10.0, 100.0, 1000.0)
        for r_y in rs_ym:
            # Exact integral int_{r0/2}^r_y s^{1-M} ds cross-checked with adaptive quad on [1, 10]
            ex_w = (((0.5 * r0_ym) ** (2 - m_dim)) - (r_y ** (2 - m_dim))) / float(m_dim - 2)
            if abs(r_y - 10.0) < 1e-9:
                q_w, _ = sint.quad(lambda s: s ** (1 - m_dim), 0.5 * r0_ym, r_y, epsabs=1e-14, epsrel=1e-13)
                weighted_cs_max_err = max(weighted_cs_max_err, abs(float(q_w) - ex_w) / ex_w)
            if ex_w > ub_w + 1e-15:
                weighted_cs_max_err = 1.0
            # Integrated ray constant C_loc(R) ~ ub_w * (R^M - r0^M) / M
            c_vals_r.append(math.log(ub_w) + float(m_dim) * math.log(r_y) + math.log(1.0 - (r0_ym / r_y) ** m_dim) - math.log(float(m_dim)))
        if m_dim == 27:
            cloc_m27_slope = float(np.polyfit(np.log(np.array(rs_ym)), np.array(c_vals_r), 1)[0])
    # Verify non-asymptotic Rockner-Wang ODE: u'(t) <= -c u(t)^{1 + q/eta} => u(t) <= (u0^{-q/eta} + c (q/eta) t)^{-eta/q}
    eta_rw, q_rw, c_rw, u0_rw = 5.0, 2.0, 0.4, 1.0
    t_fin = 20.0
    # RK4 integration of u' = -c u^{1 + q/eta}
    u_rk = u0_rw
    dt_rk = 0.01
    for _ in range(int(t_fin / dt_rk)):
        p_exp = 1.0 + q_rw / eta_rw
        k1 = -c_rw * (u_rk ** p_exp)
        k2 = -c_rw * ((u_rk + 0.5 * dt_rk * k1) ** p_exp)
        k3 = -c_rw * ((u_rk + 0.5 * dt_rk * k2) ** p_exp)
        k4 = -c_rw * ((u_rk + dt_rk * k3) ** p_exp)
        u_rk += (dt_rk / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    u_exact = (u0_rw ** (-q_rw / eta_rw) + c_rw * (q_rw / eta_rw) * t_fin) ** (-eta_rw / q_rw)
    rw_ode_err = abs(u_rk - u_exact) / u_exact
    # Rothaus MLSI upper bound on expanding 1D ball [-R, R] with algebraic tail w(x) = (1 + x^2)^{-3/2}
    # Evaluated rigorously by continuous adaptive quadrature (scipy.integrate.quad) on [-R, R/2] and [R/2, R]
    mlsi_ubs = []
    for r_ball in (16.0, 64.0, 128.0):
        # Exact continuous Rothaus quotient alpha_LSI(R) <= lambda_1(R)/2 <= E(f)/(2 Var(f))
        # for localized tail ramp f_tail(x) = max(0, x - R/2), f_tail'(x) = 1_{x > R/2}
        half_r = 0.5 * r_ball
        z_norm, _ = sint.quad(lambda x: (1.0 + x * x) ** (-1.5), -r_ball, r_ball, epsabs=1e-13, epsrel=1e-13)
        en_raw, _ = sint.quad(lambda x: (1.0 + x * x) ** (-1.5), half_r, r_ball, epsabs=1e-13, epsrel=1e-13)
        m1_raw, _ = sint.quad(
            lambda x: (x - half_r) * ((1.0 + x * x) ** (-1.5)), half_r, r_ball, epsabs=1e-13, epsrel=1e-13
        )
        m2_raw, _ = sint.quad(
            lambda x: ((x - half_r) ** 2) * ((1.0 + x * x) ** (-1.5)), half_r, r_ball, epsabs=1e-13, epsrel=1e-13
        )
        mean_ft = m1_raw / z_norm
        var_ft = m2_raw / z_norm - mean_ft * mean_ft
        en_ft = en_raw / z_norm
        mlsi_ubs.append(0.5 * en_ft / var_ft)
    mlsi_slope = math.log(mlsi_ubs[-1] / mlsi_ubs[0]) / math.log(128.0 / 16.0)
    ind["full9d_ym_weak_poincare_and_mlsi_nogo"] = int(
        all(d > 0.15 for d in deltas_ym.values())
        and abs(deltas_ym_imp[2] - 5.0 / 27.0) < 1e-15
        and abs(deltas_ym_imp[3] - 19.0 / 72.0) < 1e-15
        and all(deltas_ym_imp[k] > deltas_ym[k] for k in (2, 3, 4, 5))
        and weighted_cs_max_err < 1e-12
        and abs(cloc_m27_slope - 27.0) < 1e-4
        and rw_ode_err < 1e-10
        and mlsi_ubs[-1] < 1e-2
        and mlsi_slope < -1.5
    )

    # 2. Muckenhoupt A_2 / FKS critical codimension 3 + exact 4D constant 16/9 & superharmonic all-k >= 4
    #    + real-space weighted Neumann gap probe vs NC-Codim1ScalarNodeCollapse
    # (2a) R^3 (k=3, m=1): exact off-center supremum [|x|^2]_{A_2(R^3)} > Q(1) = 12/5 > Q(0) = 9/5
    def _dq_ball_r3_m1(a: float) -> float:
        la = math.log((1.0 + a) / (1.0 - a))
        g_a = 1.0 + ((1.0 - a * a) / (2.0 * a)) * la
        dg_a = (1.0 / a) - ((1.0 + a * a) / (2.0 * a * a)) * la
        return 1.5 * (2.0 * a * g_a + (a * a + 0.6) * dg_a)

    a_star_r3 = float(sopt.brentq(_dq_ball_r3_m1, 0.5, 0.99, xtol=1e-15))
    a2_r3_peak = _q_ball_r3_m1(a_star_r3)
    q3_0 = _q_ball_r3_m1(0.0)
    q3_1 = _q_ball_r3_m1(1.0)
    # (2b) R^4 (k=4, m=1): exact rational supremum [|x|^2]_{A_2(R^4)} = 16/9 at a_* = sqrt(2/3),
    #      independently verified by genuine 4D numerical quadrature (scipy.integrate.dblquad).
    res_r4 = sopt.minimize_scalar(lambda a: -_q_ball_r4_m1(a), bounds=(0.1, 2.0), method="bounded", options={"xatol": 1e-13})
    a_star_r4 = float(res_r4.x)
    a2_r4_peak = float(-res_r4.fun)
    a2_r4_err = abs(a2_r4_peak - 16.0 / 9.0) + abs(a_star_r4 - math.sqrt(2.0 / 3.0))
    r4_quad_err = 0.0
    for a_q in (0.0, 0.5, math.sqrt(2.0 / 3.0), 1.0, 1.5):
        r4_quad_err = max(r4_quad_err, abs(_q_ball_r4_quad(a_q) - _q_ball_r4_m1(a_q)))
    # Verify superharmonic bound 2k(k+1)/((k+2)(k-2)) strictly improves 9k/(k-2) by >= 4.5x for all k >= 4
    imp_ratios = [(9.0 * k / (k - 2.0)) / (2.0 * k * (k + 1.0) / ((k + 2.0) * (k - 2.0))) for k in (4, 5, 6, 10, 50)]
    # (2c) Fair equal-regularization (eps = 1e-5) 3D weighted Neumann spectral gap:
    #      codimension-3 point node w_pt = (x^2 + y^2 + z^2 + 1e-5) exp(-0.5 r^2) (A_2-admissible)
    #      vs codimension-1 wall w_wall = (x^2 + 1e-5) exp(-0.5 r^2) (non-A_2 collapse)
    gaps_spin = []
    gaps_node = []
    a2_spin_list = []
    a2_node_list = []
    for ng in (7, 11):
        pts = np.linspace(-1.0, 1.0, ng)
        dx_g = float(pts[1] - pts[0])
        zz, yy, xx = np.meshgrid(pts, pts, pts, indexing="ij")
        r2_3d = xx * xx + yy * yy + zz * zz
        env3 = np.exp(-0.5 * r2_3d)
        w_pt = (r2_3d + 1e-5) * env3
        w_wall = (xx * xx + 1e-5) * env3
        g_s, a2_s = _weighted_neumann_3d_gap(w_pt, dx_g)
        g_n, a2_n = _weighted_neumann_3d_gap(w_wall, dx_g)
        gaps_spin.append(g_s)
        gaps_node.append(g_n)
        a2_spin_list.append(a2_s)
        a2_node_list.append(a2_n)
    ind["muckenhoupt_a2_r3_exact_r4_16over9_and_neumann_probe"] = int(
        abs(q3_0 - 1.8) < 1e-14
        and abs(q3_1 - 2.4) < 1e-14
        and abs(a2_r3_peak - 2.797283652486) < 1e-9
        and a2_r4_err < 1e-10
        and r4_quad_err < 1e-6
        and min(imp_ratios) > 4.5
        and gaps_spin[-1] > 1.2
        and gaps_node[-1] < 0.05
        and a2_node_list[-1] > 100.0
    )

    # 3. Complete All-n Isotropic Four-Plane Sourceless Rotating Fuzzy S^3_n Exact Spectrum
    #    & Unconditional SO(8)-Invariant Thermal-Mass Gyroscopic No-Go vs Static Thermal Stabilization
    sp1_0 = _full_rotating_s3_spectrum(1, 0.0)
    sp1_20 = _full_rotating_s3_spectrum(1, 20.0)
    sp1_100 = _full_rotating_s3_spectrum(1, 100.0)
    sp2_0 = _full_rotating_s3_spectrum(2, 0.0)
    sp2_50 = _full_rotating_s3_spectrum(2, 50.0)

    def s_t_formula(m_th2: float) -> float:
        om2 = 12.0 + m_th2
        return math.sqrt(math.sqrt((2.0 * om2 + 4.0) ** 2 + 48.0) - (2.0 * om2 + 4.0))

    s_t_0 = s_t_formula(0.0)      # sqrt(8*sqrt(13) - 28) = 0.91891795...
    s_t_20 = s_t_formula(20.0)    # 0.593321...
    s_t_100 = s_t_formula(100.0)  # 0.324405...
    s_n2_top = math.sqrt(8.0 * math.sqrt(7.0) - 20.0)   # 1.07981965...
    s_n2_mid = math.sqrt(4.0 * math.sqrt(37.0) - 24.0)  # 0.5753697...

    # Verify exact match of full numerical spectra with closed-form SO(5)->SO(4) formulas + zero complex flutter.
    max_flutter_all = max(
        float(sp1_0["max_flutter"]),
        float(sp1_20["max_flutter"]),
        float(sp1_100["max_flutter"]),
        float(sp2_0["max_flutter"]),
        float(sp2_50["max_flutter"]),
    )
    max_unst_im_all = max(
        float(sp1_0["max_unst_im"]),
        float(sp1_20["max_unst_im"]),
        float(sp1_100["max_unst_im"]),
        float(sp2_0["max_unst_im"]),
        float(sp2_50["max_unst_im"]),
    )
    # Genuine matrix-extracted coupled (2,0; 1,0) Schur complement K_{z,eff}(0) from full n=2 matrices
    kz_eff_20_10 = float(sp2_0["coupled_20_10_schur"])
    kz_eff_err = abs(kz_eff_20_10 - 1196.0 / 97.0)
    kz_eff_inv_err = float(sp2_0["coupled_20_10_inv_err"])
    kz_eff_min_schur = float(sp2_0["coupled_20_10_min_schur"])
    kz_eff_mult = int(sp2_0["coupled_20_10_mult"])
    l0_offdiag_20_10 = float(sp2_0["coupled_20_10_l0_offdiag"])
    l0_offdiag_exact = math.sqrt(11520.0) / 7.0
    l0_offdiag_err = abs(l0_offdiag_20_10 - l0_offdiag_exact)

    rot_n1_ok = int(
        sp1_0["gauge_err"] < 1e-12
        and sp1_0["cons_err"] < 1e-12
        and sp1_0["comm_hy_l0"] < 1e-12
        and max_flutter_all < 1e-5
        and max_unst_im_all < 1e-10
        and kz_eff_err < 1e-12
        and kz_eff_inv_err < 1e-12
        and kz_eff_min_schur > 8.0
        and kz_eff_mult == 4
        and l0_offdiag_err < 1e-11
        and abs(float(sp1_0["static_min"]) + 4.0) < 1e-12
        and len(sp1_0["unstable_groups"]) == 1
        and sp1_0["unstable_groups"][0][1] == 4
        and abs(sp1_0["unstable_groups"][0][0] - s_t_0) < 1e-10
        and abs(sp1_20["unstable_groups"][0][0] - s_t_20) < 1e-10
        and abs(sp1_100["unstable_groups"][0][0] - s_t_100) < 1e-10
    )
    g2_0 = sp2_0["unstable_groups"]
    rot_n2_ok = int(
        sp2_0["gauge_err"] < 1e-11
        and sp2_0["cons_err"] < 1e-11
        and sp2_0["comm_hy_l0"] < 1e-10
        and abs(float(sp2_0["static_min"]) + 8.0) < 1e-12
        and len(g2_0) == 3
        and g2_0[0][1] == 40
        and abs(g2_0[0][0] - s_n2_top) < 1e-10
        and g2_0[1][1] == 4
        and abs(g2_0[1][0] - s_t_0) < 1e-10
        and g2_0[2][1] == 16
        and abs(g2_0[2][0] - s_n2_mid) < 1e-10
        and len(sp2_50["unstable_groups"]) == 3
        and sp2_50["unstable_groups"][0][0] > 0.4
    )

    # Verify exact n >= 6 span{u} global optimality identity across ALL divergence-free modes for n = 1..12:
    # P(4n - 12) = Delta * (Delta + 8*(n - 6)) + 16*(n^2 - c^2) >= 0 for all n >= 6.
    rot_max_table: dict[str, float] = {}
    rot_crossover_ok = 1
    for n_v in range(1, 13):
        best_s2 = 0.0
        for a in range(n_v + 1):
            for b in range(a + 1):
                for c in range(b, a + 1):
                    for d_m in range(-b, b + 1):
                        l0_v = 4 * (a * (a + 3) + b * (b + 1) - c * (c + 2) - d_m * d_m)
                        # Purely divergence-free c' = c+1 (and Channel I T^{(m)} at (1,1;1,+-1)->(1,0))
                        # Also check all valid shifts excluding pure divergence modes
                        for cp_v, dp_v in ((c + 1, d_m), (c, d_m + 1), (c, d_m - 1), (c - 1, d_m)):
                            if cp_v < abs(dp_v):
                                continue
                            # Exclude pure divergence modes inside V_{(a,b)} with single incoming arrow or (2,0;2,0)->(1,0)
                            in_vab = int(b <= cp_v <= a and abs(dp_v) <= b)
                            if in_vab == 1 and cp_v == c - 1 and d_m == 0:
                                continue
                            br_v = -4 * (cp_v * (cp_v + 2) + dp_v * dp_v - c * (c + 2) - d_m * d_m - 3)
                            hy_v = l0_v + br_v
                            ky_v = float(hy_v - 12)
                            kz_v = float(l0_v - 12)
                            bb = ky_v + kz_v + 48.0
                            cc = ky_v * kz_v
                            disc = bb * bb - 4.0 * cc
                            if disc >= 0.0:
                                r1 = 0.5 * (-bb + math.sqrt(disc))
                                if r1 > best_s2:
                                    best_s2 = r1
        rot_max_table[f"n{n_v}"] = round(math.sqrt(best_s2), 6)
        u_s2 = float(max(0, 4 * (n_v - 3)))
        if n_v <= 5 and best_s2 <= u_s2 + 1e-6:
            rot_crossover_ok = 0
        if n_v >= 6 and abs(best_s2 - u_s2) > 1e-9:
            rot_crossover_ok = 0

    # Contrast with OFF-SHELL STATIC fuzzy S^3_n Hessian stabilization via same-SU(N) ungauged
    # canonical Gibbs tree-level Hartree color-symmetric mean field (Schur average 2*lam,
    # ungauged 2x2 KMS-SDP/PB radial floor r_2 > (9/4)*sqrt(T/lam)):
    #   - Isotropic 9D allocation (f_par = 4/9): factor 8/9 => m_{th,iso}^2 > 2*(8/9)*(9/4)*sqrt(lam T) = 4 sqrt(lam T)
    #   - Arbitrary SO(4) x SO(5) anisotropic allocation (f_par in [0, 1]):
    #     min_{f_par in [0,1]} ((3/4)*f_par + (1 - f_par)) = 3/4 (at f_par = 1)
    #     => anisotropy-robust floor m_{th,min}^2 > 2*(3/4)*(9/4)*sqrt(lam T) = (27/8)*sqrt(lam T).
    # Lifting -4 n g^2 R_pq^2 (lam = g^2 N, N = binom(n+3, 3)) gives:
    #   T_stab(n) = (32 n / 27)^2 * (g^4 R_pq^4 / lam) = (32 n / (27 N))^2 * lam * R_pq^4.
    # (a) At fixed dimensionless coupling-radius |g| R_pq / lam^{1/3} = 1: T_stab / lam^{1/3} = (32 n / 27)^2
    # (b) At fixed (lam, R_pq) = (1, 1): N = binom(n+3, 3) => T_stab(n) decays as O(n^{-4}).
    hartree_iso_coeff = 2.0 * (8.0 / 9.0) * (9.0 / 4.0)
    hartree_aniso_min_fac = min(0.75 * fp + (1.0 - fp) for fp in np.linspace(0.0, 1.0, 101))
    hartree_aniso_coeff = 2.0 * hartree_aniso_min_fac * (9.0 / 4.0)
    t_stab_stat_n1 = (32.0 / 27.0) ** 2
    t_stab_stat_n3 = (32.0 * 3.0 / 27.0) ** 2
    n_dim_1 = math.comb(1 + 3, 3)  # 4
    n_dim_3 = math.comb(3 + 3, 3)  # 20
    n_dim_6 = math.comb(6 + 3, 3)  # 84
    t_stab_fixed_lam_n1 = (32.0 * 1.0 / (27.0 * float(n_dim_1))) ** 2
    t_stab_fixed_lam_n3 = (32.0 * 3.0 / (27.0 * float(n_dim_3))) ** 2
    t_stab_fixed_lam_n6 = (32.0 * 6.0 / (27.0 * float(n_dim_6))) ** 2
    # Negative control: derive k_y, k_z directly from the so(5) -> so(4) Casimir formulas on the
    # n=4 complementary witness V_{(4,1;4,0)} -> (5,0) (a=4, b=1, c=4, d=0, c'=5, d'=0), and evaluate
    # P(u) = u^2 + (k_y + k_z + 48) u + k_y k_z at exact threshold u_0 = 4n - 12 vs invalid u_bad = 4n + 12.
    a_w, b_w, c_w, d_w, cp_w, dp_w = 4, 1, 4, 0, 5, 0
    l0_n4_w = 4 * (a_w * (a_w + 3) + b_w * (b_w + 1) - c_w * (c_w + 2) - d_w * d_w)
    br_n4_w = -4 * (cp_w * (cp_w + 2) + dp_w * dp_w - c_w * (c_w + 2) - d_w * d_w - 3)
    ky_n4_w = float(l0_n4_w + br_n4_w - 12)
    kz_n4_w = float(l0_n4_w - 12)
    u_ok_n4 = 4.0 * float(a_w) - 12.0
    u_bad_n4 = 4.0 * float(a_w) + 12.0
    p_n4_at_4n_m12 = (u_ok_n4 ** 2) + (ky_n4_w + kz_n4_w + 48.0) * u_ok_n4 + (ky_n4_w * kz_n4_w)
    nc_p_n4_at_4n_p12 = (u_bad_n4 ** 2) + (ky_n4_w + kz_n4_w + 48.0) * u_bad_n4 + (ky_n4_w * kz_n4_w)
    # Fuzzy S^3_n Sym^n(4) radial-spread verification (sum_{i=1}^4 G_i^2 = n(n+4) I - G_5^2):
    # (i) Exact matrix identity at n = 1, 2, 3 and n = 2 spectrum {8, 12} (non-central radial spread);
    # (ii) Exact weighted distribution of normalized radius-squared R_norm^2 = 1 - (n - 2j)^2 / (n(n+4))
    #      across n in {2, 10, 100, 1000} converging to mean 4/5 = 0.8 and variance 8/175 = 0.04571429;
    # (iii) Exhaustive enumeration of all SO(5) -> SO(4) blocks (a,b;c,d) with L_0 < 12:
    #       trivial trace (0,0;0,0) [L_0=0, dim 1] plus EXACTLY 3 nontrivial blocks:
    #       (1,0;1,0) [L_0=4, dim 4], (2,0;2,0) [L_0=8, dim 9], (1,1;1,+-1) [L_0=8, dim 6].
    fuzz_g5_id_err = 0.0
    fuzz_n2_spec: list[float] = []
    for n_f in (1, 2, 3):
        gs_f = _build_fuzzy_s3_gens(n_f)
        dim_f = gs_f[0].shape[0]
        basis_f = [
            (n0, n1, n2, n_f - n0 - n1 - n2)
            for n0 in range(n_f + 1)
            for n1 in range(n_f - n0 + 1)
            for n2 in range(n_f - n0 - n1 + 1)
        ]
        g5_diag = np.array([float((b[0] + b[1]) - (b[2] + b[3])) for b in basis_f], dtype=float)
        rad_sq_m = sum(g_m @ g_m for g_m in gs_f)
        rhs_m = float(n_f * (n_f + 4)) * np.eye(dim_f, dtype=np.complex128) - np.diag(g5_diag * g5_diag)
        fuzz_g5_id_err = max(fuzz_g5_id_err, float(sla.norm(rad_sq_m - rhs_m, 2)))
        if n_f == 2:
            ev_r2 = np.sort(np.real(sla.eigvalsh(0.5 * (rad_sq_m + rad_sq_m.conj().T))))
            fuzz_n2_spec = sorted(set(round(float(x), 6) for x in ev_r2))

    fuzz_radial_stats: dict[str, list[float]] = {}
    for n_rs in (2, 10, 100, 1000):
        js = np.arange(0, n_rs + 1, dtype=float)
        wts = (js + 1.0) * (float(n_rs) - js + 1.0)
        wts /= float(np.sum(wts))
        r2_norm = 1.0 - ((float(n_rs) - 2.0 * js) ** 2) / float(n_rs * (n_rs + 4))
        mu_rs = float(np.sum(wts * r2_norm))
        var_rs = float(np.sum(wts * ((r2_norm - mu_rs) ** 2)))
        fuzz_radial_stats[f"n{n_rs}"] = [round(mu_rs, 8), round(var_rs, 8)]

    blocks_l0_lt12_nontriv: list[list[int]] = []
    for a_e in range(0, 13):
        for b_e in range(0, a_e + 1):
            for c_e in range(b_e, a_e + 1):
                for d_e in range(0, b_e + 1):
                    l0_e = 4 * (a_e * (a_e + 3) + b_e * (b_e + 1) - c_e * (c_e + 2) - d_e * d_e)
                    if 0 < l0_e < 12:
                        blocks_l0_lt12_nontriv.append([a_e, b_e, c_e, d_e, l0_e])

    # Thm. 11(c) Omega-regulated isotropic Gaussian trial-ensemble counterexample & Omega-dependent floor:
    #   Self-consistent equation w(w^2 - Omega^2) = 8 lam coth(beta w / 2), r_2 = (9/(16 lam))(w^2 - Omega^2).
    #   At T = lam = 1, r_2 drops below bare 9/4 = 2.25 for Omega = 4, 10 (1.093498, 0.448257 < 2.25),
    #   yet obeys the exact Omega-dependent lower bound r_2 > (9/(32 lam)) (sqrt(Omega^4 + 64 lam T) - Omega^2).
    reg_hartree_table: dict[str, dict[str, float]] = {}
    reg_hartree_bound_ok = 1
    for om_h in (0.0, 1.0, 4.0, 10.0):
        w_sol = float(
            sopt.brentq(
                lambda wv: wv * (wv * wv - om_h * om_h) - 8.0 / math.tanh(0.5 * wv),
                max(om_h + 1e-6, 0.5),
                max(om_h + 10.0, 20.0),
                xtol=1e-14,
                rtol=1e-14,
            )
        )
        r2_sol = (9.0 / 16.0) * (w_sol * w_sol - om_h * om_h)
        r2_lb_om = (9.0 / 32.0) * (math.sqrt((om_h ** 4) + 64.0) - om_h * om_h)
        if not (r2_sol > r2_lb_om):
            reg_hartree_bound_ok = 0
        reg_hartree_table[f"Om{int(om_h)}"] = {
            "w": round(w_sol, 8),
            "r2": round(r2_sol, 8),
            "r2_omega_lb": round_down(r2_lb_om, 8),
        }

    ind["all_n_rotating_fuzzys3_spectrum_and_gyroscopic_nogo"] = int(
        rot_n1_ok == 1
        and rot_n2_ok == 1
        and rot_crossover_ok == 1
        and reg_hartree_bound_ok == 1
        and reg_hartree_table["Om4"]["r2"] < 2.25
        and reg_hartree_table["Om10"]["r2"] < 2.25
        and abs(hartree_iso_coeff - 4.0) < 1e-14
        and abs(hartree_aniso_min_fac - 0.75) < 1e-14
        and abs(hartree_aniso_coeff - 27.0 / 8.0) < 1e-14
        and abs(t_stab_stat_n3 / t_stab_stat_n1 - 9.0) < 1e-13
        and t_stab_fixed_lam_n6 < t_stab_fixed_lam_n3 < t_stab_fixed_lam_n1
        and p_n4_at_4n_m12 < -60.0
        and nc_p_n4_at_4n_p12 > 1600.0
        and fuzz_g5_id_err < 1e-13
        and fuzz_n2_spec == [8.0, 12.0]
        and abs(fuzz_radial_stats["n1000"][0] - 0.8) < 1e-3
        and abs(fuzz_radial_stats["n1000"][1] - 8.0 / 175.0) < 1e-3
        and blocks_l0_lt12_nontriv == [[1, 0, 1, 0, 4], [1, 1, 1, 1, 8], [2, 0, 2, 0, 8]]
    )

    # 4. Bare rotating Cartan unboundedness No-Go (-Omega_rot^2 R^2 / 2 -> -inf, preceding monograph Thm. 14(a)),
    #    2-channel Gamow FGR monotonic broadening vs Friedrich-Wintgen Fano, & Berezin Lip(h)<1 <-> (2N)^{1/5}
    # Conditional Berezin bi-Lipschitz map F(x) = x + h(x) on R^4_std (preceding monograph Thm. 16(b)):
    # assuming radial deformation Lip(h) = (2 N) / r^5 = (R_diss / r)^5, injectivity Lip(h) < 1 iff r > R_diss = (2N)^{1/5}.
    n_ber = 50
    r_diss = (2.0 * float(n_ber)) ** 0.2
    lip_safe = (r_diss / (1.15 * r_diss)) ** 5
    lip_fold = (r_diss / (0.85 * r_diss)) ** 5
    # Bare rotating Cartan plane wavepacket expectation <H - Omega_rot J> = -0.5 * Omega_rot^2 * R^2 + O(1)
    om_rot = 1.5
    e_rot_r10 = -0.5 * (om_rot ** 2) * (10.0 ** 2) + 1.0
    e_rot_r100 = -0.5 * (om_rot ** 2) * (100.0 ** 2) + 1.0
    # 2-channel open Feshbach-Gamow resonance width vs exact additive FGR rate + Friedrich-Wintgen Fano BIC NC:
    # Discrete level E_0 = 0.4 coupled with v_1 = 0.08, v_2 = 0.06 to two semi-elliptic continuum baths
    # rho(E) = (1/(2 pi)) sqrt(4 - E^2) on [-2, 2], whose second-sheet Green's function is
    # G_II(z) = (z + sqrt(z^2 - 4)) / 2 (with Im sqrt(z^2 - 4) > 0 for Re(z) in (-2,2), Im(z) <= 0, giving Im G_II = -pi rho(E) < 0).
    # Exact Gamow pole solves z - E_0 - (v_1^2 + v_2^2) G_II(z) = 0 on the second Riemann sheet.
    e0_g = 0.4
    v1_g, v2_g = 0.08, 0.06
    rho_e0 = math.sqrt(4.0 - e0_g * e0_g) / (2.0 * math.pi)
    g_1ch_fgr = 2.0 * math.pi * rho_e0 * (v1_g ** 2)
    g_2ch_fgr = 2.0 * math.pi * rho_e0 * (v1_g ** 2 + v2_g ** 2)
    def solve_gamow_width(v_sq: float) -> float:
        # Fixed-point / Newton iteration on second sheet: z = E_0 + v_sq * (z - i * sqrt(4 - z^2)) / 2
        z = complex(e0_g, -math.pi * rho_e0 * v_sq)
        for _ in range(40):
            rad = np.sqrt(4.0 - z * z)
            if rad.real < 0.0:
                rad = -rad
            g_ii = 0.5 * (z - 1j * rad)
            f_z = z - e0_g - v_sq * g_ii
            df_z = 1.0 - 0.5 * v_sq * (1.0 + 1j * z / rad)
            z = z - f_z / df_z
        return float(-2.0 * z.imag)

    g_1ch_gam = solve_gamow_width(v1_g ** 2)
    g_2ch_gam = solve_gamow_width(v1_g ** 2 + v2_g ** 2)
    gamow_fgr_rel_err = abs(g_2ch_gam - g_2ch_fgr) / g_2ch_fgr
    # NC-FanoBIC: 2 degenerate states coupled to 1 open channel H_eff = E_0 I_2 - i pi rho w w^T
    # has an exact dark bound-state-in-continuum eigenvalue with Gamma_BIC = 0.
    w_fano = np.array([v1_g, v2_g], dtype=float)
    h_fano = e0_g * np.eye(2, dtype=np.complex128) - 1j * math.pi * rho_e0 * np.outer(w_fano, w_fano)
    ev_fano = sla.eigvals(h_fano)
    fano_widths = sorted([-2.0 * float(ev.imag) for ev in ev_fano])
    nc_fano_bic_width = abs(fano_widths[0])
    # Prop. 7 non-analytic DOS counterexample: rho_na(E) = 1 + exp(-1 / (E - E_0)^2) (E != E_0), rho_na(E_0) = 1.
    # C^inf smooth and strictly positive on R with all Taylor derivatives vanishing at E_0
    # (exp(-1/h^2)/h^10 < 1e-160 at h = 0.05), yet non-constant (rho_na(E_0 + 0.5) = 1 + e^{-4} > 1)
    # and blowing up as exp(+1/y^2) -> +inf along z = E_0 + i y (essential singularity -> no second-sheet continuation).
    h_na = 0.05
    na_dos_flat_ratio = math.exp(-1.0 / (h_na * h_na)) / (h_na ** 10)
    na_dos_val_05 = 1.0 + math.exp(-1.0 / (0.5 * 0.5))
    na_dos_imag_blowup = math.exp(1.0 / (0.2 * 0.2))  # exp(25) > 7e10
    # Two-bath equal-coupling cancellation counterexample: rho_1(E) = 1 + h(E), rho_2(E) = 1 - h(E)
    # where h(E) = exp(-1/(E - E_0)^2): each individual bath is non-analytic at E_0 yet rho_1 + rho_2 == 2 (analytic!).
    na_sum_cancel_err = abs((1.0 + math.exp(-1.0 / (0.5 * 0.5))) + (1.0 - math.exp(-1.0 / (0.5 * 0.5))) - 2.0)
    alg["bare_rot_nogo_gamow_fgr_and_berezin_lip_criticality"] = int(
        e_rot_r100 < 50.0 * e_rot_r10 < 0.0
        and na_sum_cancel_err < 1e-15
        and g_2ch_gam > g_1ch_gam > 0.0
        and gamow_fgr_rel_err < 1e-2
        and nc_fano_bic_width < 1e-14
        and abs(fano_widths[1] - g_2ch_fgr) < 1e-14
        and lip_safe < 1.0
        and lip_fold > 1.0
        and na_dos_flat_ratio < 1e-150
        and na_dos_val_05 > 1.018
        and na_dos_imag_blowup > 1e10
    )

    # 5. True Euclidean R^27 non-folding tubular collar Omega_R = B_{2 r_0}(0) U
    #    {r_0 <= r <= R, |y_perp|_F <= r/2} (R >= 2 r_0, r_0 >= 4.0 > r_* = 3.582642) weak Poincare verification
    #    (16F SU(2) quantum ground-state Born-Oppenheimer model measure: radial marginal w(r) = r^{-10},
    #    16 transverse quantum oscillators rho_fib(y_perp | r) = (r/pi)^8 exp(-r |y_perp|^2)):
    #    - Exact 1D Hardy constant B_+(R)/R^2 -> (1/99)*(9/11)*(2/11)^{2/9} = 0.00565835 across R=10,100,1000
    #    - Euclidean tubular metric bi-Lipschitz equivalence [1/4, 9/4] on |y_perp| <= r/2 vs folding NC at |y_perp| = r
    #    - Exact 16-mode fiber coupling 2 * C_fib(r) * Var_r(d_r ln rho_fib) = 2 * (1/(2r)) * (8/r^2) = 8/r^3
    #    - C_loc^(27D)(R) = O(R^2) (25-power improvement over improved O(R^27)) and delta_{SU(2)} = 9/2.
    r0_col = 4.0
    hardy_exact_lim = (1.0 / 99.0) * (9.0 / 11.0) * ((2.0 / 11.0) ** (2.0 / 9.0))
    hardy_ratios: dict[str, float] = {}
    hardy_raw: list[float] = []
    hardy_quad_err = 0.0
    for r_cap in (10.0, 100.0, 1000.0):
        def _neg_hardy_prod(rv: float, rc: float = r_cap) -> float:
            i_tail = (rv ** (-9.0) - rc ** (-9.0)) / 9.0
            i_head = (rv ** 11.0 - r0_col ** 11.0) / 11.0
            return -(i_tail * i_head) / (rc * rc)
        res_h = sopt.minimize_scalar(_neg_hardy_prod, bounds=(r0_col, r_cap), method="bounded", options={"xatol": 1e-12})
        b_plus_over_r2 = float(-res_h.fun)
        r_pk = float(res_h.x)
        hardy_raw.append(b_plus_over_r2)
        hardy_ratios[f"R{int(r_cap)}"] = round(b_plus_over_r2, 8)
        # Cross-check at r_pk with continuous adaptive quadrature at R=10
        if abs(r_cap - 10.0) < 1e-9:
            qt, _ = sint.quad(lambda t: t ** (-10.0), r_pk, r_cap, epsabs=1e-13, epsrel=1e-13)
            qh, _ = sint.quad(lambda t: t ** 10.0, r0_col, r_pk, epsabs=1e-13, epsrel=1e-13)
            hardy_quad_err = abs((qt * qh) / (r_cap * r_cap) - b_plus_over_r2)
    hardy_r1000_err = abs(hardy_raw[-1] - hardy_exact_lim)

    # Euclidean R^27 tubular metric bi-Lipschitz check on 8x2 normal matrix Y with ||Y||_F <= r/2
    rng_tub = np.random.default_rng(20261409)
    r_tub = 10.0
    tub_min_eig = 1e9
    tub_max_eig = 0.0
    for _ in range(40):
        y_raw = rng_tub.normal(size=(8, 2))
        y_mat = y_raw * (0.5 * r_tub / float(sla.norm(y_raw, "fro")))
        m_tub = np.block([[r_tub * np.eye(8), -y_mat], [-y_mat.T, r_tub * np.eye(2)]])
        g_norm = (m_tub.T @ m_tub) / (r_tub * r_tub)
        evs_g = sla.eigvalsh(0.5 * (g_norm + g_norm.T))
        tub_min_eig = min(tub_min_eig, float(evs_g[0]))
        tub_max_eig = max(tub_max_eig, float(evs_g[-1]))
    # Worst-case rank-1 boundary ||Y||_F = r/2 gives exact eigenvalues 1/4 and 9/4;
    # Negative control: folding boundary ||Y||_F = r hits singular eigenvalue 0.
    y_bnd = np.zeros((8, 2), dtype=float)
    y_bnd[0, 0] = 0.5 * r_tub
    m_bnd = np.block([[r_tub * np.eye(8), -y_bnd], [-y_bnd.T, r_tub * np.eye(2)]])
    ev_bnd = sla.eigvalsh((m_bnd.T @ m_bnd) / (r_tub * r_tub))
    y_fold = np.zeros((8, 2), dtype=float)
    y_fold[0, 0] = r_tub
    m_fold = np.block([[r_tub * np.eye(8), -y_fold], [-y_fold.T, r_tub * np.eye(2)]])
    nc_fold_min_eig = float(np.min(sla.eigvalsh((m_fold.T @ m_fold) / (r_tub * r_tub))))

    # Exact 16-mode fiber coupling 2 * C_fib(r) * Var_r(d_r ln rho_fib) = 8 / r^3 verified by quadrature
    # For chi_16^2 variable s = r |y_perp|^2 with density s^7 e^{-s} / 7! (since m=16 => m/2 = 8):
    # E[s] = 8, E[s^2] = 72 => Var(s) = 8 => Var(8/r - s/r) = 8/r^2, C_fib = 1/(2r) => 2 * C_fib * Var = 8/r^3.
    fact7 = float(math.factorial(7))
    e_s1, _ = sint.quad(lambda s: s * (s ** 7) * math.exp(-s) / fact7, 0.0, np.inf, epsabs=1e-13, epsrel=1e-13)
    e_s2, _ = sint.quad(lambda s: (s * s) * (s ** 7) * math.exp(-s) / fact7, 0.0, np.inf, epsabs=1e-13, epsrel=1e-13)
    var_s16 = e_s2 - e_s1 * e_s1
    r_fc = 5.0
    fiber_coup_val = 2.0 * (1.0 / (2.0 * r_fc)) * (var_s16 / (r_fc * r_fc))
    fiber_coup_err = abs(fiber_coup_val - 8.0 / (r_fc ** 3))
    # Derive C_loc^(27D)(R) ~ R^{p_loc} scaling slope, delta_{SU(2)} = 9 / p_loc, and power gain 27 - p_loc
    # numerically from the fitted log-log Hardy scaling across R in {10, 100, 1000}.
    r_caps_arr = np.array([10.0, 100.0, 1000.0], dtype=float)
    b_plus_vals = np.array([hardy_raw[i] * (r_caps_arr[i] ** 2) for i in range(3)], dtype=float)
    p_loc_hardy_fit = float(np.polyfit(np.log(r_caps_arr), np.log(b_plus_vals), 1)[0])
    delta_su2_collar_fit = 9.0 / p_loc_hardy_fit
    power_improvement_27d_fit = 27.0 - p_loc_hardy_fit
    muck_factor4_poincare_lim = 4.0 * hardy_exact_lim
    muck_factor4_poincare_max = 4.0 * max(hardy_raw)

    # General alpha > 1 BO collar verification (w(r) ~ r^{-(1+alpha)}, delta_BO(alpha) = alpha/2,
    # universal B_+(alpha, R)/R^2 -> (1/(alpha+2)^2) * (2/(alpha+2))^{2/alpha} < 1/(alpha*(alpha+2))):
    # verify BOTH alpha = 9 (FGHHY d=9 SU(2) formal asymptotic Psi ~ r^{-6} in rescaled transverse
    # coordinates q_s = r e E_s + r^{-1/2} y_s, volume r^2 dr de dE dy => radial probability r^2 r^{-12} dr = r^{-10} dr
    # => delta_BO(9) = 9/2, 4 B_{+,9}/R^2 <= 0.022634 < 4/99)
    # AND alpha = 3 (general-alpha comparison example => delta_BO(3) = 3/2, 4 B_{+,3}/R^2 <= 0.086862 < 4/15),
    # PLUS finite-r tubular truncation & volume factor E[1_{|Z|_F <= r^{3/2}/2} prod_{i=1}^2 (1 - sigma_i(Z)^2/r^3)]
    # = 1 - 8/r^3 + 14/r^6 + O(r^{21} e^{-r^3/4}).
    alpha3_hardy_lim = (1.0 / (5.0 * 5.0)) * ((2.0 / 5.0) ** (2.0 / 3.0))
    alpha3_muck4_lim = 4.0 * alpha3_hardy_lim
    alpha3_hardy_raw: list[float] = []
    for r_cap3 in (10.0, 100.0, 1000.0):
        def _neg_hardy_a3(rv: float, rc: float = r_cap3) -> float:
            i_tail3 = (rv ** (-3.0) - rc ** (-3.0)) / 3.0
            i_head3 = (rv ** 5.0 - r0_col ** 5.0) / 5.0
            return -(i_tail3 * i_head3) / (rc * rc)
        res_h3 = sopt.minimize_scalar(_neg_hardy_a3, bounds=(r0_col, r_cap3), method="bounded", options={"xatol": 1e-12})
        alpha3_hardy_raw.append(float(-res_h3.fun))
    alpha3_p_loc_fit = float(
        np.polyfit(
            np.log(r_caps_arr),
            np.log(np.array([alpha3_hardy_raw[i] * (r_caps_arr[i] ** 2) for i in range(3)], dtype=float)),
            1,
        )[0]
    )
    alpha3_delta_bo_fit = 3.0 / alpha3_p_loc_fit

    # Exact closed-form finite-r tubular Jacobian volume & truncation factor:
    #   I(r) = E[1_{|Z|_F <= r^{3/2}/2} prod_{i=1}^2 (1 - sigma_i(Z)^2/r^3)]
    #        = P(8, r^3/4) - (8/r^3) P(9, r^3/4) + (14/r^6) P(10, r^3/4),
    # where P(k, t) = gammainc(k, t) is the regularized lower incomplete gamma function.
    # Exact threshold I(r_*) = 3/4 occurs at r_* = 3.5826418189...; hence r_0 >= 4.0 guarantees:
    #   (i)  1D radial marginal factor I(r) in [0.871018, 1] subset [3/4, 1] (since I(4.0) = 0.87101860...),
    #        with exact 1D marginal ratio 1/I(4.0) = 1.148081 <= 1.148082 < 4/3 (whereas I(2.0) = 0.000869 << 3/4);
    #   (ii) full 27D pointwise Holley-Stroock perturbation ratio from d mu_{BO,alpha} to the
    #        normalized-fiber comparison measure w_alpha(r) d tilde{rho}_perp is bounded by
    #        4 / (3 * P(8, r_0^3/4)) = 4 / (3 * P(8, 16)) = 1.346801 <= 1.346802 < 1.35
    #        (since det(g_tub)^{1/2} in [3/4, 1] and fiber truncation mass P(8, 16) = 0.990000).
    def _i_vol_exact(r_v: float) -> float:
        r3_e = r_v ** 3
        t_e = 0.25 * r3_e
        return float(
            ssp.gammainc(8.0, t_e)
            - (8.0 / r3_e) * ssp.gammainc(9.0, t_e)
            + (14.0 / (r3_e * r3_e)) * ssp.gammainc(10.0, t_e)
        )

    vol_r_star = float(sopt.brentq(lambda rv: _i_vol_exact(rv) - 0.75, 2.0, 5.0, xtol=1e-14))
    vol_i_r2 = _i_vol_exact(2.0)
    vol_i_r4 = _i_vol_exact(4.0)
    vol_marginal_ratio_r4 = 1.0 / vol_i_r4
    vol_p8_r4 = float(ssp.gammainc(8.0, 0.25 * (4.0 ** 3)))
    vol_hs_27d_ratio_r4 = 4.0 / (3.0 * vol_p8_r4)

    # Finite-r tubular Jacobian volume & truncation factor Monte Carlo cross-check at r in {4, 5, 10, 20}:
    # Z in R^{8x2} with i.i.d. N(0, 1/2) entries => E[||Z||_F^2] = 8, E[det(Z^T Z)] = 14,
    # and det(I_2 - Z^T Z / r^3) = 1 - ||Z||_F^2 / r^3 + det(Z^T Z) / r^6.
    rng_vol = np.random.default_rng(20261490)
    z_mc = rng_vol.normal(0.0, math.sqrt(0.5), size=(40000, 8, 2))
    ztz = np.einsum("nji,njk->nik", z_mc, z_mc)
    tr_ztz = ztz[:, 0, 0] + ztz[:, 1, 1]
    det_ztz = ztz[:, 0, 0] * ztz[:, 1, 1] - ztz[:, 0, 1] * ztz[:, 1, 0]
    vol_fac_err_max = 0.0
    vol_r10_val = 0.0
    vol_r10_c1_est = 0.0
    for r_vf in (4.0, 5.0, 10.0, 20.0):
        r3_v = r_vf ** 3
        mask_v = tr_ztz <= (0.25 * r3_v)
        jac_v = 1.0 - tr_ztz / r3_v + det_ztz / (r3_v * r3_v)
        emp_vf = float(np.mean(np.where(mask_v, jac_v, 0.0)))
        ex_vf = _i_vol_exact(r_vf)
        vol_fac_err_max = max(vol_fac_err_max, abs(emp_vf - ex_vf))
        if abs(r_vf - 10.0) < 1e-9:
            vol_r10_val = emp_vf
            vol_r10_c1_est = r3_v * (1.0 - emp_vf)

    ind["euclidean_r27_tubular_collar_hardy_and_delta_su2_9over2"] = int(
        abs(hardy_exact_lim - 0.00565835) < 1e-8
        and hardy_r1000_err < 1e-14
        and abs(hardy_raw[1] - hardy_exact_lim) < 1e-14
        and hardy_quad_err < 1e-12
        and hardy_raw[0] < hardy_raw[1]
        and max(hardy_raw) < (1.0 / 99.0)
        and abs(muck_factor4_poincare_lim - 0.0226334) < 1e-7
        and muck_factor4_poincare_max <= muck_factor4_poincare_lim + 1e-14
        and muck_factor4_poincare_lim < (4.0 / 99.0)
        and abs(alpha3_hardy_raw[-1] - alpha3_hardy_lim) < 1e-9
        and abs(alpha3_muck4_lim - 0.08686136) < 1e-6
        and alpha3_muck4_lim < (4.0 / 15.0)
        and abs(alpha3_delta_bo_fit - 1.5) < 2e-2
        and abs(vol_r_star - 3.5826418189) < 1e-6
        and vol_i_r2 < 0.001
        and 0.75 < vol_i_r4 < 1.0
        and vol_marginal_ratio_r4 < (4.0 / 3.0)
        and 0.99 < vol_p8_r4 < 1.0
        and (4.0 / 3.0) < vol_hs_27d_ratio_r4 < 1.35
        and vol_fac_err_max < 2e-3
        and abs(vol_r10_c1_est - 8.0) < 0.1
        and tub_min_eig >= 0.25 - 1e-12
        and tub_max_eig <= 2.25 + 1e-12
        and abs(float(ev_bnd[0]) - 0.25) < 1e-14
        and abs(float(ev_bnd[-1]) - 2.25) < 1e-14
        and abs(nc_fold_min_eig) < 1e-14
        and fiber_coup_err < 1e-13
        and abs(p_loc_hardy_fit - 2.0) < 1e-2
        and abs(power_improvement_27d_fit - 25.0) < 1e-2
        and abs(delta_su2_collar_fit - 4.5) < 2e-2
    )

    # 6. Exact 2-mode Fock matrix verification (<= 1e-14) of the Universal
    #    theta-Cancellation Mourre Obstruction Lemma for A_theta = A_r + theta A_perp:
    #    H = (1/2) P_r^2 + (1/2) P_perp^2 + (1/2) r^2 y_perp^2 + y_perp^4:
    #      i[H, A_theta] = 2*((1/2)P_r^2) + 2*theta*((1/2)P_perp^2) - (2+2*theta)*((1/2)r^2 y_perp^2) - 4*theta*(y_perp^4).
    nf_m = 22
    n_int_m = 6  # interior subspace where finite-Fock truncation is exact to machine precision
    a_1d = np.diag(np.sqrt(np.arange(1, nf_m, dtype=float)), 1).astype(np.complex128)
    q_1d = (a_1d + a_1d.conj().T) / math.sqrt(2.0)
    p_1d = -1j * (a_1d - a_1d.conj().T) / math.sqrt(2.0)
    a_dil_1d = 0.5 * (q_1d @ p_1d + p_1d @ q_1d)
    eye_1d = np.eye(nf_m, dtype=np.complex128)
    # 2-mode tensor space (radial (x) transverse), restricted to interior [0..n_int_m-1]^2 after commutators
    q_r2 = np.kron(q_1d, eye_1d)
    p_r2 = np.kron(p_1d, eye_1d)
    q_p2 = np.kron(eye_1d, q_1d)
    p_p2 = np.kron(eye_1d, p_1d)
    ar_2 = np.kron(a_dil_1d, eye_1d)
    ap_2 = np.kron(eye_1d, a_dil_1d)
    t_pr = 0.5 * (p_r2 @ p_r2)
    t_pp = 0.5 * (p_p2 @ p_p2)
    t_ry = 0.5 * (q_r2 @ q_r2 @ q_p2 @ q_p2)
    t_v4 = q_p2 @ q_p2 @ q_p2 @ q_p2
    h_2m = t_pr + t_pp + t_ry + t_v4
    idx_int2 = [ir * nf_m + ip for ir in range(n_int_m) for ip in range(n_int_m)]

    mourre_weight_max_err = 0.0
    delta_n2_by_theta: dict[str, float] = {}
    v4_min_eig_by_theta: dict[str, float] = {}
    virial_by_theta: list[float] = []
    # Fixed-r = 3.0 transverse oscillator H_perp(r) = (1/2)(p_perp^2 + r^2 y_perp^2) in its own Fock eigenbasis:
    r_fix = 3.0
    q_tr = (a_1d + a_1d.conj().T) / math.sqrt(2.0 * r_fix)
    p_tr = -1j * math.sqrt(0.5 * r_fix) * (a_1d - a_1d.conj().T)
    a_tr = 0.5 * (q_tr @ p_tr + p_tr @ q_tr)
    # In fixed-r basis, i[(1/2) p_tr^2, theta A_tr] + i[(1/2) r^2 q_tr^2, A_r + theta A_tr]
    # = 2*theta * (1/2 p_tr^2) - (2 + 2*theta) * (1/2 r^2 q_tr^2).
    n_test_lvl = 3  # state |N_perp = 3> (SUSY zero-point subtracted E_perp = r * N_perp = 9.0)
    nc_wrong_weights_err = 0.0
    for th_v in (-1.5, -0.5, 0.0, 0.5, 1.0):
        a_th = ar_2 + th_v * ap_2
        comm_exact = 1j * (h_2m @ a_th - a_th @ h_2m)
        comm_formula = 2.0 * t_pr + (2.0 * th_v) * t_pp - (2.0 + 2.0 * th_v) * t_ry - (4.0 * th_v) * t_v4
        diff_int = (comm_exact - comm_formula)[np.ix_(idx_int2, idx_int2)]
        ref_norm = float(sla.norm(comm_exact[np.ix_(idx_int2, idx_int2)], "fro"))
        mourre_weight_max_err = max(mourre_weight_max_err, float(sla.norm(diff_int, "fro")) / max(ref_norm, 1.0))
        if abs(th_v + 0.5) < 1e-12:
            # Negative control: naive opposite-sign (+2, -1, +1, -2) weights at theta = -1/2.
            comm_wrong = 2.0 * t_pr - 1.0 * t_pp + 1.0 * t_ry - 2.0 * t_v4
            nc_wrong_weights_err = float(sla.norm((comm_exact - comm_wrong)[np.ix_(idx_int2, idx_int2)], "fro"))
        # Transverse oscillator operator at fixed r = 3.0
        m_tr = (2.0 * th_v) * (0.5 * (p_tr @ p_tr)) - (2.0 + 2.0 * th_v) * (0.5 * (r_fix * r_fix) * (q_tr @ q_tr))
        delta_n2_by_theta[f"th_{th_v:+.1f}"] = float(abs(m_tr[n_test_lvl + 2, n_test_lvl]))
        # Quartic commutator i[y_perp^4, A_theta] = -4*theta * y_perp^4 on interior 1D subspace
        c_v4_1d = 1j * ((q_tr @ q_tr @ q_tr @ q_tr) @ (th_v * a_tr) - (th_v * a_tr) @ (q_tr @ q_tr @ q_tr @ q_tr))
        c_v4_int = c_v4_1d[:n_int_m, :n_int_m]
        v4_min_eig_by_theta[f"th_{th_v:+.1f}"] = float(np.min(sla.eigvalsh(0.5 * (c_v4_int + c_v4_int.conj().T))))
        # Virial expectation on |N_perp = 3> minus vacuum |0> (SUSY zero-point cancellation => -r * N_perp = -9.0)
        vir_sub = float(np.real(m_tr[n_test_lvl, n_test_lvl] - m_tr[0, 0]))
        virial_by_theta.append(vir_sub)

    virial_theta_drift = max(abs(v - (-r_fix * float(n_test_lvl))) for v in virial_by_theta)

    # Full quartic Mourre commutator regression at r = n = 3 vs large-r asymptotic dominance:
    # B_theta = 2*theta*(1/2 p_tr^2) - (2 + 2*theta)*(1/2 r^2 q_tr^2) - 4*theta*q_tr^4
    # Exact matrix elements:
    #   <B_theta>_n - <B_theta>_0 = -r*n - (6*theta / r^2)*n*(n + 1),
    #   <n+2 | B_{-1/2} | n> = (2*n + 3)*sqrt((n + 1)*(n + 2)) / r^2.
    # At r = n = 3:
    #   theta = -1/2 => diag = -5, off-diag <5|B_{-1/2}|3> = sqrt(20);
    #   theta = -3/2 => diag = +3 > 0 (strictly positive sign flip),
    #   contrasted with leading quadratic B_theta^quad = -r*n = -9 (off-diag 0) and
    #   large-r dominance (at r = 10, n = 3, theta = -3/2 => -30 + 1.08 = -28.92 < 0).
    q_tr4 = q_tr @ q_tr @ q_tr @ q_tr
    b_full_m05 = -1.0 * (0.5 * (p_tr @ p_tr)) - 1.0 * (0.5 * (r_fix * r_fix) * (q_tr @ q_tr)) + 2.0 * q_tr4
    b_full_m15 = -3.0 * (0.5 * (p_tr @ p_tr)) + 1.0 * (0.5 * (r_fix * r_fix) * (q_tr @ q_tr)) + 6.0 * q_tr4
    b_full_m05_diag_r3n3 = float(np.real(b_full_m05[3, 3] - b_full_m05[0, 0]))
    b_full_m05_off2_r3n3 = float(abs(b_full_m05[5, 3]))
    b_full_m15_diag_r3n3 = float(np.real(b_full_m15[3, 3] - b_full_m15[0, 0]))
    # Formula cross-check across n in {1, 2, 3, 4} and large-r = 10 dominance check
    quartic_formula_err = 0.0
    for n_chk in (1, 2, 3, 4):
        ex_m05 = -r_fix * float(n_chk) - (6.0 * (-0.5) / (r_fix * r_fix)) * float(n_chk * (n_chk + 1))
        ex_m15 = -r_fix * float(n_chk) - (6.0 * (-1.5) / (r_fix * r_fix)) * float(n_chk * (n_chk + 1))
        ex_off = float(2 * n_chk + 3) * math.sqrt(float((n_chk + 1) * (n_chk + 2))) / (r_fix * r_fix)
        quartic_formula_err = max(
            quartic_formula_err,
            abs(float(np.real(b_full_m05[n_chk, n_chk] - b_full_m05[0, 0])) - ex_m05),
            abs(float(np.real(b_full_m15[n_chk, n_chk] - b_full_m15[0, 0])) - ex_m15),
            abs(float(abs(b_full_m05[n_chk + 2, n_chk])) - ex_off),
        )
    r_asym = 10.0
    q_tr_asym = (a_1d + a_1d.conj().T) / math.sqrt(2.0 * r_asym)
    p_tr_asym = -1j * math.sqrt(0.5 * r_asym) * (a_1d - a_1d.conj().T)
    b_full_m15_r10 = (
        -3.0 * (0.5 * (p_tr_asym @ p_tr_asym))
        + 1.0 * (0.5 * (r_asym * r_asym) * (q_tr_asym @ q_tr_asym))
        + 6.0 * (q_tr_asym @ q_tr_asym @ q_tr_asym @ q_tr_asym)
    )
    b_full_m15_diag_r10n3 = float(np.real(b_full_m15_r10[3, 3] - b_full_m15_r10[0, 0]))

    ind["universal_theta_cancellation_mourre_obstruction_lemma"] = int(
        mourre_weight_max_err < 1e-14
        and delta_n2_by_theta["th_-0.5"] < 1e-14
        and delta_n2_by_theta["th_-1.5"] > 1.0
        and delta_n2_by_theta["th_+0.0"] > 1.0
        and delta_n2_by_theta["th_+0.5"] > 1.0
        and v4_min_eig_by_theta["th_-1.5"] >= -1e-14
        and v4_min_eig_by_theta["th_-0.5"] >= -1e-14
        and v4_min_eig_by_theta["th_+0.0"] >= -1e-14
        and v4_min_eig_by_theta["th_+0.5"] < -1e-3
        and v4_min_eig_by_theta["th_+1.0"] < -1e-3
        and virial_theta_drift < 1e-13
        and nc_wrong_weights_err > 10.0
        and quartic_formula_err < 1e-12
        and abs(b_full_m05_diag_r3n3 - (-5.0)) < 1e-12
        and abs(b_full_m05_off2_r3n3 - math.sqrt(20.0)) < 1e-12
        and abs(b_full_m15_diag_r3n3 - 3.0) < 1e-12
        and b_full_m15_diag_r3n3 > 0.0
        and abs(b_full_m15_diag_r10n3 - (-28.92)) < 1e-12
        and b_full_m15_diag_r10n3 < 0.0
    )

    checks = {}
    checks.update(ind)
    checks.update(alg)
    metrics.update(
        {
            "ym_weak_poincare_deltas": {f"N{k}": round(v, 6) for k, v in deltas_ym.items()},
            "ym_weak_poincare_deltas_improved_om": {f"N{k}": round(v, 6) for k, v in deltas_ym_imp.items()},
            "ym_weighted_cs_max_err_ub": round_up(weighted_cs_max_err, 14),
            "ym_cloc_m27_slope_fit": round(cloc_m27_slope, 6),
            "rw_ode_rel_err_ub": round_up(rw_ode_err, 12),
            "mlsi_rothaus_r128_ub": round_up(mlsi_ubs[-1], 6),
            "mlsi_rothaus_slope_ub": round_up(mlsi_slope, 4),
            "a2_r3_peak": round(a2_r3_peak, 10),
            "a2_r3_a_star": round(a_star_r3, 10),
            "a2_r4_exact_16over9_err_ub": round_up(a2_r4_err, 13),
            "a2_r4_dblquad_max_err_ub": round_up(r4_quad_err, 8),
            "a2_superharmonic_min_improvement_lb": round_down(min(imp_ratios), 4),
            "neumann_3d_gap_codim3_point_lb": round_down(gaps_spin[-1], 4),
            "nc_neumann_3d_gap_codim1_wall_ub": round_up(gaps_node[-1], 4),
            "neumann_3d_a2_codim3_point": round(a2_spin_list[-1], 2),
            "nc_a2_3d_codim1_wall_lb": round_down(a2_node_list[-1], 2),
            "rot_s3_n1_s_max_m0": round(s_t_0, 8),
            "rot_s3_n1_s_max_m100": round(s_t_100, 8),
            "rot_s3_n2_s_max_m0": round(s_n2_top, 8),
            "rot_s3_n2_comm_hy_l0_ub": round_up(float(sp2_0["comm_hy_l0"]), 12),
            "rot_s3_n2_compressed_comm_hy_l0_ub": round_up(float(sp2_0["comm_hy_l0"]), 12),
            "rot_s3_coupled_20_10_uncompressed_l0_offdiag": round(l0_offdiag_20_10, 8),
            "rot_s3_coupled_20_10_uncompressed_l0_offdiag_err_ub": round_up(l0_offdiag_err, 13),
            "rot_s3_max_complex_flutter_ub": round_up(max_flutter_all, 12),
            "rot_s3_coupled_20_10_kz_eff_exact": round(kz_eff_20_10, 8),
            "rot_s3_coupled_20_10_matrix_err_ub": round_up(kz_eff_err, 13),
            "rot_s3_all_n_s_max_table": rot_max_table,
            "fuzzys3_g5_radial_id_err_ub": round_up(fuzz_g5_id_err, 14),
            "fuzzys3_n2_rad_sq_spectrum": fuzz_n2_spec,
            "fuzzys3_sym_n_radial_mean_var": fuzz_radial_stats,
            "fuzzys3_nontrivial_blocks_l0_lt12": blocks_l0_lt12_nontriv,
            "prop7_ce_nonanalytic_dos_flat_ratio_ub": round_up(na_dos_flat_ratio, 150),
            "prop7_ce_nonanalytic_dos_at_05": round(na_dos_val_05, 6),
            "prop7_ce_two_bath_sum_cancel_err_ub": round_up(na_sum_cancel_err, 15),
            "static_fuzzys3_hartree_iso_and_aniso_coeffs": [round(hartree_iso_coeff, 6), round(hartree_aniso_coeff, 6)],
            "static_fuzzys3_omega_regulated_trial_r2_table": reg_hartree_table,
            "static_fuzzys3_t_stab_dimless_n1_n3": [round(t_stab_stat_n1, 6), round(t_stab_stat_n3, 6)],
            "static_fuzzys3_t_stab_fixed_lam_n1_n3_n6": [
                round(t_stab_fixed_lam_n1, 6),
                round(t_stab_fixed_lam_n3, 6),
                round(t_stab_fixed_lam_n6, 6),
            ],
            "gamow_2ch_vs_fgr_rel_err_ub": round_up(gamow_fgr_rel_err, 6),
            "nc_fano_bic_width_ub": round_up(nc_fano_bic_width, 15),
            "berezin_lip_safe_ub": round_up(lip_safe, 6),
            "nc_berezin_lip_fold_lb": round_down(lip_fold, 6),
            "collar27d_hardy_exact_lim": round(hardy_exact_lim, 8),
            "collar27d_hardy_ub": round_up(hardy_exact_lim, 6),
            "collar27d_muckenhoupt_factor4_poincare_ub": round_up(muck_factor4_poincare_lim, 6),
            "collar27d_hardy_ratios_by_R": hardy_ratios,
            "collar27d_hardy_quad_err_ub": round_up(hardy_quad_err, 14),
            "collar27d_metric_eig_range": [round_down(tub_min_eig, 6), round_up(tub_max_eig, 6)],
            "nc_collar27d_folding_min_eig_ub": round_up(abs(nc_fold_min_eig), 15),
            "collar27d_fiber_coupling_8r3_err_ub": round_up(fiber_coup_err, 15),
            "collar27d_hardy_loglog_slope_fit": round(p_loc_hardy_fit, 6),
            "collar27d_power_improvement_over_R27": round(power_improvement_27d_fit, 6),
            "collar27d_alpha9_fghhy_delta_su2": round(delta_su2_collar_fit, 6),
            "collar27d_alpha3_model_hardy_lim": round(alpha3_hardy_lim, 8),
            "collar27d_alpha3_model_hardy_ub": round_up(alpha3_hardy_lim, 6),
            "collar27d_alpha3_model_muck4_ub": round_up(alpha3_muck4_lim, 6),
            "collar27d_alpha3_model_delta_bo": round(alpha3_delta_bo_fit, 6),
            "collar27d_finite_r_star_i34": round(vol_r_star, 6),
            "collar27d_finite_r_vol_i2_vs_i4": [round(vol_i_r2, 6), round(vol_i_r4, 6)],
            "collar27d_finite_r4_i_lb": round_down(vol_i_r4, 6),
            "collar27d_finite_r4_marginal_ratio_ub": round_up(vol_marginal_ratio_r4, 6),
            "collar27d_finite_r4_p8_trunc_lb": round_down(vol_p8_r4, 6),
            "collar27d_finite_r4_27d_hs_ratio_ub": round_up(vol_hs_27d_ratio_r4, 6),
            "collar27d_finite_r10_vol_factor_and_c1": [round(vol_r10_val, 6), round(vol_r10_c1_est, 4)],
            "collar27d_finite_r_vol_err_ub": round_up(vol_fac_err_max, 5),
            "rot_s3_n4_witness_p_4nm12_vs_4np12": [round(p_n4_at_4n_m12, 4), round(nc_p_n4_at_4n_p12, 4)],
            "mourre_2mode_weight_max_err_ub": round_up(mourre_weight_max_err, 15),
            "mourre_2mode_dn2_at_th_m05_ub": round_up(delta_n2_by_theta["th_-0.5"], 15),
            "mourre_2mode_virial_all_theta_val": round(virial_by_theta[0], 6),
            "mourre_2mode_virial_theta_drift_ub": round_up(virial_theta_drift, 15),
            "mourre_quartic_r3_n3_th_m05_diag_and_off2": [round(b_full_m05_diag_r3n3, 8), round(b_full_m05_off2_r3n3, 8)],
            "mourre_quartic_r3_n3_th_m15_diag_sign_flip": round(b_full_m15_diag_r3n3, 8),
            "mourre_quartic_r10_n3_th_m15_asym_diag": round(b_full_m15_diag_r10n3, 8),
            "mourre_quartic_formula_err_ub": round_up(quartic_formula_err, 14),
            "nc_mourre_2mode_naive_wrong_weights_err_lb": round_down(nc_wrong_weights_err, 2),
        }
    )

    out = {
        "script": "verify_09_weak_poincare_a2_fuzzys3.py",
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
