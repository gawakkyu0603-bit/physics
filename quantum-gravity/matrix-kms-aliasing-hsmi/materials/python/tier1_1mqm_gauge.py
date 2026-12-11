#!/usr/bin/env python3
"""
Tier 1 Numerical & Symbolic Verification Module (`tier1_1mqm_gauge.py`)
Supports Theorem 2 (Quantum BMFA) and Theorem 4 (Gauge/Parastatistics & 1D Resolvent).

Sections:
1. 1D anharmonic oscillator (beta=1, H = 0.5 p^2 + 0.5 x^2 + 0.25 x^4):
   - K=2, K=3 scalar `rel_entr` vs `MatKMS(GR4/5)` vs `QICS OpPerspecEpi`
   - K=2 + 2-step resolvent closure (mu=2.0, `OpPerspecEpi`, R_1..R_4 bracketing ED)
   - Toy Yukawa 6x6 ED verifying zero Yukawa contamination (<= 1e-15) & unitary realification
2. Quantum BMFA higher-moment tracking & negative control:
   - N=1..64 singlet 1-MQM flattening of <(1/N) Tr(P_tilde^(2k))>^(1/(2k))
   - N=1 quartic oscillator BMFA failure negative control (WKB gamma=0.75, delta > 1)
   - Interacting large-N planar 1-MQM (g_eff=0.25, 1.0): Level-1 MatKMS(GR5) + Res(1,2)
     width narrowing & Level-2 concave-chord certified x_2^(1/2), x_4^(1/4), x_6^(1/6)
3. Open-index gauge KMS failure on free 1-MQM (g=0, beta=1) vs connected single-trace saturation.
4. Finite-N gauge singlet trichotomy (D=1 vs D=2 vs D>=3):
   - SymPy N=2,3 U(N) Vandermonde radial pole cancellation (`has_pole == 0`)
   - SU(2) N=2 (g=0.25, 1.0) ED + 3x3 localized Schmudgen KMS (`GR5` & `QICS`) showing
     both fermionic (1^2) and unphysical bosonic Neumann (2) branches survive
   - D=2, N=2 SU(2) SymPy exact inverse metric A, R_g = 6/(u+v), V_pot, Howe Casimir,
     Weyl limit-point threshold D >= 3, D_u- & SO(2)-invariant non-Friedrichs counterexample
     f_alpha = log(Delta_2/(u+v)^2) + alpha, diagonal hyperspherical metric A_{(R,rho,theta)},
     and full Howe gl_2(R) = R D_u (+) sl_2(R) exclusion.
"""

import math
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import eigh
import cvxpy as cp
import sympy as sp

import kms_common as kc


# ---------------------------------------------------------------------------
# Exact Normal-Ordered 1D Heisenberg Algebra Engine ([x, p] = i)
# ---------------------------------------------------------------------------

def _poly_add(p1, p2, scale=1.0):
    out = dict(p1)
    for k, v in p2.items():
        nv = out.get(k, 0.0 + 0.0j) + scale * v
        if abs(nv) < 1e-14:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def _poly_mul_xp_atom(a1, b1, a2, b2):
    """Normal-order x^{a1} p^{b1} x^{a2} p^{b2} using [p, x] = -i."""
    # p^{b1} x^{a2} = sum_{k=0}^{min(b1,a2)} k! C(b1,k) C(a2,k) (-i)^k x^{a2-k} p^{b1-k}
    out = {}
    lim = min(b1, a2)
    for k in range(lim + 1):
        coeff = math.factorial(k) * math.comb(b1, k) * math.comb(a2, k) * ((-1j) ** k)
        key = (a1 + a2 - k, b1 + b2 - k)
        out[key] = out.get(key, 0.0 + 0.0j) + coeff
    return out


def _poly_mul(p1, p2):
    out = {}
    for (a1, b1), v1 in p1.items():
        for (a2, b2), v2 in p2.items():
            prod = _poly_mul_xp_atom(a1, b1, a2, b2)
            for k, vp in prod.items():
                nv = out.get(k, 0.0 + 0.0j) + v1 * v2 * vp
                if abs(nv) < 1e-14:
                    out.pop(k, None)
                else:
                    out[k] = nv
    return out


def _poly_comm(p1, p2):
    return _poly_add(_poly_mul(p1, p2), _poly_mul(p2, p1), scale=-1.0)


def _poly_adj(p):
    """Adjoint of sum c_{a,b} x^a p^b = sum conj(c_{a,b}) p^b x^a normal-ordered."""
    out = {}
    for (a, b), v in p.items():
        term = _poly_mul_xp_atom(0, b, a, 0)
        for k, vt in term.items():
            nv = out.get(k, 0.0 + 0.0j) + np.conj(v) * vt
            if abs(nv) < 1e-14:
                out.pop(k, None)
            else:
                out[k] = nv
    return out


def _hermitian_monomial_realified(a, b):
    """Return realified operator O_{a,b} = i^b * (x^a p^b + p^b x^a) / 2.

    Under time reversal T(x) = x, T(p) = -p, Hermitian Sym(x^a p^b) has T-sign (-1)^b,
    so multiplying by i^b (i.e. i for odd b, 1 for even b -> we use i^(b % 2) so all
    products have real expectations in thermal equilibrium!).
    """
    raw = _poly_add({(a, b): 0.5 + 0.0j}, _poly_mul_xp_atom(0, b, a, 0), scale=0.5)
    factor = 1j if (b % 2 == 1) else 1.0
    return {k: factor * v for k, v in raw.items()}


def _build_1d_anharmonic_kms_system(K, g=0.25):
    """Build exact real-valued linear moment system for H = 0.5 p^2 + 0.5 x^2 + g x^4.

    Uses parity-split realified operator blocks:
      - Even sector: {O_{a,b} : a + b <= K, (a+b) even}
      - Odd  sector: {O_{a,b} : a + b <= K, (a+b) odd}
    Returns canonical variable list (real expectations r_{a,b} = <i^(b%2) (x^a p^b + p^b x^a)/2>
    with a+b even), stationarity linear equalities, and exact affine matrices (A, B, C)
    for both sectors.
    """
    H = {(0, 2): 0.5 + 0.0j, (2, 0): 0.5 + 0.0j, (4, 0): float(g) + 0.0j}

    even_ops = []
    odd_ops = []
    for deg in range(K + 1):
        for b in range(deg + 1):
            a = deg - b
            op = _hermitian_monomial_realified(a, b)
            if deg % 2 == 0:
                even_ops.append(((a, b), op))
            else:
                odd_ops.append(((a, b), op))

    # Collect all monomials (a, b) appearing in A, B, C of both sectors, plus [H, O_i^dag O_j]
    blocks_raw = {}
    max_deg_seen = 0
    for name, ops in [("even", even_ops), ("odd", odd_ops)]:
        d = len(ops)
        A_p = [[None] * d for _ in range(d)]
        B_p = [[None] * d for _ in range(d)]
        C_p = [[None] * d for _ in range(d)]
        for i in range(d):
            Oi_adj = _poly_adj(ops[i][1])
            for j in range(d):
                Oj = ops[j][1]
                A_p[i][j] = _poly_mul(Oi_adj, Oj)
                B_p[i][j] = _poly_mul(Oj, Oi_adj)
                C_p[i][j] = _poly_mul(Oi_adj, _poly_comm(H, Oj))
                for P in (A_p[i][j], B_p[i][j], C_p[i][j]):
                    for a, b in P:
                        if a + b > max_deg_seen:
                            max_deg_seen = a + b
        blocks_raw[name] = (ops, A_p, B_p, C_p)

    # Canonical real basis: m_{a,b} = Re <i^(b%2) x^a p^b> where a + b is even.
    # Actually use Hermitian symmetrized real expectations:
    # For any normal-ordered x^a p^b (a+b even):
    #   <x^a p^b> = <Sym(x^a p^b)> + lower-order commutator terms!
    # Under T: <Sym(x^a p^b)> is REAL for even b and PURELY IMAGINARY (hence ZERO for T-even thermal state!!).
    # Wait: verify! Sym(x^a p^b) is Hermitian with T-sign (-1)^b.
    # For a T-invariant state, <O> = conj(<T O T^-1>) = (-1)^b conj(<O>) = (-1)^b <O>.
    # Thus for ODD b, <Sym(x^a p^b)> == 0 IDENTICALLY!!
    # So the ONLY nonzero canonical expectations are s_{a,b} = <Sym(x^a p^b)> with BOTH a even AND b even!!
    # Let's express EVERY normal-ordered x^a p^b (a+b even) recursively in terms of {Sym(x^r p^s) : r even, s even}!
    # Sym(x^a p^b) = 0.5 (x^a p^b + p^b x^a) = x^a p^b + 0.5 [p^b, x^a]
    # => x^a p^b = Sym(x^a p^b) - 0.5 * (lower order terms in [p^b, x^a]).
    sym_cache = {}

    def expand_to_even_sym(a, b):
        """Return dict {(r, s): complex coeff} expressing <x^a p^b> in terms of
        T-even parity-even variables s_{r,s} = <Sym(x^r p^s)> (r even, s even).
        """
        if (a + b) % 2 == 1:
            return {}
        if (a, b) in sym_cache:
            return sym_cache[(a, b)]
        # p^b x^a - x^a p^b = sum_{k=1}^{min(a,b)} k! C(b,k) C(a,k) (-i)^k x^{a-k} p^{b-k}
        res = {}
        if (a % 2 == 0) and (b % 2 == 0):
            res[(a, b)] = 1.0 + 0.0j
        lim = min(a, b)
        for k in range(1, lim + 1):
            c = -0.5 * math.factorial(k) * math.comb(b, k) * math.comb(a, k) * ((-1j) ** k)
            sub = expand_to_even_sym(a - k, b - k)
            for key, val in sub.items():
                nv = res.get(key, 0.0 + 0.0j) + c * val
                if abs(nv) < 1e-14:
                    res.pop(key, None)
                else:
                    res[key] = nv
        sym_cache[(a, b)] = res
        return res

    def eval_poly_to_vars(poly):
        out = {}
        for (a, b), coeff in poly.items():
            if (a + b) % 2 == 1:
                continue
            sub = expand_to_even_sym(a, b)
            for key, val in sub.items():
                nv = out.get(key, 0.0 + 0.0j) + coeff * val
                if abs(nv) < 1e-13:
                    out.pop(key, None)
                else:
                    out[key] = nv
        # Verify purely real
        real_out = {}
        for key, val in out.items():
            if abs(val.imag) > 1e-10:
                raise RuntimeError(f"Non-real expectation coeff {val} for key {key}")
            if abs(val.real) > 1e-13:
                real_out[key] = float(val.real)
        return real_out

    # Collect all canonical variables s_{r,s} needed
    var_keys = set()
    blocks_aff = {}
    for name in ("even", "odd"):
        ops, A_p, B_p, C_p = blocks_raw[name]
        d = len(ops)
        A_e = [[eval_poly_to_vars(A_p[i][j]) for j in range(d)] for i in range(d)]
        B_e = [[eval_poly_to_vars(B_p[i][j]) for j in range(d)] for i in range(d)]
        C_e = [[eval_poly_to_vars(C_p[i][j]) for j in range(d)] for i in range(d)]
        for M_e in (A_e, B_e, C_e):
            for row in M_e:
                for entry in row:
                    var_keys.update(entry.keys())
        blocks_aff[name] = (d, A_e, B_e, C_e)

    # Generate exact stationarity equalities <[H, Sym(x^a p^b)]> = 0 for all a+b even, b odd,
    # whose expanded terms lie completely inside var_keys!
    eq_rows_dict = []
    # Also add C_{ij} - C_{ji} = 0 (automatically implied by stationarity, included explicitly)
    for name in ("even", "odd"):
        d, _, _, C_e = blocks_aff[name]
        for i in range(d):
            for j in range(i + 1, d):
                diff = dict(C_e[i][j])
                for k, v in C_e[j][i].items():
                    diff[k] = diff.get(k, 0.0) - v
                diff = {k: v for k, v in diff.items() if abs(v) > 1e-12}
                if diff:
                    eq_rows_dict.append(diff)

    for deg in range(2, max_deg_seen + 2, 2):
        for b in range(1, deg, 2):
            a = deg - b
            comm = _poly_comm(H, _hermitian_monomial_realified(a, b))
            # Note _hermitian_monomial_realified has factor i for odd b; [H, i Sym] is Hermitian T-even!
            expr = eval_poly_to_vars(comm)
            if expr and set(expr.keys()).issubset(var_keys):
                eq_rows_dict.append(expr)

    # Remove (0,0) = 1 as fixed constant; remaining sorted keys are free decision variables
    var_keys.discard((0, 0))
    var_list = sorted(var_keys, key=lambda rs: (rs[0] + rs[1], rs[1]))
    var_idx = {k: idx for idx, k in enumerate(var_list)}
    n_vars = len(var_list)

    # Deduplicate linear equations via SVD / QR row reduction
    if eq_rows_dict:
        raw_A = np.zeros((len(eq_rows_dict), n_vars), dtype=np.float64)
        raw_b = np.zeros(len(eq_rows_dict), dtype=np.float64)
        for r_idx, expr in enumerate(eq_rows_dict):
            for k, v in expr.items():
                if k == (0, 0):
                    raw_b[r_idx] -= v
                else:
                    raw_A[r_idx, var_idx[k]] += v
        # Keep linearly independent rows using pivoted QR / SVD
        aug = np.hstack([raw_A, raw_b[:, None]])
        keep_A = []
        keep_b = []
        basis = []
        for r_idx in range(aug.shape[0]):
            row = aug[r_idx].copy()
            norm0 = float(np.linalg.norm(row))
            if norm0 < 1e-12:
                continue
            v = row / norm0
            for q in basis:
                v = v - float(np.dot(v, q)) * q
            if float(np.linalg.norm(v)) > 1e-10:
                basis.append(v / float(np.linalg.norm(v)))
                keep_A.append(raw_A[r_idx])
                keep_b.append(raw_b[r_idx])
        eq_A = np.vstack(keep_A) if keep_A else np.zeros((0, n_vars))
        eq_b = np.asarray(keep_b, dtype=np.float64) if keep_b else np.zeros(0)
    else:
        eq_A = np.zeros((0, n_vars))
        eq_b = np.zeros(0)

    def _compile_block(d, M_e):
        M0 = np.zeros((d, d), dtype=np.float64)
        Md = {}
        for i in range(d):
            for j in range(d):
                for k, v in M_e[i][j].items():
                    if k == (0, 0):
                        M0[i, j] += v
                    else:
                        idx = var_idx[k]
                        if idx not in Md:
                            Md[idx] = np.zeros((d, d), dtype=np.float64)
                        Md[idx][i, j] += v
        M0 = 0.5 * (M0 + M0.T)
        Md = {idx: 0.5 * (M + M.T) for idx, M in Md.items()}
        return M0, Md

    compiled = {}
    for name in ("even", "odd"):
        d, A_e, B_e, C_e = blocks_aff[name]
        compiled[name] = {
            "dim": d,
            "A": _compile_block(d, A_e),
            "B": _compile_block(d, B_e),
            "C": _compile_block(d, C_e),
        }

    return {
        "var_list": var_list,
        "var_idx": var_idx,
        "n_vars": n_vars,
        "eq_A": eq_A,
        "eq_b": eq_b,
        "blocks": compiled,
    }


def _solve_1d_anharmonic_cvxpy(sys_data, beta, mode="matkms", gr_m=5, obj_map=None, sense="min"):
    """Solve 1D anharmonic KMS relaxation with CVXPY (scalar rel_entr or MatKMS(GR_m))."""
    x = cp.Variable(sys_data["n_vars"])
    constraints = []
    if sys_data["eq_A"].shape[0] > 0:
        constraints.append(sys_data["eq_A"] @ x == sys_data["eq_b"])

    def _build_mat(M0, Md):
        expr = M0
        for idx, Mi in Md.items():
            expr = expr + x[idx] * Mi
        return expr

    for name in ("even", "odd"):
        blk = sys_data["blocks"][name]
        A = _build_mat(*blk["A"])
        B = _build_mat(*blk["B"])
        C = _build_mat(*blk["C"])
        if mode == "matkms":
            constraints.extend(kc.add_matkms_gr_constraints(A, B, C, beta, m=gr_m))
        elif mode == "scalar":
            # Scalar KMS only: PSD of A, B + scalar rel_entr on basis vectors e_i and pairs (e_i +- e_j)
            constraints.extend([A >> 0, B >> 0])
            d = blk["dim"]
            for i in range(d):
                constraints.append(beta * C[i, i] >= cp.rel_entr(A[i, i], B[i, i]))
                for j in range(i + 1, d):
                    for sgn in (1.0, -1.0):
                        a_v = A[i, i] + A[j, j] + 2.0 * sgn * A[i, j]
                        b_v = B[i, i] + B[j, j] + 2.0 * sgn * B[i, j]
                        c_v = C[i, i] + C[j, j] + 2.0 * sgn * C[i, j]
                        constraints.append(beta * c_v >= cp.rel_entr(a_v, b_v))
        else:
            raise ValueError(f"Unknown mode {mode!r}")

    obj_expr = 0.0
    for key, coeff in obj_map.items():
        if key == (0, 0):
            obj_expr = obj_expr + float(coeff)
        else:
            obj_expr = obj_expr + float(coeff) * x[sys_data["var_idx"][key]]
    prob = cp.Problem(cp.Minimize(obj_expr) if sense == "min" else cp.Maximize(obj_expr), constraints)
    return kc.solve_cvxpy_clarabel(prob, tol=1e-8, max_iter=500)


def _solve_1d_anharmonic_qics(sys_data, beta, obj_map, sense="min", add_resolvent_mu=None):
    """Exact QICS OpPerspecEpi solver for 1D anharmonic oscillator, optionally coupled
    to the 6x6 2-step resolvent KMS block {x, p_tilde, y_1, z_1_tilde, y_2, z_2_tilde}.
    """
    n_base = sys_data["n_vars"]
    use_res = add_resolvent_mu is not None
    # Extra variables if 2-step resolvent: R1, R2, R3, R4, Q1, Q2, Q3, Q4 (8 vars)
    n_total = n_base + (8 if use_res else 0)
    qb = kc.QicsProblemBuilder(n_total)

    for r_idx in range(sys_data["eq_A"].shape[0]):
        row = {j: float(sys_data["eq_A"][r_idx, j]) for j in range(n_base) if abs(sys_data["eq_A"][r_idx, j]) > 1e-13}
        qb.add_eq(row, float(sys_data["eq_b"][r_idx]))

    block_names = ("even",) if use_res else ("even", "odd")
    for name in block_names:
        blk = sys_data["blocks"][name]
        qb.add_matkms(beta, blk["A"][0], blk["A"][1], blk["B"][0], blk["B"][1], blk["C"][0], blk["C"][1])

    res_idx = {}
    if use_res:
        mu = float(add_resolvent_mu)
        mu2 = mu * mu
        # Rescaled decision variables: R_tilde_p = mu^{2p} R_p, Q_tilde_p = mu^{2p} Q_p (all O(1)!)
        idx_R = [n_base + k for k in range(4)]      # R_tilde_1..4
        idx_Q = [n_base + 4 + k for k in range(4)]  # Q_tilde_1..4
        res_idx = {"R1": (idx_R[0], mu2 ** (-1)), "R2": (idx_R[1], mu2 ** (-2)), "R3": (idx_R[2], mu2 ** (-3)), "R4": (idx_R[3], mu2 ** (-4))}
        idx_x2 = sys_data["var_idx"][(2, 0)]
        idx_p2 = sys_data["var_idx"][(0, 2)]

        # Balanced diagonal congruence matched to typical resolvent scale s_res = 0.75 * mu^2
        # (yields [1, 3, 9, 1, 1.5, 4.5] at mu = 2.0, keeping all QICS solves strictly optimal at 1e-8).
        s_res = 0.75 * mu2
        scale_d = [1.0, s_res, s_res ** 2, 1.0, 0.5 * s_res, 0.5 * (s_res ** 2)]
        A0 = np.zeros((6, 6))
        B0 = np.zeros((6, 6))
        C0 = np.zeros((6, 6))
        Ad, Bd, Cd = {}, {}, {}

        def _add_term(M0, Md, i, j, term_list):
            """term_list: list of (var_index_or_None, coeff)."""
            sc = scale_d[i] * scale_d[j]
            for vi, c in term_list:
                cs = c * sc
                if vi is None:
                    M0[i, j] += cs
                    if i != j:
                        M0[j, i] += cs
                else:
                    if vi not in Md:
                        Md[vi] = np.zeros((6, 6))
                    Md[vi][i, j] += cs
                    if i != j:
                        Md[vi][j, i] += cs

        def _R_terms(p):
            if p == 0:
                return [(idx_x2, 1.0)]
            return [(idx_R[p - 1], mu2 ** (-p))]

        def _Q_terms(p):
            if p == 0:
                return [(None, 0.5)]
            return [(idx_Q[p - 1], mu2 ** (-p))]

        def _w2_R_terms(p):
            if p == 0:
                return [(idx_p2, 1.0)]
            return _R_terms(p - 1) + [(vi, -mu2 * c) for vi, c in _R_terms(p)]

        def _w2_Q_terms(p):
            if p == 0:
                # C_{p,p} = 0.5 * <V''(x)> = 0.5 * (1 + 3 x^2) for g=0.25
                return [(None, 0.5), (idx_x2, 1.5)]
            return _Q_terms(p - 1) + [(vi, -mu2 * c) for vi, c in _Q_terms(p)]

        for a in range(3):
            for b in range(a, 3):
                # (e_a, e_b)
                _add_term(A0, Ad, a, b, _R_terms(a + b))
                _add_term(B0, Bd, a, b, _R_terms(a + b))
                _add_term(C0, Cd, a, b, _Q_terms(a + b))
                # (o_a, o_b)
                _add_term(A0, Ad, 3 + a, 3 + b, _w2_R_terms(a + b))
                _add_term(B0, Bd, 3 + a, 3 + b, _w2_R_terms(a + b))
                _add_term(C0, Cd, 3 + a, 3 + b, _w2_Q_terms(a + b))
        for a in range(3):
            for b in range(3):
                # (e_a, o_b)
                neg_q = [(vi, -c) for vi, c in _Q_terms(a + b)]
                pos_q = _Q_terms(a + b)
                neg_w2r = [(vi, -c) for vi, c in _w2_R_terms(a + b)]
                _add_term(A0, Ad, a, 3 + b, neg_q)
                _add_term(B0, Bd, a, 3 + b, pos_q)
                _add_term(C0, Cd, a, 3 + b, neg_w2r)

        qb.add_matkms(beta, A0, Ad, B0, Bd, C0, Cd)

    obj_c = {}
    offset = 0.0
    for key, coeff in obj_map.items():
        if key == (0, 0):
            offset += float(coeff)
        elif isinstance(key, str):
            r_vi, r_sc = res_idx[key]
            obj_c[r_vi] = obj_c.get(r_vi, 0.0) + float(coeff) * r_sc
        else:
            vi = sys_data["var_idx"][key]
            obj_c[vi] = obj_c.get(vi, 0.0) + float(coeff)

    val, _, info = qb.solve(obj_c, sense=sense, offset=offset, tol_gap=1e-8, tol_feas=1e-8, max_iter=200)
    return val, info


def run_anharmonic_1d_and_yukawa():
    beta = 1.0
    g = 0.25
    # 1) Exact diagonalization of 1D anharmonic oscillator
    n_f = 80
    a_op = np.diag(np.sqrt(np.arange(1, n_f, dtype=np.float64)), 1)
    x_op = (a_op + a_op.T) / math.sqrt(2.0)
    p_op = 1j * (a_op.T - a_op) / math.sqrt(2.0)
    x2_op = x_op @ x_op
    p2_op = (p_op @ p_op).real
    x4_op = x2_op @ x2_op
    H_op = 0.5 * p2_op + 0.5 * x2_op + g * x4_op
    ev, U = eigh(H_op)
    w = np.exp(-beta * (ev - ev[0]))
    w /= np.sum(w)
    ed_H = float(np.dot(w, ev))
    ed_x2 = float(np.dot(w, np.diag(U.T @ x2_op @ U)))
    ed_p2 = float(np.dot(w, np.diag(U.T @ p2_op @ U)))
    ed_x4 = float(np.dot(w, np.diag(U.T @ x4_op @ U)))

    # Spectral moments & exact resolvents R_1..R_4 at mu = 2.0
    m_c = 50
    ev_c = ev[:m_c]
    w_c = np.exp(-beta * (ev_c - ev_c[0]))
    w_c /= np.sum(w_c)
    X_eig = U[:, :m_c].T @ x_op @ U[:, :m_c]
    X2_mat = X_eig ** 2
    dE = ev_c[None, :] - ev_c[:, None]
    W_spec = w_c[:, None] * X2_mat
    mu_res = 2.0
    ed_R = {
        f"R{p}": float(np.sum(W_spec / ((dE ** 2 + mu_res ** 2) ** p)))
        for p in range(1, 5)
    }

    # Exact real-time C(t) and -G^R(t) at t=0.2, 0.6, 1.0 + exact moments M0, M2, M4, M6
    ed_M_even = [float(np.sum(W_spec * (dE ** (2 * k)))) for k in range(4)]
    sos_exact_bench = {}
    for t_val in (0.2, 0.6, 1.0):
        c_true = float(np.sum(W_spec * np.cos(dE * t_val)))
        gr_true = float(2.0 * np.sum(W_spec * np.sin(dE * t_val)))
        sos_m2 = kc.solve_continuous_sos_sk(
            "C", t_val, [(m, m) for m in ed_M_even[:3]], u_max=64.0, n_segments=4, poly_deg=10
        )
        sos_m3 = kc.solve_continuous_sos_sk(
            "C", t_val, [(m, m) for m in ed_M_even[:4]], u_max=64.0, n_segments=4, poly_deg=10
        )
        sos_exact_bench[f"t={t_val:.1f}"] = {
            "C_ed": c_true,
            "neg_GR_ed": gr_true,
            "M2_moment_bounds": sos_m2["moment_bounds"],
            "M2_lower": sos_m2["lower"],
            "M2_upper": sos_m2["upper"],
            "M2_width": sos_m2["width"],
            "M2_lower_cert": sos_m2["lower_cert"],
            "M2_upper_cert": sos_m2["upper_cert"],
            "M3_moment_bounds": sos_m3["moment_bounds"],
            "M3_lower": sos_m3["lower"],
            "M3_upper": sos_m3["upper"],
            "M3_width": sos_m3["width"],
            "M3_lower_cert": sos_m3["lower_cert"],
            "M3_upper_cert": sos_m3["upper_cert"],
        }

    # 2) K=2 & K=3 scalar rel_entr vs MatKMS(GR4/5) vs QICS OpPerspecEpi
    sys_k2 = _build_1d_anharmonic_kms_system(2, g=g)
    sys_k3 = _build_1d_anharmonic_kms_system(3, g=g)
    obj_x2 = {(2, 0): 1.0}
    obj_H = {(0, 2): 0.5, (2, 0): 0.5, (4, 0): g}

    k2_scalar_x2 = [
        _solve_1d_anharmonic_cvxpy(sys_k2, beta, mode="scalar", obj_map=obj_x2, sense="min"),
        _solve_1d_anharmonic_cvxpy(sys_k2, beta, mode="scalar", obj_map=obj_x2, sense="max"),
    ]
    k2_gr4_x2 = [
        _solve_1d_anharmonic_cvxpy(sys_k2, beta, mode="matkms", gr_m=4, obj_map=obj_x2, sense="min"),
        _solve_1d_anharmonic_cvxpy(sys_k2, beta, mode="matkms", gr_m=4, obj_map=obj_x2, sense="max"),
    ]
    k2_gr5_x2 = [
        _solve_1d_anharmonic_cvxpy(sys_k2, beta, mode="matkms", gr_m=5, obj_map=obj_x2, sense="min"),
        _solve_1d_anharmonic_cvxpy(sys_k2, beta, mode="matkms", gr_m=5, obj_map=obj_x2, sense="max"),
    ]
    k2_gr4_H = [
        _solve_1d_anharmonic_cvxpy(sys_k2, beta, mode="matkms", gr_m=4, obj_map=obj_H, sense="min"),
        _solve_1d_anharmonic_cvxpy(sys_k2, beta, mode="matkms", gr_m=4, obj_map=obj_H, sense="max"),
    ]
    k2_qics_x2_min, info_k2_min = _solve_1d_anharmonic_qics(sys_k2, beta, obj_x2, sense="min")
    k2_qics_x2_max, info_k2_max = _solve_1d_anharmonic_qics(sys_k2, beta, obj_x2, sense="max")
    k2_qics_H_min, _ = _solve_1d_anharmonic_qics(sys_k2, beta, obj_H, sense="min")
    k2_qics_H_max, _ = _solve_1d_anharmonic_qics(sys_k2, beta, obj_H, sense="max")

    k3_scalar_x2 = [
        _solve_1d_anharmonic_cvxpy(sys_k3, beta, mode="scalar", obj_map=obj_x2, sense="min"),
        _solve_1d_anharmonic_cvxpy(sys_k3, beta, mode="scalar", obj_map=obj_x2, sense="max"),
    ]
    k3_gr4_x2 = [
        _solve_1d_anharmonic_cvxpy(sys_k3, beta, mode="matkms", gr_m=4, obj_map=obj_x2, sense="min"),
        _solve_1d_anharmonic_cvxpy(sys_k3, beta, mode="matkms", gr_m=4, obj_map=obj_x2, sense="max"),
    ]
    k3_gr5_x2 = [
        _solve_1d_anharmonic_cvxpy(sys_k3, beta, mode="matkms", gr_m=5, obj_map=obj_x2, sense="min"),
        _solve_1d_anharmonic_cvxpy(sys_k3, beta, mode="matkms", gr_m=5, obj_map=obj_x2, sense="max"),
    ]
    k3_gr5_H = [
        _solve_1d_anharmonic_cvxpy(sys_k3, beta, mode="matkms", gr_m=5, obj_map=obj_H, sense="min"),
        _solve_1d_anharmonic_cvxpy(sys_k3, beta, mode="matkms", gr_m=5, obj_map=obj_H, sense="max"),
    ]

    # 3) K=2 + 2-step resolvent closure (mu = 2.0, QICS OpPerspecEpi)
    res_x2_min, _ = _solve_1d_anharmonic_qics(sys_k2, beta, obj_x2, sense="min", add_resolvent_mu=mu_res)
    res_x2_max, _ = _solve_1d_anharmonic_qics(sys_k2, beta, obj_x2, sense="max", add_resolvent_mu=mu_res)
    res_bounds = {}
    for rk in ("R1", "R2", "R3", "R4"):
        r_lo, _ = _solve_1d_anharmonic_qics(sys_k2, beta, {rk: 1.0}, sense="min", add_resolvent_mu=mu_res)
        r_hi, _ = _solve_1d_anharmonic_qics(sys_k2, beta, {rk: 1.0}, sense="max", add_resolvent_mu=mu_res)
        res_bounds[rk] = {
            "ed": ed_R[rk],
            "lower": r_lo,
            "upper": r_hi,
            "brackets_ed": (r_lo <= ed_R[rk] <= r_hi),
        }
    k2_qics_width = k2_qics_x2_max - k2_qics_x2_min
    res_x2_width = res_x2_max - res_x2_min
    narrowing_pct = 100.0 * (1.0 - res_x2_width / k2_qics_width)

    # 4) Toy Yukawa 6x6 ED verifying zero Yukawa contamination (<= 1e-15) & unitary realification
    n_y = 80
    ay = np.diag(np.sqrt(np.arange(1, n_y, dtype=np.float64)), 1)
    xy = (ay + ay.T) / math.sqrt(2.0)
    py = 1j * (ay.T - ay) / math.sqrt(2.0)
    Iy = np.eye(n_y)
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sy = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)
    lam_y = 0.8
    mf = 0.7
    H_yuk = (
        np.kron(0.5 * (py @ py).real + 0.5 * (xy @ xy) + g * (xy @ xy @ xy @ xy), I2)
        + mf * np.kron(Iy, sz)
        + lam_y * np.kron(xy, sx)
    )
    ev_y, U_y = eigh(H_yuk)
    wy = np.exp(-beta * (ev_y - ev_y[0]))
    wy /= np.sum(wy)
    rho_y = U_y @ np.diag(wy) @ U_y.conj().T

    ops_6 = [
        np.kron(xy, I2),
        np.kron(py, I2),
        np.kron(Iy, sx),
        np.kron(Iy, sy),
        np.kron(Iy, sz),
        np.kron(xy, sx),
    ]
    tr_signs_6 = [1, -1, 1, -1, 1, 1]
    A6 = np.zeros((6, 6), dtype=np.complex128)
    B6 = np.zeros((6, 6), dtype=np.complex128)
    C6 = np.zeros((6, 6), dtype=np.complex128)
    for i in range(6):
        Oi_d = ops_6[i].conj().T
        for j in range(6):
            Oj = ops_6[j]
            A6[i, j] = np.trace(rho_y @ Oi_d @ Oj)
            B6[i, j] = np.trace(rho_y @ Oj @ Oi_d)
            C6[i, j] = np.trace(rho_y @ Oi_d @ (H_yuk @ Oj - Oj @ H_yuk))

    Ar6, Br6, Cr6, max_imag_6 = kc.realify_hermitian_blocks(A6, B6, C6, tr_signs_6)
    # Exact operator perspective P_{-log}(Ar6, Br6) = A^{1/2} log(A^{1/2} B^{-1} A^{1/2}) A^{1/2}
    ea, Va = eigh(Ar6)
    Asq = Va @ np.diag(np.sqrt(ea)) @ Va.T
    eb, Vb = eigh(Br6)
    Binv = Vb @ np.diag(1.0 / eb) @ Vb.T
    M_inner = 0.5 * (Asq @ Binv @ Asq + (Asq @ Binv @ Asq).T)
    em, Vm = eigh(M_inner)
    P_log_6 = Asq @ (Vm @ np.diag(np.log(em)) @ Vm.T) @ Asq
    kms_gap_6 = float(np.min(eigh(beta * Cr6 - P_log_6, eigvals_only=True)))

    # Zero Yukawa contamination check: C_{p,p} == 0.5 * (1 + 3 <x^2>) despite lam_y = 0.8!
    yuk_x2 = float(np.real(A6[0, 0]))
    yuk_Cpp = float(np.real(C6[1, 1]))
    yuk_pred_Cpp = 0.5 * (1.0 + 3.0 * yuk_x2)
    yuk_contamination = abs(yuk_Cpp - yuk_pred_Cpp)
    yuk_x2_shift = abs(yuk_x2 - ed_x2)

    return {
        "ed": {"x2": ed_x2, "p2": ed_p2, "x4": ed_x4, "H": ed_H, "resolvents_mu2": ed_R},
        "K2": {
            "scalar_x2": k2_scalar_x2,
            "gr4_x2": k2_gr4_x2,
            "gr5_x2": k2_gr5_x2,
            "gr4_H": k2_gr4_H,
            "qics_x2": [k2_qics_x2_min, k2_qics_x2_max],
            "qics_H": [k2_qics_H_min, k2_qics_H_max],
            "qics_status_min": info_k2_min["sol_status"],
            "qics_status_max": info_k2_max["sol_status"],
        },
        "K3": {
            "scalar_x2": k3_scalar_x2,
            "gr4_x2": k3_gr4_x2,
            "gr5_x2": k3_gr5_x2,
            "gr5_H": k3_gr5_H,
        },
        "resolvent_2step_mu2": {
            "qics_x2": [res_x2_min, res_x2_max],
            "width_before": k2_qics_width,
            "width_after": res_x2_width,
            "width_narrowing_pct": narrowing_pct,
            "R_bounds": res_bounds,
        },
        "continuous_sos_1d_bench": sos_exact_bench,
        "toy_yukawa_6x6": {
            "lam_y": lam_y,
            "x2_yukawa": yuk_x2,
            "x2_shift_from_free_boson": yuk_x2_shift,
            "C_pp_ed": yuk_Cpp,
            "C_pp_bosonic_formula": yuk_pred_Cpp,
            "yukawa_contamination": yuk_contamination,
            "realification_max_imag": max_imag_6,
            "kms_min_eig": kms_gap_6,
        },
    }


# ---------------------------------------------------------------------------
# 2. Quantum BMFA Higher-Moment Tracking & Interacting Large-N Planar 1-MQM
# ---------------------------------------------------------------------------

def _solve_planar_1mqm_level1(g_eff, beta=1.0, with_res=False, mu_res=2.0, m_gr=5):
    """Large-N planar 1-MQM Level 1: H = N Tr(0.5 P^2 + 0.5 X^2 + g_eff X^4).

    Variables: t2, t4, p2 (virial: p2 = t2 + 4 g_eff t4), t4 >= t2^2 (2x2 Hankel [[1,t2],[t2,t4]] >> 0).
    Odd 2x2 KMS on {X, P_tilde}: C_{XX} = 1/2, C_{PP} = 1/2 + 4 g_eff t2, C_{XP} = -p2.
    Optional 6x6 2-step resolvent closure `Res(1,2)` at `mu_res` sharing (t2, p2, C_{PP}).
    """
    t2 = cp.Variable(nonneg=True)
    t4 = cp.Variable(nonneg=True)
    p2 = t2 + 4.0 * g_eff * t4
    H_expr = 0.5 * p2 + 0.5 * t2 + g_eff * t4
    C_pp = 0.5 + 4.0 * g_eff * t2

    constraints = [cp.bmat([[1.0, t2], [t2, t4]]) >> 0]
    if not with_res:
        A = cp.bmat([[t2, -0.5], [-0.5, p2]])
        B = cp.bmat([[t2, 0.5], [0.5, p2]])
        C = cp.bmat([[0.5, -p2], [-p2, C_pp]])
        constraints.extend(kc.add_matkms_gr_constraints(A, B, C, beta, m=m_gr))
    else:
        mu = float(mu_res)
        mu2 = mu * mu
        # Rescaled variables R_tilde_p = mu^{2p} R_p, Q_tilde_p = mu^{2p} Q_p (all O(1)!)
        Rt = [cp.Variable(nonneg=True) for _ in range(4)]
        Qt = [cp.Variable() for _ in range(4)]
        R_all = [t2] + [Rt[k] * (mu2 ** (-(k + 1))) for k in range(4)]
        Q_all = [0.5] + [Qt[k] * (mu2 ** (-(k + 1))) for k in range(4)]
        w2R = [p2] + [R_all[p - 1] - mu2 * R_all[p] for p in range(1, 5)]
        w2Q = [C_pp] + [Q_all[p - 1] - mu2 * Q_all[p] for p in range(1, 5)]

        scale_d = [1.0, mu2, mu2 ** 2, 1.0, mu, mu ** 3]
        A_rows, B_rows, C_rows = [], [], []
        for i in range(6):
            ar, br, cr = [], [], []
            for j in range(6):
                sc = scale_d[i] * scale_d[j]
                if i < 3 and j < 3:
                    ar.append(sc * R_all[i + j])
                    br.append(sc * R_all[i + j])
                    cr.append(sc * Q_all[i + j])
                elif i >= 3 and j >= 3:
                    ii, jj = i - 3, j - 3
                    ar.append(sc * w2R[ii + jj])
                    br.append(sc * w2R[ii + jj])
                    cr.append(sc * w2Q[ii + jj])
                elif i < 3 and j >= 3:
                    jj = j - 3
                    ar.append(-sc * Q_all[i + jj])
                    br.append(sc * Q_all[i + jj])
                    cr.append(-sc * w2R[i + jj])
                else:
                    ii = i - 3
                    ar.append(-sc * Q_all[ii + j])
                    br.append(sc * Q_all[ii + j])
                    cr.append(-sc * w2R[ii + j])
            A_rows.append(ar)
            B_rows.append(br)
            C_rows.append(cr)
        constraints.extend(
            kc.add_matkms_gr_constraints(cp.bmat(A_rows), cp.bmat(B_rows), cp.bmat(C_rows), beta, m=m_gr)
        )

    out = {}
    for name, expr in [("x2", t2), ("H", H_expr)]:
        lo = kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(expr), constraints), tol=1e-8, max_iter=500)
        hi = kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(expr), constraints), tol=1e-8, max_iter=500)
        out[name] = [lo, hi]
    return out


def _solve_planar_1mqm_level2(g_eff, beta=1.0, m_gr=5):
    """Large-N planar 1-MQM Level 2: 3x3 odd KMS on {X, P_tilde, X^3} + Hankel on {1, X^2, X^4}.

    Planar commutator identities (N -> inf, <Tr X> = 0):
      A_{P, X^3} = -t2, B_{P, X^3} = +t2
      C_{X, X^3} = t2
      C_{P, X^3} = -<X^3 (X + 4 g X^3)> = -(t4 + 4 g t6)
      C_{X^3, X^3} = t4 + (3/2) t2^2  [exact planar double commutator; t2^2 linearized via self-consistent box!]
    """
    # Start from Level 1 t2 box, iterate three times to self-consistency
    l1 = _solve_planar_1mqm_level1(g_eff, beta=beta, with_res=False, m_gr=m_gr)
    t2_lo, t2_hi = l1["x2"]
    for _ in range(3):
        t2 = cp.Variable(nonneg=True)
        t4 = cp.Variable(nonneg=True)
        t6 = cp.Variable(nonneg=True)
        t2_sq = cp.Variable(nonneg=True)
        p2 = t2 + 4.0 * g_eff * t4
        C_pp = 0.5 + 4.0 * g_eff * t2
        C_px3 = -(t4 + 4.0 * g_eff * t6)
        C_x3x3 = t4 + 1.5 * t2_sq

        constraints = [
            t2 >= t2_lo,
            t2 <= t2_hi,
            # Exact convex/concave envelope of t2^2 on [t2_lo, t2_hi]:
            # lower: Schur complement [[1, t2], [t2, t2_sq]] >> 0 (t2_sq >= t2^2)
            # upper: secant chord t2_sq <= (t2_lo + t2_hi) * t2 - t2_lo * t2_hi
            cp.bmat([[1.0, t2], [t2, t2_sq]]) >> 0,
            t2_sq <= (t2_lo + t2_hi) * t2 - t2_lo * t2_hi,
            cp.bmat([[1.0, t2], [t2, t4]]) >> 0,
            cp.bmat([[t2, t4], [t4, t6]]) >> 0,
        ]
        A3 = cp.bmat([
            [t2, -0.5, t4],
            [-0.5, p2, -t2],
            [t4, -t2, t6],
        ])
        B3 = cp.bmat([
            [t2, 0.5, t4],
            [0.5, p2, t2],
            [t4, t2, t6],
        ])
        C3 = cp.bmat([
            [0.5, -p2, t2],
            [-p2, C_pp, C_px3],
            [t2, C_px3, C_x3x3],
        ])
        constraints.extend(kc.add_matkms_gr_constraints(A3, B3, C3, beta, m=m_gr))
        t2_lo_new = kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(t2), constraints), tol=1e-8, max_iter=500)
        t2_hi_new = kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(t2), constraints), tol=1e-8, max_iter=500)
        t2_lo = max(t2_lo, t2_lo_new)
        t2_hi = min(t2_hi, t2_hi_new)

    t4_lo = kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(t4), constraints), tol=1e-8, max_iter=500)
    t4_hi = kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(t4), constraints), tol=1e-8, max_iter=500)
    t6_lo = kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(t6), constraints), tol=1e-8, max_iter=500)
    t6_hi = kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(t6), constraints), tol=1e-8, max_iter=500)

    return {
        "x2": [t2_lo, t2_hi],
        "x4": [t4_lo, t4_hi],
        "x6": [t6_lo, t6_hi],
        "x2_root": [t2_lo ** 0.5, t2_hi ** 0.5],
        "x4_root": [t4_lo ** 0.25, t4_hi ** 0.25],
        "x6_root": [t6_lo ** (1.0 / 6.0), t6_hi ** (1.0 / 6.0)],
    }


def run_bmfa_and_planar_1mqm():
    # 1) N=1..64 singlet 1-MQM flattening (H = Tr(0.5 P^2 + 0.5 X^2 + (g/N) X^4), g=0.25, T=1)
    n_basis = 220
    a = np.diag(np.sqrt(np.arange(1, n_basis, dtype=np.float64)), 1)
    x = (a + a.T) / math.sqrt(2.0)
    p = 1j * (a.T - a) / math.sqrt(2.0)
    x2 = x @ x
    x4 = x2 @ x2
    p2 = (p @ p).real

    singlet_flattening = {}
    canonical_n2_slater = {}
    for N in (1, 2, 4, 8, 16, 32, 64):
        H_1 = 0.5 * p2 + 0.5 * x2 + (0.25 / N) * x4
        ev, U = eigh(H_1)
        if N == 1:
            occ = np.exp(-(ev - ev[0]))
            occ /= np.sum(occ)
        else:
            mu = brentq(
                lambda m: float(np.sum(1.0 / (np.exp(np.clip(ev - m, -500.0, 500.0)) + 1.0))) - N,
                float(ev[0]) - 50.0,
                float(ev[-1]) + 50.0,
            )
            occ = 1.0 / (np.exp(np.clip(ev - mu, -500.0, 500.0)) + 1.0)
        p_roots = []
        x_roots = []
        Pk = np.eye(n_basis)
        Xk = np.eye(n_basis)
        for k in range(1, 7):
            Pk = Pk @ p2
            Xk = Xk @ x2
            mp_2k = float(np.dot(occ, np.diag(U.T @ Pk @ U))) / (N ** (k + 1))
            mx_2k = float(np.dot(occ, np.diag(U.T @ Xk @ U))) / (N ** (k + 1))
            p_roots.append(mp_2k ** (1.0 / (2 * k)))
            x_roots.append(mx_2k ** (1.0 / (2 * k)))
        entry = {
            "P_tilde_roots_k1_6": p_roots,
            "X_tilde_roots_k1_6": x_roots,
            "P_growth_ratio_k6_over_k1": p_roots[-1] / p_roots[0],
            "X_growth_ratio_k6_over_k1": x_roots[-1] / x_roots[0],
        }
        if N == 2:
            # Exact canonical N=2 Slater-determinant 1-particle occupation:
            # sum_{i<j} w_i w_j (A_i + A_j) / Z_2 = sum_i [w_i (S_1 - w_i) / Z_2] A_i
            w_can = np.exp(-(ev - ev[0]))
            s1_can = float(np.sum(w_can))
            s2_can = float(np.sum(w_can ** 2))
            z2_can = 0.5 * (s1_can ** 2 - s2_can)
            occ_can = w_can * (s1_can - w_can) / z2_can
            p2_can = float(np.dot(occ_can, np.diag(U.T @ p2 @ U))) / (N ** 2)
            x2_can = float(np.dot(occ_can, np.diag(U.T @ x2 @ U))) / (N ** 2)
            canonical_n2_slater = {
                "occ_sum": float(np.sum(occ_can)),
                "P_root_k1_canonical_slater": p2_can ** 0.5,
                "P_root_k1_grand_canonical": p_roots[0],
                "X_root_k1_canonical_slater": x2_can ** 0.5,
                "X_root_k1_grand_canonical": x_roots[0],
            }
            entry["canonical_slater_P_root_k1"] = p2_can ** 0.5
            entry["canonical_slater_X_root_k1"] = x2_can ** 0.5
        singlet_flattening[f"N={N}"] = entry

    # 2) N=1 quartic oscillator BMFA failure negative control
    n_q = 140
    aq = np.diag(np.sqrt(np.arange(1, n_q, dtype=np.float64)), 1)
    xq = (aq + aq.T) / math.sqrt(2.0)
    pq = 1j * (aq.T - aq) / math.sqrt(2.0)
    Hq = 0.5 * (pq @ pq).real + 0.5 * (xq @ xq) + 0.25 * (xq @ xq @ xq @ xq)
    evq, Uq = eigh(Hq)
    X_eig = Uq.T @ xq @ Uq
    ls = np.arange(3, 14, 2)
    w0l = evq[ls] - evq[0]
    logm_vals = np.log(X_eig[0, ls] ** 2)
    wkb_rms = {}
    for gamma in (0.50, 0.75, 1.00):
        A_fit = np.column_stack([np.ones_like(w0l), -(w0l ** gamma)])
        coef, _, _, _ = np.linalg.lstsq(A_fit, logm_vals, rcond=None)
        wkb_rms[f"gamma={gamma:.2f}"] = float(np.sqrt(np.mean((logm_vals - A_fit @ coef) ** 2)))

    # Noise-removed M_{2n}^{1/(2n)} with cutoff convergence audit (m_cut=30 vs 36)
    # and band-width convergence audit across band_width in {9, 13, 17, 21}
    def _clean_moments(m_cut, band_width=13):
        ev_c = evq[:m_cut]
        w_c = np.exp(-(ev_c - ev_c[0]))
        w_c /= np.sum(w_c)
        dE = ev_c[None, :] - ev_c[:, None]
        idx = np.arange(m_cut)
        band = np.abs(idx[:, None] - idx[None, :]) <= int(band_width)
        X_c = np.where(band & (np.abs(X_eig[:m_cut, :m_cut]) > 1e-10), X_eig[:m_cut, :m_cut] ** 2, 0.0)
        W_mat = w_c[:, None] * X_c
        r_vals = [float(np.sum(W_mat * (dE ** (2 * n)))) ** (1.0 / (2 * n)) for n in range(1, 14)]
        deltas = [float(np.log(r_vals[i] / r_vals[i - 1]) / np.log((i + 1.0) / i)) for i in range(1, len(r_vals))]
        return r_vals, deltas

    r30, d30 = _clean_moments(30, band_width=13)
    r36, d36 = _clean_moments(36, band_width=13)
    max_cut_diff = float(np.max(np.abs(np.array(r30) - np.array(r36))))
    band_width_conv = {}
    for bw in (9, 13, 17, 21):
        r_bw, d_bw = _clean_moments(36, band_width=bw)
        band_width_conv[f"band={bw}"] = {
            "band_width": int(bw),
            "r_n13": float(r_bw[-1]),
            "delta_n12": float(d_bw[10]),
            "delta_n13": float(d_bw[11]),
        }
    bw_d13_spread_13_to_21 = abs(
        band_width_conv["band=21"]["delta_n13"] - band_width_conv["band=13"]["delta_n13"]
    )
    bw_d13_spread_17_to_21 = abs(
        band_width_conv["band=21"]["delta_n13"] - band_width_conv["band=17"]["delta_n13"]
    )

    # 3) Interacting large-N planar 1-MQM (g_eff = 0.25, 1.0)
    planar_results = {}
    for g_eff in (0.25, 1.0):
        l1 = _solve_planar_1mqm_level1(g_eff, beta=1.0, with_res=False, m_gr=5)
        l1_res = _solve_planar_1mqm_level1(g_eff, beta=1.0, with_res=True, mu_res=2.0, m_gr=5)
        l2 = _solve_planar_1mqm_level2(g_eff, beta=1.0, m_gr=5)
        w_before = l1["x2"][1] - l1["x2"][0]
        w_after = l1_res["x2"][1] - l1_res["x2"][0]
        narrow_pct = 100.0 * (1.0 - w_after / w_before)
        planar_results[f"g={g_eff:.2f}"] = {
            "level1_x2": l1["x2"],
            "level1_H": l1["H"],
            "level1_res12_x2": l1_res["x2"],
            "level1_res12_H": l1_res["H"],
            "res12_x2_narrowing_pct": narrow_pct,
            "level2_concave_certified": l2,
        }

    # Direct finite-N (N=1, 2, 3) verification of exact double-commutator identity:
    # C_{X^3, X^3} = (1/(2 N^2)) sum_{cd,ef} (d(X^3)_{cd}/dX_{ef}) (d(X^3)_{dc}/dX_{fe}) = t4 + 1.5 t2^2 + 2 t1 t3
    cx3x3_checks = {}
    fixed_mats = {
        1: np.array([[0.73]], dtype=np.complex128),
        2: np.array([[0.8, 0.35 - 0.25j], [0.35 + 0.25j, -0.8]], dtype=np.complex128),
        3: np.array([[0.9, 0.2, -0.3j], [0.2, -0.4, 0.5], [0.3j, 0.5, -0.5]], dtype=np.complex128),
    }
    for N_chk, X_m in fixed_mats.items():
        X2_m = X_m @ X_m
        I_m = np.eye(N_chk)
        tot_dc = 0.0 + 0.0j
        for c_i in range(N_chk):
            for d_i in range(N_chk):
                for e_i in range(N_chk):
                    for f_i in range(N_chk):
                        d1 = I_m[c_i, e_i] * X2_m[f_i, d_i] + X_m[c_i, e_i] * X_m[f_i, d_i] + X2_m[c_i, e_i] * I_m[f_i, d_i]
                        d2 = I_m[d_i, f_i] * X2_m[e_i, c_i] + X_m[d_i, f_i] * X_m[e_i, c_i] + X2_m[d_i, f_i] * I_m[e_i, c_i]
                        tot_dc += d1 * d2
        c_exact = float(np.real(tot_dc) / (2.0 * N_chk * N_chk))
        t1_m = float(np.real(np.trace(X_m)) / N_chk)
        t2_m = float(np.real(np.trace(X2_m)) / N_chk)
        t3_m = float(np.real(np.trace(X2_m @ X_m)) / N_chk)
        t4_m = float(np.real(np.trace(X2_m @ X2_m)) / N_chk)
        c_form = t4_m + 1.5 * (t2_m ** 2) + 2.0 * t1_m * t3_m
        cx3x3_checks[f"N={N_chk}"] = {
            "exact": c_exact,
            "formula": c_form,
            "err": abs(c_exact - c_form),
        }

    return {
        "ensemble_note": "N=1 canonical Boltzmann; N>=2 grand-canonical Fermi-Dirac (asymptotically exact at large N)",
        "singlet_flattening_N1_to_N64": singlet_flattening,
        "canonical_n2_slater_comparison": canonical_n2_slater,
        "n1_quartic_bmfa_failure": {
            "wkb_rms": wkb_rms,
            "r_n1_to_n13": r36,
            "delta_n12": d36[10],
            "delta_n13": d36[11],
            "cutoff_convergence_diff": max_cut_diff,
            "band_width_convergence": band_width_conv,
            "band_13_to_21_delta13_diff": bw_d13_spread_13_to_21,
            "band_17_to_21_delta13_diff": bw_d13_spread_17_to_21,
        },
        "planar_cx3x3_identity_checks": cx3x3_checks,
        "interacting_planar_1mqm": planar_results,
    }


# ---------------------------------------------------------------------------
# 3. Open-Index Gauge KMS Failure on Free 1-MQM vs Connected Single-Trace KMS
# ---------------------------------------------------------------------------

def run_open_index_gauge_kms_failure():
    beta = 1.0
    t2 = cp.Variable(nonneg=True)
    A = cp.bmat([[t2, -0.5], [-0.5, t2]])
    B = cp.bmat([[t2, 0.5], [0.5, t2]])
    C = cp.bmat([[0.5, -t2], [-t2, 0.5]])
    cons = kc.add_matkms_gr_constraints(A, B, C, beta, m=5)
    t2_min = kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(t2), cons), tol=1e-9, max_iter=500)
    t2_max = kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(t2), cons), tol=1e-9, max_iter=500)

    ungauged_exact = 0.5 / math.tanh(0.5 * beta)
    singlet_exact = 0.5

    # Genuine finite-N (N=2) exact Fock-space ED verification of connected single-trace
    # gauge-invariant KMS saturation on {Q_-, Q_+} where Q_- = (1/N) Tr(a^2) (zero tautology!).
    def _matrix_kms_op_perspec_residual(A_m, B_m, C_m, beta_v):
        ea, Va = eigh(0.5 * (A_m + A_m.T))
        Asq = Va @ np.diag(np.sqrt(ea)) @ Va.T
        eb, Vb = eigh(0.5 * (B_m + B_m.T))
        Binv = Vb @ np.diag(1.0 / eb) @ Vb.T
        M_in = 0.5 * (Asq @ Binv @ Asq + (Asq @ Binv @ Asq).T)
        em, Vm = eigh(M_in)
        P_log = Asq @ (Vm @ np.diag(np.log(em)) @ Vm.T) @ Asq
        return float(np.max(np.abs(beta_v * C_m - P_log)))

    # 1) Exact N=2 gauge-singlet free 1-MQM on 300-dim 2-fermion Slater determinant Fock space:
    n_s = 25
    pairs = [(j, k) for j in range(n_s) for k in range(j + 1, n_s)]
    pair_idx = {p: idx for idx, p in enumerate(pairs)}
    dim_s = len(pairs)
    H_s = np.diag([float(j + k + 1) for j, k in pairs])
    Qm_s = np.zeros((dim_s, dim_s), dtype=np.float64)
    for idx, (j, k) in enumerate(pairs):
        if j >= 2:
            j2 = j - 2
            if j2 != k:
                sgn = 1.0 if j2 < k else -1.0
                Qm_s[pair_idx[(min(j2, k), max(j2, k))], idx] += 0.5 * sgn * math.sqrt(float(j * (j - 1)))
        if k >= 2:
            k2 = k - 2
            if k2 != j:
                sgn = 1.0 if j < k2 else -1.0
                Qm_s[pair_idx[(min(j, k2), max(j, k2))], idx] += 0.5 * sgn * math.sqrt(float(k * (k - 1)))
    Qp_s = Qm_s.T
    w_s = np.exp(-beta * (np.diag(H_s) - H_s[0, 0]))
    w_s /= np.sum(w_s)
    rho_s = np.diag(w_s)
    ops_s = [Qm_s, Qp_s]
    A_s = np.array([[float(np.trace(rho_s @ ops_s[i].T @ ops_s[j])) for j in range(2)] for i in range(2)])
    B_s = np.array([[float(np.trace(rho_s @ ops_s[j] @ ops_s[i].T)) for j in range(2)] for i in range(2)])
    C_s = np.array([[float(np.trace(rho_s @ ops_s[i].T @ (H_s @ ops_s[j] - ops_s[j] @ H_s))) for j in range(2)] for i in range(2)])
    sat_singlet = _matrix_kms_op_perspec_residual(A_s, B_s, C_s, beta)
    singlet_comm_err = float(np.max(np.abs(H_s @ Qm_s - Qm_s @ H_s + 2.0 * Qm_s)))
    singlet_x2_n2_ed = float(np.dot(w_s, np.diag(H_s))) / 4.0

    # 2) Exact ungauged free 1-MQM Fock-space ED (by independence of the N^2 orthonormal matrix modes,
    #    <(1/N) Tr(a^2)^dag (1/N) Tr(a^2)> == <(a_1^dag)^2 a_1^2> identically for all N >= 1):
    n_u = 40
    a1 = np.diag(np.sqrt(np.arange(1, n_u, dtype=np.float64)), 1)
    H1 = np.diag(np.arange(n_u, dtype=np.float64) + 0.5)
    w1 = np.exp(-beta * (np.diag(H1) - 0.5))
    w1 /= np.sum(w1)
    rho1 = np.diag(w1)
    qm1 = a1 @ a1
    qp1 = qm1.T
    ops_u = [qm1, qp1]
    A_u = np.array([[float(np.trace(rho1 @ ops_u[i].T @ ops_u[j])) for j in range(2)] for i in range(2)])
    B_u = np.array([[float(np.trace(rho1 @ ops_u[j] @ ops_u[i].T)) for j in range(2)] for i in range(2)])
    C_u = np.array([[float(np.trace(rho1 @ ops_u[i].T @ (H1 @ ops_u[j] - ops_u[j] @ H1))) for j in range(2)] for i in range(2)])
    sat_ungauged = _matrix_kms_op_perspec_residual(A_u, B_u, C_u, beta)
    nB = 1.0 / (math.exp(beta) - 1.0)
    ungauged_a00_analytic_err = float(abs(float(A_u[0, 0]) - 2.0 * (nB ** 2)))

    return {
        "beta": beta,
        "open_index_gr5_x2": [t2_min, t2_max],
        "ungauged_exact_x2": ungauged_exact,
        "singlet_exact_x2": singlet_exact,
        "singlet_n2_ed_x2": singlet_x2_n2_ed,
        "singlet_excluded_by_open_index_kms": (singlet_exact < t2_min - 0.5),
        "connected_single_trace_kms_residual_ungauged": sat_ungauged,
        "connected_single_trace_kms_residual_singlet": sat_singlet,
        "connected_singlet_n2_dim": int(dim_s),
        "connected_singlet_n2_comm_err": singlet_comm_err,
        "connected_ungauged_ed_a00": float(A_u[0, 0]),
        "connected_ungauged_a00_analytic_err": ungauged_a00_analytic_err,
        "connected_singlet_n2_ed_a00": float(A_s[0, 0]),
    }


# ---------------------------------------------------------------------------
# 4. Finite-N Gauge Singlet Trichotomy (D=1 vs D=2 vs D>=3)
# ---------------------------------------------------------------------------

def _su2_n2_ed_branches(g_rad, beta=1.0, n_f=100):
    """Exact diagonalization of D=1, N=2 SU(2) radial Hamiltonian
        H = 0.5 p_r^2 + 0.5 r^2 + g_rad r^4   (with Def. 1 matrix coupling g_matrix = 4 * g_rad)
    separating physical fermionic/Dirichlet (1^2) odd-parity and unphysical bosonic/Neumann (2)
    even-parity branches, plus ambient 3D positivity cone check <r^2><p^2> >= 9/4.
    """
    a = np.diag(np.sqrt(np.arange(1, n_f, dtype=np.float64)), 1)
    r = (a + a.T) / math.sqrt(2.0)
    pr = 1j * (a.T - a) / math.sqrt(2.0)
    p2_op = (pr @ pr).real
    u_op = r @ r
    u2_op = u_op @ u_op
    u3_op = u2_op @ u_op
    u4_op = u2_op @ u2_op
    H_op = 0.5 * p2_op + 0.5 * u_op + float(g_rad) * u2_op
    D_op = 0.5 * (r @ pr + pr @ r)  # Hermitian, T-odd
    Dt_op = 1j * D_op               # anti-Hermitian realified, Dt_op^dag = -Dt_op = -i D_op

    ev_all, U_all = eigh(H_op)
    par = np.array([1.0 if (k % 2 == 0) else -1.0 for k in range(n_f)])
    ev_even, U_even = [], []
    ev_odd, U_odd = [], []
    for k in range(n_f):
        v = U_all[:, k]
        p_exp = float(np.dot(v, par * v))
        if p_exp > 0.0:
            ev_even.append(ev_all[k])
            U_even.append(v)
        else:
            ev_odd.append(ev_all[k])
            U_odd.append(v)
    ev_even = np.array(ev_even)
    U_even = np.column_stack(U_even)
    ev_odd = np.array(ev_odd)
    U_odd = np.column_stack(U_odd)

    def _branch_stats(ev_b, U_b):
        wb = np.exp(-beta * (ev_b - ev_b[0]))
        wb /= np.sum(wb)
        rho_b = U_b @ np.diag(wb) @ U_b.T
        u1 = float(np.real(np.trace(rho_b @ u_op)))
        u2 = float(np.real(np.trace(rho_b @ u2_op)))
        u3 = float(np.real(np.trace(rho_b @ u3_op)))
        u4 = float(np.real(np.trace(rho_b @ u4_op)))
        p2_ed = float(np.real(np.trace(rho_b @ p2_op)))
        d2 = float(np.real(np.trace(rho_b @ (D_op @ D_op))))
        eH = float(np.dot(wb, ev_b))
        # Exact ambient 3D virial formula <p^2> = (4<H> - <r^2>)/3 and 3D positivity cone <r^2><p^2> >= 9/4
        p2_virial = (4.0 * eH - u1) / 3.0
        r2_p2_prod = u1 * p2_virial
        ops3 = [np.eye(n_f), u_op, Dt_op]
        C3 = np.array([
            [np.real(np.trace(rho_b @ ops3[i].conj().T @ (H_op @ ops3[j] - ops3[j] @ H_op))) for j in range(3)]
            for i in range(3)
        ])
        alg_err = max(
            abs(C3[1, 1] - 2.0 * u1),
            abs(C3[1, 2] + 2.0 * d2),
            abs(C3[2, 2] - (2.0 * u1 + 12.0 * float(g_rad) * u2)),
            abs(eH - (u1 + 3.0 * float(g_rad) * u2)),
            abs(d2 - (u2 / 3.0 + (4.0 / 3.0) * float(g_rad) * u3 + 0.25)),
            abs(p2_virial - p2_ed),
        )
        return {
            "u1": u1,
            "u2": u2,
            "u3": u3,
            "u4": u4,
            "p2_virial": p2_virial,
            "p2_ed": p2_ed,
            "r2_p2_product": r2_p2_prod,
            "satisfies_ambient_3d_cone_9_over_4": (r2_p2_prod >= 2.25),
            "d2": d2,
            "H": eH,
            "alg_identity_err": float(alg_err),
        }

    return _branch_stats(ev_odd, U_odd), _branch_stats(ev_even, U_even)


def _su2_n2_ed_and_schmudgen_kms(g_rad, beta=1.0):
    """D=1, N=2 SU(2) singlet (radial r >= 0, u = r^2, H = 0.5 p_r^2 + 0.5 r^2 + g_rad r^4).

    Distinguishes radial coupling `g_rad` from Def. 1 matrix coupling `g_matrix = 4 * g_rad`
    (since Tr(X^4) = r^4 / 2 and (g_matrix / N) Tr(X^4) = (g_matrix / 4) r^4 at N = 2).
    Audits Fock truncation convergence (`n_f = 100` vs `n_f = 180`), ambient 3D positivity cone
    `<r^2><p^2> >= 9/4` (which excludes the unphysical bosonic Neumann branch), and 3x3 localized
    Schmudgen KMS (`GR5` & `QICS OpPerspecEpi`).
    """
    g_val = float(g_rad)
    g_matrix = 4.0 * g_val
    ferm_dirichlet_100, bos_neumann_100 = _su2_n2_ed_branches(g_val, beta=beta, n_f=100)
    ferm_dirichlet, bos_neumann = _su2_n2_ed_branches(g_val, beta=beta, n_f=180)
    trunc_diff = max(
        max(abs(ferm_dirichlet[k] - ferm_dirichlet_100[k]) for k in ("u1", "u2", "u3", "H", "p2_virial", "d2")),
        max(abs(bos_neumann[k] - bos_neumann_100[k]) for k in ("u1", "u2", "u3", "H", "p2_virial", "d2")),
    )

    # 3x3 localized Schmudgen KMS on {1, u, Dt}:
    # Exact second virial (holds identically on BOTH Dirichlet (1^2) and Neumann (2) branches!):
    #   d2 = (1/3) u2 + (4/3) g_rad u3 + 1/4
    # Localized Schmudgen u >= 0 Hankel PSD: [[u1, u2], [u2, u3]] >> 0
    u1_v = cp.Variable(nonneg=True)
    u2_v = cp.Variable(nonneg=True)
    u3_v = cp.Variable(nonneg=True)
    d2_v = (1.0 / 3.0) * u2_v + (4.0 / 3.0) * g_val * u3_v + 0.25
    A_cv = cp.bmat([[1.0, u1_v, 0.0], [u1_v, u2_v, -u1_v], [0.0, -u1_v, d2_v]])
    B_cv = cp.bmat([[1.0, u1_v, 0.0], [u1_v, u2_v, u1_v], [0.0, u1_v, d2_v]])
    C_cv = cp.bmat([[0.0, 0.0, 0.0], [0.0, 2.0 * u1_v, -2.0 * d2_v], [0.0, -2.0 * d2_v, 2.0 * u1_v + 12.0 * g_val * u2_v]])
    cons_cv = kc.add_matkms_gr_constraints(A_cv, B_cv, C_cv, beta, m=5)
    cons_cv.append(cp.bmat([[u1_v, u2_v], [u2_v, u3_v]]) >> 0)

    gr5_u1 = [
        kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(u1_v), cons_cv), tol=1e-8, max_iter=500),
        kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(u1_v), cons_cv), tol=1e-8, max_iter=500),
    ]
    H_cv = u1_v + 3.0 * g_val * u2_v
    gr5_H = [
        kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(H_cv), cons_cv), tol=1e-8, max_iter=500),
        kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(H_cv), cons_cv), tol=1e-8, max_iter=500),
    ]

    # Adding the ambient gauge-invariant 3D positivity cone <r^2><p^2> >= 9/4
    # (via Schur complement [[u1, 3/2], [3/2, (4 H - u1)/3]] >> 0, with (4 H - u1)/3 = u1 + 4 g_rad u2)
    # directly inside the 3x3 localized Schmudgen KMS SDP excludes the unphysical Neumann branch
    # while still bracketing the physical Dirichlet (1^2) branch!
    p2_cv = u1_v + 4.0 * g_val * u2_v
    cons_cv_3d = cons_cv + [cp.bmat([[u1_v, 1.5], [1.5, p2_cv]]) >> 0]
    gr5_3d_cone_u1 = [
        kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(u1_v), cons_cv_3d), tol=1e-8, max_iter=500),
        kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(u1_v), cons_cv_3d), tol=1e-8, max_iter=500),
    ]
    gr5_3d_cone_H = [
        kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(H_cv), cons_cv_3d), tol=1e-8, max_iter=500),
        kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(H_cv), cons_cv_3d), tol=1e-8, max_iter=500),
    ]
    ambient_3d_sdp_excludes_neumann = (
        gr5_3d_cone_u1[0] <= ferm_dirichlet["u1"] <= gr5_3d_cone_u1[1]
        and gr5_3d_cone_H[0] <= ferm_dirichlet["H"] <= gr5_3d_cone_H[1]
        and (bos_neumann["H"] < gr5_3d_cone_H[0] - 0.1)
    )

    # Exact QICS OpPerspecEpi cross-validation on the same 3x3 localized Schmudgen KMS (vars: 0:u1, 1:u2, 2:u3)!
    qb = kc.QicsProblemBuilder(3)
    qb.add_psd(
        np.zeros((2, 2)),
        {0: np.diag([1.0, 0.0]), 1: np.array([[0.0, 1.0], [1.0, 0.0]]), 2: np.diag([0.0, 1.0])},
    )
    A0 = np.diag([1.0, 0.0, 0.25])
    Au1 = np.array([[0.0, 1.0, 0.0], [1.0, 0.0, -1.0], [0.0, -1.0, 0.0]])
    Bu1 = np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 1.0], [0.0, 1.0, 0.0]])
    Au2 = np.diag([0.0, 1.0, 1.0 / 3.0])
    Au3 = np.diag([0.0, 0.0, (4.0 / 3.0) * g_val])
    C0 = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, -0.5], [0.0, -0.5, 0.0]])
    Cu1 = np.diag([0.0, 2.0, 2.0])
    Cu2 = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, -2.0 / 3.0], [0.0, -2.0 / 3.0, 12.0 * g_val]])
    Cu3 = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, -(8.0 / 3.0) * g_val], [0.0, -(8.0 / 3.0) * g_val, 0.0]])
    qb.add_matkms(beta, A0, {0: Au1, 1: Au2, 2: Au3}, A0, {0: Bu1, 1: Au2, 2: Au3}, C0, {0: Cu1, 1: Cu2, 2: Cu3})
    qics_u1_min, _, info_min = qb.solve({0: 1.0}, sense="min", tol_gap=1e-8, tol_feas=1e-8)
    qics_u1_max, _, info_max = qb.solve({0: 1.0}, sense="max", tol_gap=1e-8, tol_feas=1e-8)
    qics_H_min, _, _ = qb.solve({0: 1.0, 1: 3.0 * g_val}, sense="min", tol_gap=1e-8, tol_feas=1e-8)
    qics_H_max, _, _ = qb.solve({0: 1.0, 1: 3.0 * g_val}, sense="max", tol_gap=1e-8, tol_feas=1e-8)

    both_survive_gr5 = (
        gr5_u1[0] <= bos_neumann["u1"] <= gr5_u1[1]
        and gr5_u1[0] <= ferm_dirichlet["u1"] <= gr5_u1[1]
        and gr5_H[0] <= bos_neumann["H"] <= gr5_H[1]
        and gr5_H[0] <= ferm_dirichlet["H"] <= gr5_H[1]
    )
    both_survive_qics = (
        qics_u1_min <= bos_neumann["u1"] <= qics_u1_max
        and qics_u1_min <= ferm_dirichlet["u1"] <= qics_u1_max
        and qics_H_min <= bos_neumann["H"] <= qics_H_max
        and qics_H_min <= ferm_dirichlet["H"] <= qics_H_max
    )

    return {
        "g_rad": g_val,
        "g_matrix": g_matrix,
        "n_f_primary": 180,
        "n_f_comparison": 100,
        "truncation_max_abs_diff_n100_vs_n180": float(trunc_diff),
        "fermionic_dirichlet_1_1": ferm_dirichlet,
        "bosonic_neumann_2": bos_neumann,
        "ambient_3d_cone_threshold": 2.25,
        "ambient_3d_cone_separates_branches": (
            ferm_dirichlet["satisfies_ambient_3d_cone_9_over_4"]
            and (not bos_neumann["satisfies_ambient_3d_cone_9_over_4"])
        ),
        "gr5_3d_cone_u1": gr5_3d_cone_u1,
        "gr5_3d_cone_H": gr5_3d_cone_H,
        "ambient_3d_cone_sdp_excludes_neumann": ambient_3d_sdp_excludes_neumann,
        "gr5_u1": gr5_u1,
        "gr5_H": gr5_H,
        "qics_u1": [qics_u1_min, qics_u1_max],
        "qics_H": [qics_H_min, qics_H_max],
        "qics_status": [info_min["sol_status"], info_max["sol_status"]],
        "both_branches_survive_gr5": both_survive_gr5,
        "both_branches_survive_qics": both_survive_qics,
    }


def _su2_n2_high_temp_neumann_counterexample():
    """High-temperature D=1, N=2 SU(2) Neumann counterexample audit showing that the ambient
    3D Heisenberg LMI <r^2><p^2> >= 9/4 is a LOW-TEMPERATURE filter rather than a universal
    superselection law:
      1. Exact free half-line Neumann oscillator product f(beta) = (1/2 + 2 / (e^{2 beta} - 1))^2:
         exact threshold beta_* = (1/2) log 3 (f(beta_*) = 9/4), excluded at beta = 1.0,
         NOT excluded at beta = 0.50 or beta = 0.25.
      2. Interacting g_rad = 0.25 at beta = 1.0 vs beta = 0.25 (T = 4) across Fock sizes
         n_f in {80, 100, 150, 180} (even-parity basis sizes 40, 50, 75, 90), plus direct
         3x3 localized Schmudgen KMS + ambient 3D cone SDP verification at beta = 0.25.
    """
    beta_star = 0.5 * math.log(3.0)

    def _f_free_neumann(beta_v):
        return (0.5 + 2.0 / (math.exp(2.0 * float(beta_v)) - 1.0)) ** 2

    f_at_star = _f_free_neumann(beta_star)
    f_at_100 = _f_free_neumann(1.0)
    f_at_050 = _f_free_neumann(0.50)
    f_at_025 = _f_free_neumann(0.25)

    free_audit = {
        "beta_star_exact": beta_star,
        "T_star_exact": 1.0 / beta_star,
        "f_at_beta_star": f_at_star,
        "f_at_beta_star_minus_9_over_4_abs_err": abs(f_at_star - 2.25),
        "f_at_beta_1.00": f_at_100,
        "f_at_beta_0.50": f_at_050,
        "f_at_beta_0.25": f_at_025,
        "excluded_at_beta_1.00": (f_at_100 < 2.25),
        "not_excluded_at_beta_0.50": (f_at_050 > 2.25),
        "not_excluded_at_beta_0.25": (f_at_025 > 2.25),
    }

    g_val = 0.25
    interacting_by_beta = {}
    dir_hi_t_180 = None
    neum_hi_t_180 = None
    for b_lbl, b_val in [("beta=1.00", 1.0), ("beta=0.25", 0.25)]:
        per_nf = {}
        for nf in (80, 100, 150, 180):
            ferm_b, neum_b = _su2_n2_ed_branches(g_val, beta=b_val, n_f=nf)
            per_nf[f"n_f={nf}"] = {
                "n_f_total": int(nf),
                "even_parity_basis_dim": int(nf // 2),
                "neumann_u1": neum_b["u1"],
                "neumann_p2_virial": neum_b["p2_virial"],
                "neumann_p2_ed": neum_b["p2_ed"],
                "neumann_H": neum_b["H"],
                "neumann_r2_p2_product": neum_b["r2_p2_product"],
                "neumann_satisfies_3d_cone_9_over_4": neum_b["satisfies_ambient_3d_cone_9_over_4"],
                "neumann_alg_identity_err": neum_b["alg_identity_err"],
                "dirichlet_r2_p2_product": ferm_b["r2_p2_product"],
            }
            if b_lbl == "beta=0.25" and nf == 180:
                dir_hi_t_180 = ferm_b
                neum_hi_t_180 = neum_b
        d150 = per_nf["n_f=150"]
        d180 = per_nf["n_f=180"]
        diff_150_180 = max(
            abs(d180[k] - d150[k])
            for k in ("neumann_u1", "neumann_p2_virial", "neumann_H", "neumann_r2_p2_product")
        )
        interacting_by_beta[b_lbl] = {
            "beta": float(b_val),
            "T": float(1.0 / b_val),
            "g_rad": g_val,
            "g_matrix": 4.0 * g_val,
            "per_basis_size": per_nf,
            "max_abs_diff_n150_vs_n180": float(diff_150_180),
            "primary_n180_neumann_r2_p2_product": d180["neumann_r2_p2_product"],
            "primary_n180_neumann_satisfies_3d_cone": d180["neumann_satisfies_3d_cone_9_over_4"],
        }

    # Direct 3x3 localized Schmudgen KMS + ambient 3D Heisenberg cone SDP at beta = 0.25, g_rad = 0.25
    beta_hi = 0.25
    u1_v = cp.Variable(nonneg=True)
    u2_v = cp.Variable(nonneg=True)
    u3_v = cp.Variable(nonneg=True)
    d2_v = (1.0 / 3.0) * u2_v + (4.0 / 3.0) * g_val * u3_v + 0.25
    A_cv = cp.bmat([[1.0, u1_v, 0.0], [u1_v, u2_v, -u1_v], [0.0, -u1_v, d2_v]])
    B_cv = cp.bmat([[1.0, u1_v, 0.0], [u1_v, u2_v, u1_v], [0.0, u1_v, d2_v]])
    C_cv = cp.bmat([
        [0.0, 0.0, 0.0],
        [0.0, 2.0 * u1_v, -2.0 * d2_v],
        [0.0, -2.0 * d2_v, 2.0 * u1_v + 12.0 * g_val * u2_v],
    ])
    p2_cv = u1_v + 4.0 * g_val * u2_v
    H_cv = u1_v + 3.0 * g_val * u2_v
    cons_hi = kc.add_matkms_gr_constraints(A_cv, B_cv, C_cv, beta_hi, m=5)
    cons_hi.extend([
        cp.bmat([[u1_v, u2_v], [u2_v, u3_v]]) >> 0,
        cp.bmat([[u1_v, 1.5], [1.5, p2_cv]]) >> 0,
    ])
    gr5_3d_u1_hi = [
        kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(u1_v), cons_hi), tol=1e-8, max_iter=500),
        kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(u1_v), cons_hi), tol=1e-8, max_iter=500),
    ]
    gr5_3d_H_hi = [
        kc.solve_cvxpy_clarabel(cp.Problem(cp.Minimize(H_cv), cons_hi), tol=1e-8, max_iter=500),
        kc.solve_cvxpy_clarabel(cp.Problem(cp.Maximize(H_cv), cons_hi), tol=1e-8, max_iter=500),
    ]
    sdp_fails_to_exclude_hi = (
        gr5_3d_u1_hi[0] <= neum_hi_t_180["u1"] <= gr5_3d_u1_hi[1]
        and gr5_3d_H_hi[0] <= neum_hi_t_180["H"] <= gr5_3d_H_hi[1]
        and gr5_3d_u1_hi[0] <= dir_hi_t_180["u1"] <= gr5_3d_u1_hi[1]
        and gr5_3d_H_hi[0] <= dir_hi_t_180["H"] <= gr5_3d_H_hi[1]
    )

    return {
        "free_halfline_neumann": free_audit,
        "interacting_g_rad_0.25": interacting_by_beta,
        "beta_0.25_gr5_3d_cone_u1": gr5_3d_u1_hi,
        "beta_0.25_gr5_3d_cone_H": gr5_3d_H_hi,
        "beta_0.25_neumann_u1_ed": neum_hi_t_180["u1"],
        "beta_0.25_neumann_H_ed": neum_hi_t_180["H"],
        "beta_0.25_dirichlet_u1_ed": dir_hi_t_180["u1"],
        "beta_0.25_dirichlet_H_ed": dir_hi_t_180["H"],
        "ambient_3d_sdp_fails_to_exclude_neumann_at_beta_0.25": sdp_fails_to_exclude_hi,
    }


def run_finite_n_gauge_trichotomy():
    # 1) D=1, N=2, 3 U(N) Vandermonde radial pole cancellation (SymPy)
    vandermonde_checks = {}
    for N in (2, 3):
        lams = sp.symbols(f"l1:{N + 1}", real=True)
        Delta = sp.Integer(1)
        for i in range(N):
            for j in range(i + 1, N):
                Delta *= (lams[i] - lams[j])
        lap_Delta = sp.simplify(sum(sp.diff(Delta, l, 2) for l in lams))
        # Also verify explicit radial operator conjugation on a generic function psi(lams)
        psi = sp.Function("psi")(*lams)
        rad_op = -sp.Rational(1, 2) * sum(sp.diff(psi, l, 2) for l in lams)
        for i in range(N):
            for j in range(i + 1, N):
                rad_op -= (sp.diff(psi, lams[i]) - sp.diff(psi, lams[j])) / (lams[i] - lams[j])
        conj_diff = sp.simplify(
            Delta * rad_op.subs(psi, psi / Delta).doit() + sp.Rational(1, 2) * sum(sp.diff(psi, l, 2) for l in lams)
        )
        # Check whether pole remains
        pole_free = (lap_Delta == 0) and (conj_diff == 0)
        p_N = 2 if N == 2 else 3  # integer partition count p(2)=2, p(3)=3
        vandermonde_checks[f"N={N}"] = {
            "laplacian_Delta_is_zero": (lap_Delta == 0),
            "conjugated_residual_is_zero": (conj_diff == 0),
            "has_pole": (not pole_free),
            "partition_multiplicity_pN": p_N,
        }

    # 2) D=1, N=2 SU(2) ED + 3x3 localized Schmudgen KMS for g_rad in {0.0625, 0.25, 1.0}
    #    (i.e. Def. 1 g_matrix = 4 * g_rad in {0.25, 1.0, 4.0})
    su2_d1_kms = {
        "g_rad=0.0625_g_matrix=0.25": _su2_n2_ed_and_schmudgen_kms(0.0625, beta=1.0),
        "g_rad=0.25_g_matrix=1.00": _su2_n2_ed_and_schmudgen_kms(0.25, beta=1.0),
        "g_rad=1.00_g_matrix=4.00": _su2_n2_ed_and_schmudgen_kms(1.0, beta=1.0),
    }
    su2_d1_high_t_counterexample = _su2_n2_high_temp_neumann_counterexample()

    # 3) D=2, N=2 SU(2) SymPy exact derivation of A, R_g, V_pot, Howe Casimir, Weyl threshold, shift exclusion
    u, v, w, alpha = sp.symbols("u v w alpha", real=True, positive=True)
    # Build inverse metric A directly from R^6 Cartesian gradients!
    x1 = sp.symbols("x1_1 x1_2 x1_3", real=True)
    x2 = sp.symbols("x2_1 x2_2 x2_3", real=True)
    coords6 = list(x1) + list(x2)
    u_cart = sum(c ** 2 for c in x1)
    v_cart = sum(c ** 2 for c in x2)
    w_cart = sum(a * b for a, b in zip(x1, x2))
    invs = [u_cart, v_cart, w_cart]
    A_cart = sp.Matrix(3, 3, lambda i, j: sp.expand(sum(sp.diff(invs[i], c) * sp.diff(invs[j], c) for c in coords6)))
    A_sym = sp.Matrix([[4 * u, 0, 2 * w], [0, 4 * v, 2 * w], [2 * w, 2 * w, u + v]])
    # Verify Cartesian A_cart matches A_sym identically
    A_match = sp.simplify(A_cart - A_sym.subs({u: u_cart, v: v_cart, w: w_cart})) == sp.zeros(3, 3)

    Delta2 = u * v - w ** 2
    detA = sp.factor(A_sym.det())
    detA_match = sp.simplify(detA - 16 * (u + v) * Delta2) == 0

    # Exact Riemannian scalar curvature R_g of g = A^{-1} on (u, v, w)
    q = [u, v, w]
    g_inv = A_sym
    g_mat = sp.simplify(A_sym.inv())
    Gamma = [[[sp.Integer(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for k in range(3):
        for i in range(3):
            for j in range(3):
                s = sum(
                    g_inv[k, m] * (sp.diff(g_mat[m, i], q[j]) + sp.diff(g_mat[m, j], q[i]) - sp.diff(g_mat[i, j], q[m]))
                    for m in range(3)
                )
                Gamma[k][i][j] = sp.together(sp.Rational(1, 2) * s)

    Ric = sp.zeros(3, 3)
    for i in range(3):
        for j in range(3):
            term = sp.Integer(0)
            for k in range(3):
                term += sp.diff(Gamma[k][i][j], q[k]) - sp.diff(Gamma[k][i][k], q[j])
                for m in range(3):
                    term += Gamma[k][k][m] * Gamma[m][i][j] - Gamma[k][j][m] * Gamma[m][i][k]
            Ric[i, j] = sp.together(term)
    R_g = sp.simplify(sum(g_inv[i, j] * Ric[i, j] for i in range(3) for j in range(3)))
    R_g_target = sp.Integer(6) / (u + v)
    R_g_match = sp.simplify(R_g - R_g_target) == 0

    # Exact V_pot = -0.5 * rho * Delta_sing(rho^{-1}) where rho = (det A)^{1/4}
    # Delta_sing(f) = sum_{i,j} d_i (A^{ij} d_j f)
    rho = ((u + v) * Delta2) ** sp.Rational(1, 4)
    rho_inv = 1 / rho
    lap_rho_inv = sum(
        sp.diff(sum(A_sym[i, j] * sp.diff(rho_inv, q[j]) for j in range(3)), q[i])
        for i in range(3)
    )
    V_pot = sp.simplify(-sp.Rational(1, 2) * rho * lap_rho_inv)
    V_pot_target = -(u ** 2 - u * v + v ** 2 + 3 * w ** 2) / (8 * (u + v) * Delta2)
    V_pot_match = sp.simplify(V_pot - V_pot_target) == 0

    # Exact algebraic shift exclusion under unitary dilation D_u = -(2 u d_u + 2 v d_v + 2 w d_w + 3)
    def _D_u(expr):
        return sp.simplify(-(2 * u * sp.diff(expr, u) + 2 * v * sp.diff(expr, v) + 2 * w * sp.diff(expr, w) + 3 * expr))

    def _R_12(expr):
        return sp.simplify(2 * w * sp.diff(expr, u) - 2 * w * sp.diff(expr, v) + (v - u) * sp.diff(expr, w))

    def _H_fl(expr):
        return sp.simplify(2 * u * sp.diff(expr, u) - 2 * v * sp.diff(expr, v))

    def _S_fl(expr):
        return sp.simplify(2 * w * sp.diff(expr, u) + 2 * w * sp.diff(expr, v) + (u + v) * sp.diff(expr, w))

    b_drift = [6, 6, 0]

    def _L_2(expr):
        val = sp.Integer(0)
        for i_l in range(3):
            val += b_drift[i_l] * sp.diff(expr, q[i_l])
            for j_l in range(3):
                val += A_sym[i_l, j_l] * sp.diff(expr, q[i_l], q[j_l])
        return sp.simplify(val)

    f_log = sp.log(Delta2) + alpha
    Du_f = _D_u(f_log)
    Du_target = -3 * (sp.log(Delta2) + alpha + sp.Rational(4, 3))
    Du_match = sp.simplify(Du_f - Du_target) == 0

    # (i) D_u- and SO(2)-invariant non-Friedrichs logarithmic counterexample:
    #     f_alpha = log(Delta_2 / (u + v)^2) + alpha
    f_alpha = sp.log(Delta2 / ((u + v) ** 2)) + alpha
    Du_f_alpha_eigen_match = sp.simplify(_D_u(f_alpha) + 3 * f_alpha) == 0
    R12_f_alpha_zero = _R_12(f_alpha) == 0
    L2_log_Delta2_zero = _L_2(sp.log(Delta2)) == 0
    L2_f_alpha = _L_2(f_alpha)
    L2_f_alpha_match = sp.simplify(L2_f_alpha - (-sp.Integer(16) / (u + v))) == 0

    # Exact diagonal hyperspherical inverse metric A_{(R, rho, theta)} = diag(1, 4(1-rho^2)/R^2, 4/(R^2 rho^2))
    R_hs, rho_hs, theta_hs = sp.symbols("R rho theta", real=True, positive=True)
    u_hs = (R_hs ** 2) * (1 + rho_hs * sp.cos(theta_hs)) / 2
    v_hs = (R_hs ** 2) * (1 - rho_hs * sp.cos(theta_hs)) / 2
    w_hs = (R_hs ** 2) * rho_hs * sp.sin(theta_hs) / 2
    J_fwd_hs = sp.Matrix([u_hs, v_hs, w_hs]).jacobian([R_hs, rho_hs, theta_hs])
    J_inv_hs = sp.simplify(J_fwd_hs.inv())
    A_hs = sp.simplify(J_inv_hs * A_sym.subs({u: u_hs, v: v_hs, w: w_hs}) * J_inv_hs.T)
    A_hs_target = sp.diag(1, 4 * (1 - rho_hs ** 2) / (R_hs ** 2), 4 / ((R_hs ** 2) * (rho_hs ** 2)))
    A_hs_match = sp.simplify(A_hs - A_hs_target) == sp.zeros(3, 3)

    # (ii) Full Howe gl_2(R) = R D_u (+) sl_2(R) exclusion:
    #      sl_2(R) = span{H_fl, R_12, S_fl} annihilates log(Delta_2), whereas H_fl(f_alpha) != 0 and S_fl(f_alpha) != 0
    H_fl_log_Delta2_zero = _H_fl(sp.log(Delta2)) == 0
    R_12_log_Delta2_zero = _R_12(sp.log(Delta2)) == 0
    S_fl_log_Delta2_zero = _S_fl(sp.log(Delta2)) == 0
    H_fl_f_alpha = _H_fl(f_alpha)
    S_fl_f_alpha = _S_fl(f_alpha)
    H_fl_f_alpha_match = sp.simplify(H_fl_f_alpha - (-4 * (u - v) / (u + v))) == 0
    S_fl_f_alpha_match = sp.simplify(S_fl_f_alpha - (-8 * w / (u + v))) == 0
    H_fl_f_alpha_nonzero = H_fl_f_alpha != 0
    S_fl_f_alpha_nonzero = S_fl_f_alpha != 0

    # Verify (u, v, w) operators match exact Cartesian R^6 gl_2(R) flavor generators & Laplacian
    # and obey the exact sl_2(R) Lie brackets [H_fl, S_fl] = -2 R_12, [H_fl, R_12] = -2 S_fl, [R_12, S_fl] = -2 H_fl
    g_test = u ** 2 * v + u * w ** 2 + v ** 3 + w ** 3
    g_cart = g_test.subs({u: u_cart, v: v_cart, w: w_cart})
    cart_gl2_match = (
        sp.simplify(
            sum(x1[a_i] * sp.diff(g_cart, x1[a_i]) - x2[a_i] * sp.diff(g_cart, x2[a_i]) for a_i in range(3))
            - _H_fl(g_test).subs({u: u_cart, v: v_cart, w: w_cart})
        ) == 0
        and sp.simplify(
            sum(x2[a_i] * sp.diff(g_cart, x1[a_i]) - x1[a_i] * sp.diff(g_cart, x2[a_i]) for a_i in range(3))
            - _R_12(g_test).subs({u: u_cart, v: v_cart, w: w_cart})
        ) == 0
        and sp.simplify(
            sum(x2[a_i] * sp.diff(g_cart, x1[a_i]) + x1[a_i] * sp.diff(g_cart, x2[a_i]) for a_i in range(3))
            - _S_fl(g_test).subs({u: u_cart, v: v_cart, w: w_cart})
        ) == 0
        and sp.simplify(
            sum(sp.diff(g_cart, x1[a_i], 2) + sp.diff(g_cart, x2[a_i], 2) for a_i in range(3))
            - _L_2(g_test).subs({u: u_cart, v: v_cart, w: w_cart})
        ) == 0
    )
    sl2_brackets_match = (
        sp.simplify(_H_fl(_S_fl(g_test)) - _S_fl(_H_fl(g_test)) + 2 * _R_12(g_test)) == 0
        and sp.simplify(_H_fl(_R_12(g_test)) - _R_12(_H_fl(g_test)) + 2 * _S_fl(g_test)) == 0
        and sp.simplify(_R_12(_S_fl(g_test)) - _S_fl(_R_12(g_test)) + 2 * _H_fl(g_test)) == 0
    )

    # Exact Howe Casimir C_2^{Sp(2D)}(d) aligned with Lean 4 Module5 (`howeSpCasimir`):
    # C_2 = (1/2) sum_{I,J} (Q_{IJ} P_{IJ} + P_{IJ} Q_{IJ}) - sum_{I,J} E_{IJ} E_{JI}
    # On O(d)-singlet functions, C_2^{Sp(2D)}(d) = (D / 4) d (d - 2D - 2):
    #   D=1: C_2(1, 3) = C_2(1, 1) = -3/4 (exact twin degeneracy enabling Vandermonde reduction to 1D),
    #   D=2: C_2(2, 3) = -9/2 is the UNIQUE strict global minimum over all d in R (no twin dimension!).
    d_sym = sp.Symbol("d", positive=True)
    # D=1: E = -i (2 u d_u + d/2), Q = u, P = -(4 u d_u^2 + 2 d d_u)
    f1 = sp.Function("f1")(u)

    def _E1(expr):
        return -sp.I * (2 * u * sp.diff(expr, u) + d_sym * expr / 2)

    def _P1(expr):
        return -(4 * u * sp.diff(expr, u, 2) + 2 * d_sym * sp.diff(expr, u))

    c2_d1_op = sp.simplify(
        (sp.Rational(1, 2) * (u * _P1(f1) + _P1(u * f1)) - _E1(_E1(f1))) / f1
    )
    c2_d1_formula = sp.Rational(1, 4) * 1 * d_sym * (d_sym - 2 * 1 - 2)
    howe_d1_match = sp.simplify(c2_d1_op - c2_d1_formula) == 0
    howe_d1_twin_degeneracy = (
        sp.simplify(c2_d1_formula.subs(d_sym, 3) - c2_d1_formula.subs(d_sym, 1)) == 0
        and sp.simplify(c2_d1_formula.subs(d_sym, 3) - (-sp.Rational(3, 4))) == 0
    )

    # D=2, d=3: check directly on Cartesian coordinates (x1, x2) applied to non-trivial invariant test polynomial!
    psi_t = u_cart ** 2 + 2 * u_cart * v_cart - 3 * w_cart ** 2 + v_cart ** 3
    xs = [x1, x2]

    def _Q_op(I, J, expr):
        return sum(xs[I][a] * xs[J][a] for a in range(3)) * expr

    def _P_op(I, J, expr):
        return -sum(sp.diff(expr, xs[I][a], xs[J][a]) for a in range(3))

    def _E_op(I, J, expr):
        # E_{IJ} = -i * (sum_a x_{Ia} d_{Ja} + (3/2) delta_{IJ})
        s = sum(xs[I][a] * sp.diff(expr, xs[J][a]) for a in range(3))
        if I == J:
            s += sp.Rational(3, 2) * expr
        return -sp.I * s

    c2_d2_val = sp.Integer(0)
    for I in range(2):
        for J in range(2):
            c2_d2_val += sp.Rational(1, 2) * (_Q_op(I, J, _P_op(I, J, psi_t)) + _P_op(I, J, _Q_op(I, J, psi_t)))
            c2_d2_val -= _E_op(I, J, _E_op(J, I, psi_t))
    c2_d2_ratio = sp.simplify(c2_d2_val / psi_t)
    c2_d2_formula = sp.Rational(1, 4) * 2 * 3 * (3 - 2 * 2 - 2)  # = -9/2
    howe_d2_match = sp.simplify(c2_d2_ratio - c2_d2_formula) == 0
    # Verify D=2 parabola (1/2) d (d - 6) = (1/2)(d - 3)^2 - 9/2 has unique strict minimum at d = 3:
    c2_d2_gen = sp.Rational(1, 4) * 2 * d_sym * (d_sym - 6)
    howe_d2_unique_min_at_d3 = sp.simplify(c2_d2_gen - (sp.Rational(1, 2) * (d_sym - 3) ** 2 - sp.Rational(9, 2))) == 0

    # Weyl limit-point criterion on collinear rank-1 stratum: c(D) = (2D-3)(2D-5)/4 >= 3/4 <=> D >= 3
    weyl_table = {}
    for D_val in (2, 3, 4, 9):
        c_val = (2 * D_val - 3) * (2 * D_val - 5) / 4.0
        weyl_table[f"D={D_val}"] = {
            "transverse_codim": 2 * (D_val - 1),
            "centrifugal_coeff": c_val,
            "is_limit_point": (c_val >= 0.75),
        }

    return {
        "d1_vandermonde_pole_cancellation": vandermonde_checks,
        "d1_su2_n2_schmudgen_kms": su2_d1_kms,
        "d1_su2_n2_high_temp_neumann_counterexample": su2_d1_high_t_counterexample,
        "d2_su2_n2_sympy_geometry": {
            "inverse_metric_A_matches_cartesian": A_match,
            "detA_equals_16_u_plus_v_Delta2": detA_match,
            "R_g_str": str(R_g),
            "R_g_equals_6_over_u_plus_v": R_g_match,
            "V_pot_str": str(V_pot),
            "V_pot_equals_exact_formula": V_pot_match,
            "Du_shift_str": str(Du_f),
            "Du_shift_equals_minus3_plus_4_over_3": Du_match,
            "Du_f_alpha_plus_3_f_alpha_is_zero": Du_f_alpha_eigen_match,
            "R12_f_alpha_is_zero": R12_f_alpha_zero,
            "L2_log_Delta2_is_zero": L2_log_Delta2_zero,
            "L2_f_alpha_str": str(L2_f_alpha),
            "L2_f_alpha_equals_minus16_over_u_plus_v": L2_f_alpha_match,
            "hyperspherical_inverse_metric_matches_diag": A_hs_match,
            "H_fl_log_Delta2_is_zero": H_fl_log_Delta2_zero,
            "R_12_log_Delta2_is_zero": R_12_log_Delta2_zero,
            "S_fl_log_Delta2_is_zero": S_fl_log_Delta2_zero,
            "H_fl_f_alpha_str": str(H_fl_f_alpha),
            "S_fl_f_alpha_str": str(S_fl_f_alpha),
            "H_fl_f_alpha_equals_minus4_u_minus_v_over_u_plus_v": H_fl_f_alpha_match,
            "S_fl_f_alpha_equals_minus8_w_over_u_plus_v": S_fl_f_alpha_match,
            "H_fl_f_alpha_nonzero": H_fl_f_alpha_nonzero,
            "S_fl_f_alpha_nonzero": S_fl_f_alpha_nonzero,
            "cartesian_gl2_and_laplacian_match": cart_gl2_match,
            "sl2_lie_brackets_exact": sl2_brackets_match,
            "howe_casimir_D1_general_d_matches": howe_d1_match,
            "howe_casimir_D1_twin_degeneracy_d3_eq_d1": howe_d1_twin_degeneracy,
            "howe_casimir_D2_d3_value": float(c2_d2_ratio),
            "howe_casimir_D2_d3_matches_minus_9_over_2": howe_d2_match,
            "howe_casimir_D2_unique_global_min_at_d3": howe_d2_unique_min_at_d3,
            "weyl_limit_point_table": weyl_table,
        },
    }


def run():
    kc.enforce_single_threaded()
    sec1 = run_anharmonic_1d_and_yukawa()
    sec2 = run_bmfa_and_planar_1mqm()
    sec3 = run_open_index_gauge_kms_failure()
    sec4 = run_finite_n_gauge_trichotomy()

    ed_x2 = sec1["ed"]["x2"]
    ed_H = sec1["ed"]["H"]
    k2_gr5_w = sec1["K2"]["gr5_x2"][1] - sec1["K2"]["gr5_x2"][0]
    k2_sc_w = sec1["K2"]["scalar_x2"][1] - sec1["K2"]["scalar_x2"][0]
    k3_gr5_w = sec1["K3"]["gr5_x2"][1] - sec1["K3"]["gr5_x2"][0]
    k3_sc_w = sec1["K3"]["scalar_x2"][1] - sec1["K3"]["scalar_x2"][0]
    res_all_bracket = all(
        sec1["resolvent_2step_mu2"]["R_bounds"][rk]["brackets_ed"] for rk in ("R1", "R2", "R3", "R4")
    )
    sos_1d_all_bracket = all(
        v["M2_lower"] <= v["C_ed"] <= v["M2_upper"]
        and v["M3_lower"] <= v["C_ed"] <= v["M3_upper"]
        and v["M3_width"] <= v["M2_width"] + 1e-5
        and v["M2_lower_cert"]["min_gram_eig"] >= 0.0
        and v["M2_upper_cert"]["min_gram_eig"] >= 0.0
        and v["M3_lower_cert"]["min_gram_eig"] >= 0.0
        and v["M3_upper_cert"]["min_gram_eig"] >= 0.0
        and v["M2_lower_cert"]["sos_coeff_rel_err"] < 1e-5
        and v["M2_upper_cert"]["sos_coeff_rel_err"] < 1e-5
        and v["M3_lower_cert"]["sos_coeff_rel_err"] < 1e-5
        and v["M3_upper_cert"]["sos_coeff_rel_err"] < 1e-5
        and v["M2_lower_cert"]["origin_margin_dec"] > 0.0
        and v["M2_upper_cert"]["origin_margin_dec"] > 0.0
        and v["M3_lower_cert"]["origin_margin_dec"] > 0.0
        and v["M3_upper_cert"]["origin_margin_dec"] > 0.0
        and v["M2_lower_cert"]["tail_leading_sign_ok"]
        and v["M2_upper_cert"]["tail_leading_sign_ok"]
        and v["M3_lower_cert"]["tail_leading_sign_ok"]
        and v["M3_upper_cert"]["tail_leading_sign_ok"]
        and v["M2_lower_cert"]["global_certified_margin"] > 0.0
        and v["M2_upper_cert"]["global_certified_margin"] > 0.0
        and v["M3_lower_cert"]["global_certified_margin"] > 0.0
        and v["M3_upper_cert"]["global_certified_margin"] > 0.0
        for v in sec1["continuous_sos_1d_bench"].values()
    )
    cx3x3_all_exact = all(v["err"] < 1e-13 for v in sec2["planar_cx3x3_identity_checks"].values())
    su2_all_ok = all(
        d["fermionic_dirichlet_1_1"]["alg_identity_err"] < 1e-10
        and d["bosonic_neumann_2"]["alg_identity_err"] < 1e-10
        and d["truncation_max_abs_diff_n100_vs_n180"] < 1e-10
        and d["ambient_3d_cone_separates_branches"]
        and d["ambient_3d_cone_sdp_excludes_neumann"]
        and d["both_branches_survive_gr5"]
        and d["both_branches_survive_qics"]
        for d in sec4["d1_su2_n2_schmudgen_kms"].values()
    )
    p_ratio_n1 = sec2["singlet_flattening_N1_to_N64"]["N=1"]["P_growth_ratio_k6_over_k1"]
    p_ratio_n64 = sec2["singlet_flattening_N1_to_N64"]["N=64"]["P_growth_ratio_k6_over_k1"]
    wkb_rms = sec2["n1_quartic_bmfa_failure"]["wkb_rms"]
    p025_nar = sec2["interacting_planar_1mqm"]["g=0.25"]["res12_x2_narrowing_pct"]
    p100_nar = sec2["interacting_planar_1mqm"]["g=1.00"]["res12_x2_narrowing_pct"]
    geom = sec4["d2_su2_n2_sympy_geometry"]
    bw_conv = sec2["n1_quartic_bmfa_failure"]["band_width_convergence"]
    hi_t = sec4["d1_su2_n2_high_temp_neumann_counterexample"]
    hi_t_free = hi_t["free_halfline_neumann"]
    hi_t_b1 = hi_t["interacting_g_rad_0.25"]["beta=1.00"]
    hi_t_b025 = hi_t["interacting_g_rad_0.25"]["beta=0.25"]

    independent_verifications = {
        "anharmonic_1d_matkms_and_qics_bracket_ed": (
            sec1["K2"]["gr5_x2"][0] <= ed_x2 <= sec1["K2"]["gr5_x2"][1]
            and sec1["K2"]["qics_x2"][0] <= ed_x2 <= sec1["K2"]["qics_x2"][1]
            and sec1["K3"]["gr5_x2"][0] <= ed_x2 <= sec1["K3"]["gr5_x2"][1]
            and sec1["K2"]["gr5_x2"][0] <= sec1["K2"]["qics_x2"][0] + 1e-6
            and sec1["K2"]["qics_x2"][1] <= sec1["K2"]["gr5_x2"][1] + 1e-6
            and sec1["K2"]["qics_status_min"] == "optimal"
            and sec1["K2"]["qics_status_max"] == "optimal"
            and k3_gr5_w < k2_gr5_w < 0.15 * k2_sc_w
            and k3_gr5_w < 0.03 * k3_sc_w
        ),
        "anharmonic_1d_2step_resolvent_narrows_and_brackets": (
            res_all_bracket
            and sec1["resolvent_2step_mu2"]["qics_x2"][0] <= ed_x2 <= sec1["resolvent_2step_mu2"]["qics_x2"][1]
            and sec1["resolvent_2step_mu2"]["width_after"] < sec1["resolvent_2step_mu2"]["width_before"]
        ),
        "anharmonic_1d_continuous_sos_globally_certified": sos_1d_all_bracket,
        "toy_yukawa_6x6_zero_contamination_and_realification": (
            sec1["toy_yukawa_6x6"]["yukawa_contamination"] <= 1e-14
            and sec1["toy_yukawa_6x6"]["realification_max_imag"] <= 1e-14
            and sec1["toy_yukawa_6x6"]["kms_min_eig"] >= -1e-10
            and sec1["toy_yukawa_6x6"]["x2_shift_from_free_boson"] > 0.05
        ),
        "bmfa_singlet_flattening_and_n1_failure_convergence": (
            p_ratio_n64 < 0.8 * p_ratio_n1
            and abs(sec2["canonical_n2_slater_comparison"]["occ_sum"] - 2.0) < 1e-13
            and wkb_rms["gamma=0.75"] < 0.1 * wkb_rms["gamma=0.50"]
            and wkb_rms["gamma=0.75"] < 0.1 * wkb_rms["gamma=1.00"]
            and sec2["n1_quartic_bmfa_failure"]["delta_n12"] > 1.05
            and all(bw_conv[k]["delta_n13"] > 1.0 for k in bw_conv)
            and all(bw_conv[f"band={b}"]["delta_n13"] > 1.1 for b in (13, 17, 21))
            and sec2["n1_quartic_bmfa_failure"]["cutoff_convergence_diff"] < 1e-7
            and sec2["n1_quartic_bmfa_failure"]["band_13_to_21_delta13_diff"] < 1e-3
            and sec2["n1_quartic_bmfa_failure"]["band_17_to_21_delta13_diff"] < 1e-9
        ),
        "planar_1mqm_cx3x3_identity_and_res12_narrowing": (
            cx3x3_all_exact
            and p025_nar > 15.0
            and p100_nar > 15.0
        ),
        "open_index_gauge_kms_fails_singlet_while_conn_saturates": (
            sec3["singlet_excluded_by_open_index_kms"]
            and abs(sec3["open_index_gr5_x2"][0] - sec3["ungauged_exact_x2"]) < 1e-4
            and sec3["connected_single_trace_kms_residual_ungauged"] < 1e-13
            and sec3["connected_single_trace_kms_residual_singlet"] < 1e-13
            and sec3["connected_singlet_n2_comm_err"] < 1e-12
            and sec3["connected_ungauged_a00_analytic_err"] < 1e-13
        ),
        "finite_n_vandermonde_su2_branches_and_ambient_3d_cone": (
            (not sec4["d1_vandermonde_pole_cancellation"]["N=2"]["has_pole"])
            and (not sec4["d1_vandermonde_pole_cancellation"]["N=3"]["has_pole"])
            and su2_all_ok
        ),
        "d1_su2_n2_ambient_3d_lmi_low_t_exclusion_vs_high_t_neumann_counterexample": (
            all(
                d["ambient_3d_cone_separates_branches"]
                and d["ambient_3d_cone_sdp_excludes_neumann"]
                for d in sec4["d1_su2_n2_schmudgen_kms"].values()
            )
            and hi_t_free["f_at_beta_star_minus_9_over_4_abs_err"] < 1e-14
            and hi_t_free["excluded_at_beta_1.00"]
            and hi_t_free["not_excluded_at_beta_0.50"]
            and hi_t_free["not_excluded_at_beta_0.25"]
            and (not hi_t_b1["primary_n180_neumann_satisfies_3d_cone"])
            and hi_t_b1["primary_n180_neumann_r2_p2_product"] < 0.4
            and hi_t_b1["max_abs_diff_n150_vs_n180"] < 1e-10
            and hi_t_b025["primary_n180_neumann_satisfies_3d_cone"]
            and hi_t_b025["primary_n180_neumann_r2_p2_product"] > 3.2
            and hi_t_b025["max_abs_diff_n150_vs_n180"] < 1e-10
            and hi_t_b025["per_basis_size"]["n_f=180"]["neumann_alg_identity_err"] < 1e-11
            and hi_t["ambient_3d_sdp_fails_to_exclude_neumann_at_beta_0.25"]
        ),
        "d2_su2_n2_exact_geometry_howe_weyl_and_shift_exclusion": (
            geom["inverse_metric_A_matches_cartesian"]
            and geom["detA_equals_16_u_plus_v_Delta2"]
            and geom["R_g_equals_6_over_u_plus_v"]
            and geom["V_pot_equals_exact_formula"]
            and geom["Du_shift_equals_minus3_plus_4_over_3"]
            and geom["Du_f_alpha_plus_3_f_alpha_is_zero"]
            and geom["R12_f_alpha_is_zero"]
            and geom["L2_log_Delta2_is_zero"]
            and geom["L2_f_alpha_equals_minus16_over_u_plus_v"]
            and geom["hyperspherical_inverse_metric_matches_diag"]
            and geom["H_fl_log_Delta2_is_zero"]
            and geom["R_12_log_Delta2_is_zero"]
            and geom["S_fl_log_Delta2_is_zero"]
            and geom["H_fl_f_alpha_equals_minus4_u_minus_v_over_u_plus_v"]
            and geom["S_fl_f_alpha_equals_minus8_w_over_u_plus_v"]
            and geom["H_fl_f_alpha_nonzero"]
            and geom["S_fl_f_alpha_nonzero"]
            and geom["cartesian_gl2_and_laplacian_match"]
            and geom["sl2_lie_brackets_exact"]
            and geom["howe_casimir_D1_general_d_matches"]
            and geom["howe_casimir_D1_twin_degeneracy_d3_eq_d1"]
            and geom["howe_casimir_D2_d3_matches_minus_9_over_2"]
            and geom["howe_casimir_D2_unique_global_min_at_d3"]
            and (not geom["weyl_limit_point_table"]["D=2"]["is_limit_point"])
            and geom["weyl_limit_point_table"]["D=3"]["is_limit_point"]
        ),
    }

    regression_checks = {
        "anharmonic_1d_ed_and_resolvent_narrowing_reference": (
            abs(ed_x2 - 0.513415) < 1e-5
            and abs(ed_H - 1.028577) < 1e-5
            and sec1["resolvent_2step_mu2"]["width_narrowing_pct"] > 20.0
        ),
        "planar_1mqm_and_canonical_n2_reference": (
            sec2["canonical_n2_slater_comparison"]["P_root_k1_canonical_slater"] > 0.8
            and sec2["interacting_planar_1mqm"]["g=0.25"]["level2_concave_certified"]["x2"][0] > 0.50
            and sec2["interacting_planar_1mqm"]["g=1.00"]["level2_concave_certified"]["x2"][0] > 0.34
        ),
    }

    verdict = {
        "independent_verifications": independent_verifications,
        "regression_checks": regression_checks,
    }

    return {
        "anharmonic_1d_and_yukawa": sec1,
        "bmfa_and_planar_1mqm": sec2,
        "open_index_gauge_kms_failure": sec3,
        "finite_n_gauge_trichotomy": sec4,
        "verdict": verdict,
    }


if __name__ == "__main__":
    res = run()
    for cat in ("independent_verifications", "regression_checks"):
        print(f"[{cat}]")
        for k, v in res["verdict"][cat].items():
            print(f"  {k}: {v}")
            assert v is True, f"Tier 1 {cat} check FAILED: {k}"
    print("Tier 1 PASSED.")
