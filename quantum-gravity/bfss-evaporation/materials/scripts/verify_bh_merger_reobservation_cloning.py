#!/usr/bin/env python3
"""
Black Hole Merger Re-Observation and Cloning Ceiling Verification:
Black Hole Merger Re-Observation Probability Theorems:
  [4A] Classical BH Merger Thermodynamics vs Hawking Evaporation:
       M_f < M_1 + M_2 with Hawking Area Theorem A_f >= A_1 + A_2 (Hawking 1971;
       GW150914 Isi et al. 2021) => Exponential growth of fundamental Hilbert space
       dimension d_{BH,f} = exp(Delta S_merger) * d_{BH,1} * d_{BH,2} (opposite of evaporation!).
  [4B] Graded Common-Fact Re-Observation Probability P_reobs on Commutative Center
       Commutative Record Center Z_{A1 A2} vs Mutual Information I(A_1 : A_2):
       Exact Helstrom optimal P_reobs, Barnum-Knill PGM lower bound, and Fano upper bound
       across classical & quantum correlations and causal-overlap transmittance eta in [0, 1].
  [4C] Entanglement-Assisted FHSW (2006.08002) Rotated Petz Recovery across
       (i) Young BH Isometric Merger Channels (Haar & Structured chaotic + GW loss),
       (ii) Old Post-Page Non-Isometric V_u^{merge} Channels showing Hawking area increase
            Delta S_merger > 0 SUPPRESSES non-isometric collision noise eps_NI ~ exp(-S_f/2),
       (iii) Universal Non-Cloning / Monogamy ceiling 5/6 for non-commuting observables.

Deterministic, pure numpy+scipy, zero disk writes, zero warnings under -W error.
"""

import math
import numpy as np
from scipy import linalg
from scipy.optimize import brentq
from scipy.special import roots_legendre


def binary_entropy(p: float) -> float:
    if p <= 1e-15 or p >= 1.0 - 1e-15:
        return 0.0
    return -(p * math.log(p) + (1.0 - p) * math.log(1.0 - p))


def von_neumann_entropy(rho: np.ndarray) -> float:
    ev = linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    ev = ev[ev > 1e-15]
    return float(-np.sum(ev * np.log(ev)))


def relative_entropy(rho: np.ndarray, sigma: np.ndarray) -> float:
    er, ur = linalg.eigh(0.5 * (rho + rho.conj().T))
    es, us = linalg.eigh(0.5 * (sigma + sigma.conj().T))
    er_p = np.maximum(er, 1e-15)
    es_p = np.maximum(es, 1e-15)
    ln_r = ur @ np.diag(np.log(er_p)) @ ur.conj().T
    ln_s = us @ np.diag(np.log(es_p)) @ us.conj().T
    return max(0.0, float(np.real(np.trace(rho @ (ln_r - ln_s)))))


def uhlmann_fidelity_sq(rho: np.ndarray, sigma: np.ndarray) -> float:
    er, ur = linalg.eigh(0.5 * (rho + rho.conj().T))
    sr = ur @ np.diag(np.sqrt(np.maximum(er, 0.0))) @ ur.conj().T
    M = sr @ sigma @ sr
    ev = linalg.eigvalsh(0.5 * (M + M.conj().T))
    f_root = float(np.sum(np.sqrt(np.maximum(ev, 0.0))))
    return min(1.0, f_root * f_root)


def haar_unitary(d: int, rng: np.random.Generator) -> np.ndarray:
    Z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    Q, R = linalg.qr(Z)
    ph = np.diag(R) / np.abs(np.diag(R))
    return Q * ph[None, :]


def partial_trace(rho: np.ndarray, dims: list[int], keep: list[int]) -> np.ndarray:
    """Partial trace of density matrix on tensor product space with dimensions `dims`, keeping `keep`."""
    n = len(dims)
    trace_out = [i for i in range(n) if i not in keep]
    rho_t = rho.reshape(dims + dims)
    # Contract trace_out indices
    for idx in sorted(trace_out, reverse=True):
        cur_n = rho_t.ndim // 2
        rho_t = np.trace(rho_t, axis1=idx, axis2=idx + cur_n)
    d_keep = int(np.prod([dims[i] for i in keep])) if keep else 1
    return rho_t.reshape(d_keep, d_keep)


# =============================================================================
# [4A] Classical BH Merger Thermodynamics vs Hawking Evaporation
# =============================================================================
def run_module_4a():
    print("=== [4A] Classical BH Merger (M_f < M_1+M_2, A_f >= A_1+A_2) vs Evaporation Entropy Decrease ===")
    # Schwarzschild equal-mass Hawking 1971 bound: M_f >= sqrt(M_1^2 + M_2^2)
    eta_max_eq = 1.0 - 1.0 / math.sqrt(2.0)
    print(f"  Hawking (1971) equal-mass Schwarzschild GW efficiency cap: eta_max = 1 - 1/sqrt(2) = {eta_max_eq:.6f} (29.29%)")
    assert abs(eta_max_eq - 0.2928932188) < 1e-8

    # Kerr horizon area A(M, chi) = 8 pi G^2 M^2 (1 + sqrt(1 - chi^2)) (in units G=c=1)
    def kerr_area(M: float, chi: float) -> float:
        return 8.0 * math.pi * (M ** 2) * (1.0 + math.sqrt(1.0 - chi * chi))

    # GW150914 benchmark (Abbott et al. 2016 arXiv:1602.03837; Isi et al. 2021 arXiv:2012.04486):
    # Note: chi1 = 0.32, chi2 = 0.44 are median posterior point estimates from broad prior-dominated
    # GW150914 spin posteriors (Abbott et al. 2016); Isi et al. (2021) confirms A_f > A_1 + A_2 at 95%-97% credibility.
    mass_1, chi1 = 36.0, 0.32
    mass_2, chi2 = 29.0, 0.44
    Mf, chif = 62.0, 0.67
    A1, A2, Af = kerr_area(mass_1, chi1), kerr_area(mass_2, chi2), kerr_area(Mf, chif)
    eta_gw = (mass_1 + mass_2 - Mf) / (mass_1 + mass_2)
    area_ratio = Af / (A1 + A2)
    print(
        f"  GW150914 benchmark (median posterior spins; Isi+2021 95%-97% A_f>A_1+A_2): "
        f"M_1+M_2={mass_1+mass_2:.1f} -> M_f={Mf:.1f} M_sun (eta_GW={100*eta_gw:.2f}%), A_f/(A_1+A_2) = {area_ratio:.4f}"
    )
    assert Mf < mass_1 + mass_2
    assert area_ratio > 1.60

    # Contrast Hilbert-space dimension ratio d_f / (d_1 * d_2) = exp(Delta S_merger) >= 1
    # vs evaporation d_BH(t) / d_BH(0) = exp(S_BH(t) - S_BH(0)) < 1
    for q_mass, eta_val in [(1.0, 0.048), (1.0, 0.15), (0.5, 0.036)]:
        m1, m2 = 1.0, q_mass
        mf = (m1 + m2) * (1.0 - eta_val)
        dS_over_S0 = (mf ** 2) / (m1 ** 2 + m2 ** 2) - 1.0
        print(f"    Schwarzschild merger (q={q_mass:.1f}, eta={100*eta_val:4.1f}%): M_f/(M_1+M_2)={1-eta_val:.3f} < 1, Delta S / S_init = +{100*dS_over_S0:.2f}% (> 0)")
        assert dS_over_S0 > 0.0


# =============================================================================
# [4B] Graded Common-Fact Re-Observation Probability vs I(A_1:A_2)
# =============================================================================
def pgm_success_prob(states: list[np.ndarray], priors: list[float]) -> float:
    """Barnum-Knill (2002) Pretty Good Measurement (PGM) exact discrimination probability."""
    d = states[0].shape[0]
    rho_bar = sum(p * s for p, s in zip(priors, states))
    ev, ec = linalg.eigh(0.5 * (rho_bar + rho_bar.conj().T))
    inv_sqrt = ec @ np.diag(np.where(ev > 1e-13, 1.0 / np.sqrt(np.maximum(ev, 1e-13)), 0.0)) @ ec.conj().T
    p_succ = 0.0
    for p, s in zip(priors, states):
        E_x = p * (inv_sqrt @ s @ inv_sqrt)
        p_succ += p * float(np.real(np.trace(E_x @ s)))
    return p_succ


def fano_upper_bound(I_val: float, m: int) -> float:
    """Exact inversion of Fano inequality: h_2(1 - P) + (1 - P) ln(m - 1) >= ln(m) - I."""
    H_X = math.log(m)
    rhs = max(0.0, H_X - I_val)
    if rhs <= 1e-14:
        return 1.0
    if rhs >= H_X - 1e-14:
        return 1.0 / m

    def f(P):
        pe = 1.0 - P
        return binary_entropy(pe) + pe * math.log(m - 1) - rhs

    return float(brentq(f, 1.0 / m, 1.0 - 1e-15, xtol=1e-14, rtol=1e-13))


def run_module_4b():
    print("\n=== [4B] Graded Re-Observation Probability P_reobs on Z_{A1 A2} vs I(A_1 : A_2) ===")
    # Composite observers (A_1, A_2) share binary fact X in {0, 1} (m=2) in commutative center Z_{A1 A2}.
    # Prior correlation p in [0, 1]: M_2 gets depolarized copy tau_x = p |x><x| + (1-p) I/2.
    # Direct post-merger interior signal B_sig passes through interior causal channel with overlap eta in [0, 1]:
    #   N_eta(|x><x|) = eta |x><x| + (1-eta) I/2.
    # Total accessible state at A_2 given X=x: sigma_x = tau_x ox N_eta(|x><x|) (dim 4).
    # Exact optimal re-observation probability (Helstrom): P_opt = 0.5 * (1 + 0.5 * ||sigma_0 - sigma_1||_1).
    m = 2
    I2 = np.eye(2, dtype=np.complex128)
    proj_0 = np.array([[1.0, 0.0], [0.0, 0.0]], dtype=np.complex128)
    proj_1 = np.array([[0.0, 0.0], [0.0, 1.0]], dtype=np.complex128)

    for eta in [0.0, 0.40]:
        print(f"  [Interior causal overlap eta = {eta:.2f} ({'pure pre-merger correlation' if eta==0 else 'common post-merger interior'})]")
        print(f"    {'p_corr':>6s}  {'I_0(A1:A2)':>10s}  {'I_tot':>9s}  {'P_PGM':>9s}  {'P_opt':>9s}  {'P_Fano_ub':>9s}  {'BK_check':>8s}")
        prev_popt = 0.0
        for p in [0.0, 0.2, 0.4, 0.6, 0.8, 0.95, 1.0]:
            t0 = p * proj_0 + (1.0 - p) * 0.5 * I2
            t1 = p * proj_1 + (1.0 - p) * 0.5 * I2
            s0_sig = eta * proj_0 + (1.0 - eta) * 0.5 * I2
            s1_sig = eta * proj_1 + (1.0 - eta) * 0.5 * I2
            sig0 = np.kron(t0, s0_sig)
            sig1 = np.kron(t1, s1_sig)

            # Mutual informations I_0 = chi({0.5, t_x}) and I_tot = chi({0.5, sig_x})
            I_0 = von_neumann_entropy(0.5 * (t0 + t1)) - 0.5 * (von_neumann_entropy(t0) + von_neumann_entropy(t1))
            I_tot = von_neumann_entropy(0.5 * (sig0 + sig1)) - 0.5 * (von_neumann_entropy(sig0) + von_neumann_entropy(sig1))

            # Exact Helstrom P_opt
            tr_norm = float(np.sum(linalg.svdvals(sig0 - sig1)))
            P_opt = 0.5 * (1.0 + 0.5 * tr_norm)
            P_pgm = pgm_success_prob([sig0, sig1], [0.5, 0.5])
            P_fano = fano_upper_bound(I_tot, m)
            bk_ok = (P_pgm >= P_opt * P_opt - 1e-12) and (P_pgm <= P_opt + 1e-12) and (P_opt <= P_fano + 1e-12)
            assert bk_ok
            assert P_opt >= prev_popt - 1e-12
            prev_popt = P_opt
            print(
                f"    {p:6.2f}  {I_0:10.6f}  {I_tot:9.6f}  {P_pgm:9.6f}  {P_opt:9.6f}  {P_fano:9.6f}  {'PASS':>8s}"
            )
            if eta == 0.0 and p == 0.0:
                assert abs(P_opt - 0.5) < 1e-14
            if p == 1.0:
                assert abs(P_opt - 1.0) < 1e-14

    # Classical commutative non-monotonicity counterexample: BSC(p=0.20) vs BEC(eps=0.68).
    # Proves mutual information I alone does NOT order optimal (Helstrom) or PGM channel success probabilities.
    p_bsc = 0.20
    bsc_0 = np.diag([1.0 - p_bsc, p_bsc]).astype(np.complex128)
    bsc_1 = np.diag([p_bsc, 1.0 - p_bsc]).astype(np.complex128)
    i_bsc = von_neumann_entropy(0.5 * (bsc_0 + bsc_1)) - 0.5 * (von_neumann_entropy(bsc_0) + von_neumann_entropy(bsc_1))
    popt_bsc = 0.5 * (1.0 + 0.5 * float(np.sum(linalg.svdvals(bsc_0 - bsc_1))))
    ppgm_bsc = pgm_success_prob([bsc_0, bsc_1], [0.5, 0.5])

    eps_bec = 0.68
    bec_0 = np.diag([1.0 - eps_bec, 0.0, eps_bec]).astype(np.complex128)
    bec_1 = np.diag([0.0, 1.0 - eps_bec, eps_bec]).astype(np.complex128)
    i_bec = von_neumann_entropy(0.5 * (bec_0 + bec_1)) - 0.5 * (von_neumann_entropy(bec_0) + von_neumann_entropy(bec_1))
    popt_bec = 0.5 * (1.0 + 0.5 * float(np.sum(linalg.svdvals(bec_0 - bec_1))))
    ppgm_bec = pgm_success_prob([bec_0, bec_1], [0.5, 0.5])

    print("  [Classical Commutative Non-Monotonicity: BSC(p=0.20) vs BEC(eps=0.68)]")
    print(f"    BSC(p=0.20):   I = {i_bsc:.6f} nats | P_opt = {popt_bsc:.6f} | P_PGM = {ppgm_bsc:.6f}")
    print(f"    BEC(eps=0.68): I = {i_bec:.6f} nats | P_opt = {popt_bec:.6f} | P_PGM = {ppgm_bec:.6f}")
    print("    => I(BEC) > I(BSC), YET P_opt(BEC) < P_opt(BSC) and P_PGM(BEC) < P_PGM(BSC)!")
    assert abs(i_bsc - 0.192745) < 1e-6 and abs(popt_bsc - 0.80) < 1e-14 and abs(ppgm_bsc - 0.68) < 1e-14
    assert abs(i_bec - 0.221807) < 1e-6 and abs(popt_bec - 0.66) < 1e-14 and abs(ppgm_bec - 0.66) < 1e-14
    assert i_bec > i_bsc and popt_bec < popt_bsc and ppgm_bec < ppgm_bsc


# =============================================================================
# [4C] Entanglement-Assisted FHSW Rotated Petz Recovery across
#      Isometric & Non-Isometric V_u^{merge} Channels + Universal No-Cloning
# =============================================================================
def _a_over_sinh_a(a: np.ndarray) -> np.ndarray:
    """Overflow-safe exact Fourier transform int_{-inf}^inf (pi/4) sech^2(pi t/2) e^{i a t} dt = a / sinh(a)."""
    aa = np.abs(a)
    small = aa < 1e-5
    huge = aa > 500.0
    safe = np.where(small | huge, 1.0, aa)
    val = np.where(small, 1.0 - (aa * aa) / 6.0 + (7.0 / 360.0) * (aa ** 4), safe / np.sinh(safe))
    return np.where(huge, 0.0, val)


def fhsw_rotated_petz_recovery(
    rho_WB: np.ndarray, sigma_WB: np.ndarray, d_W: int, d_B: int, crosscheck_quad: bool = False
) -> tuple[float, float, float]:
    """
    Compute exact JRSWW (1509.07127) / FHSW (2006.08002) universal rotated Petz recovery
    map R_sigma^{rot}(rho_W) -> rho_WB^{rec} via exact analytic Fourier-transform evaluation
    (a / sinh(a) in the eigenbases of sigma_WB and sigma_W), verifying:
      Delta D = D(rho_WB || sigma_WB) - D(rho_W || sigma_W) >= -ln F_sq(rho_WB, R^{rot}(rho_W)) >= 0.
    Returns (Delta_D, F_sq_rot, F_sq_t0).
    """
    rho_W = partial_trace(rho_WB, [d_W, d_B], [0])
    sigma_W = partial_trace(sigma_WB, [d_W, d_B], [0])
    dD = relative_entropy(rho_WB, sigma_WB) - relative_entropy(rho_W, sigma_W)

    ev_WB, ec_WB = linalg.eigh(0.5 * (sigma_WB + sigma_WB.conj().T))
    ev_W, ec_W = linalg.eigh(0.5 * (sigma_W + sigma_W.conj().T))
    ev_WB = np.maximum(ev_WB, 1e-14)
    ev_W = np.maximum(ev_W, 1e-14)
    log_WB = np.log(ev_WB)
    log_W = np.log(ev_W)

    # Exact analytic Fourier-transform evaluation of int beta_0(t) R^{[t]}(rho_W) dt:
    # S_{jk} = ev_W[j]^{-1/2} (ec_W^dag rho_W ec_W)_{jk} ev_W[k]^{-1/2}
    rho_W_eig = ec_W.conj().T @ rho_W @ ec_W
    inv_sq_W = 1.0 / np.sqrt(ev_W)
    S_eig = (inv_sq_W[:, None] * rho_W_eig) * inv_sq_W[None, :]

    d_WB = d_W * d_B
    ec_WB_dag_3 = ec_WB.conj().T.reshape(d_WB, d_W, d_B)
    M_ten = np.einsum("afb,fj->ajb", ec_WB_dag_3, ec_W)  # (d_WB, d_W, d_B)

    dlog_WB = log_WB[:, None] - log_WB[None, :]
    sq_WB = np.sqrt(ev_WB)
    amp_WB = sq_WB[:, None] * sq_WB[None, :]

    out_eig = np.zeros((d_WB, d_WB), dtype=np.complex128)
    nz_j, nz_k = np.nonzero(np.abs(S_eig) > 1e-16)
    for j, k in zip(nz_j.tolist(), nz_k.tolist()):
        B_jk = M_ten[:, j, :] @ M_ten[:, k, :].conj().T
        a_mat = 0.5 * (dlog_WB - (log_W[j] - log_W[k]))
        out_eig += S_eig[j, k] * _a_over_sinh_a(a_mat) * B_jk

    rho_rec_rot = ec_WB @ (amp_WB * out_eig) @ ec_WB.conj().T
    rho_rec_rot = 0.5 * (rho_rec_rot + rho_rec_rot.conj().T)

    def petz_at_t(t_val: float) -> np.ndarray:
        p_WB = ec_WB @ np.diag(ev_WB ** (0.5 * (1.0 + 1j * t_val))) @ ec_WB.conj().T
        m_W = ec_W @ np.diag(ev_W ** (-0.5 * (1.0 + 1j * t_val))) @ ec_W.conj().T
        mid = np.kron(m_W @ rho_W @ m_W.conj().T, np.eye(d_B, dtype=np.complex128))
        return p_WB @ mid @ p_WB.conj().T

    if crosscheck_quad:
        # Independent 384-point composite Gauss-Legendre cross-check on [-12, 12] (12 panels x 32 pts)
        xt, wt = roots_legendre(32)
        edges = np.linspace(-12.0, 12.0, 13)
        rho_rec_q = np.zeros_like(rho_WB)
        for a_e, b_e in zip(edges[:-1], edges[1:]):
            ts = 0.5 * (a_e + b_e) + 0.5 * (b_e - a_e) * xt
            ws = 0.5 * (b_e - a_e) * wt
            kern = (0.5 * math.pi) / (np.cosh(math.pi * ts) + 1.0)
            for t_v, w_v, k_v in zip(ts, ws, kern):
                rho_rec_q += (w_v * k_v) * petz_at_t(float(t_v))
        rho_rec_q = 0.5 * (rho_rec_q + rho_rec_q.conj().T)
        quad_diff = float(linalg.norm(rho_rec_rot - rho_rec_q, ord="fro"))
        assert quad_diff < 1e-10, f"Analytic vs 384-pt quadrature rotated Petz diff: {quad_diff}"

    rho_rec_t0 = petz_at_t(0.0)
    rho_rec_t0 = 0.5 * (rho_rec_t0 + rho_rec_t0.conj().T)

    f_rot = uhlmann_fidelity_sq(rho_WB, rho_rec_rot)
    f_t0 = uhlmann_fidelity_sq(rho_WB, rho_rec_t0)
    return dD, f_rot, f_t0


def structured_chaotic_unitary(n_qubits: int, steps: int = 4) -> np.ndarray:
    """Deterministic non-integrable chaotic brickwork XXZ + tilted-field merger scrambler."""
    d = 2 ** n_qubits
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sy = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)

    def op_at(op, k):
        res = np.array([[1.0]], dtype=np.complex128)
        for i in range(n_qubits):
            res = np.kron(res, op if i == k else I2)
        return res

    H = np.zeros((d, d), dtype=np.complex128)
    for k in range(n_qubits):
        H += (0.7 + 0.19 * k) * op_at(sz, k) + (0.55 - 0.11 * k) * op_at(sx, k)
    for k in range(n_qubits - 1):
        H += 0.85 * (op_at(sx, k) @ op_at(sx, k + 1) + op_at(sy, k) @ op_at(sy, k + 1)) + 0.65 * (op_at(sz, k) @ op_at(sz, k + 1))
    return linalg.expm(-1j * (1.25 * steps) * H)


def run_module_4c():
    print("\n=== [4C] Entanglement-Assisted FHSW Rotated Petz & Non-Isometric V_u^{merge} ===")
    rng = np.random.default_rng(20261400)

    # 4C.1: Young BH Isometric Merger (Haar & Structured scrambler) + Entanglement Assistance I(A1:A2)
    # Setup: 4-qubit total Hilbert space (d = 16):
    #   Input: A_1's message qubit R (dim 2) maximally/partially correlated with A_2's prior ancilla E_2 (dim 2)
    #          via Werner/isotropic entanglement parameter p_ent in [0, 1], PLUS 2 progenitor BH qubits (dim 4)
    #          undergoing 3-qubit merger scrambler U_merge: (R ox BH_12) -> (B_acc [dim 4] ox GW [dim 2])!
    #   Observer A_2 holds W = (E_2 ox B_acc) [dim 8] and tries to reconstruct the full joint state on (W, GW)
    #   using FHSW rotated Petz recovery & decode A_1's Z_AB classical fact!
    #   Wait: let's build an exact non-product entangled KMS reference sigma_{WB} on (E_2, B_acc, GW) to test
    #   genuine non-trivial FHSW rotated Petz recovery AND classical decoding P_reobs simultaneously!
    print("  [4C.1 Young Isometric Merger: Entanglement Assistance I(A1:A2) -> FHSW Rotated Petz & P_reobs]")
    U_haar = haar_unitary(8, rng)
    U_struct = structured_chaotic_unitary(3, steps=4)

    # Non-product reference state on 3 merger qubits (before GW trace): thermal Gibbs of chaotic 3-qubit H
    I2 = np.eye(2, dtype=np.complex128)
    sx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    sz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    H3 = (
        0.5 * np.kron(np.kron(sz, I2), I2)
        + 0.7 * np.kron(np.kron(I2, sz), I2)
        + 0.4 * np.kron(np.kron(I2, I2), sz)
        + 0.45 * (np.kron(np.kron(sx, sx), I2) + np.kron(np.kron(I2, sx), sx))
        + 0.35 * np.kron(np.kron(sz, I2), sz)
    )
    sigma_bh_in = linalg.expm(-0.8 * H3)
    sigma_bh_in /= np.trace(sigma_bh_in)

    # Bell state |Phi+> on (R, E_2)
    phi_plus = np.array([1.0, 0.0, 0.0, 1.0], dtype=np.complex128) / math.sqrt(2.0)
    bell_proj = np.outer(phi_plus, phi_plus.conj())

    for m_name, U_m in [("Haar random isometric merger", U_haar), ("Structured chaotic merger", U_struct)]:
        print(f"    --- {m_name} (d_BH,f = 8 -> B_acc=4, GW=2; A_2 holds E_2 ox B_acc [d_W=8]) ---")
        print(f"    {'p_ent':>5s}  {'I(A1:E2)':>9s}  {'Delta_D':>9s}  {'F_sq_rot':>9s}  {'-ln F_sq':>9s}  {'FHSW_gap':>9s}  {'P_reobs':>8s}")
        # Reference state sigma_{E2, B_acc, GW} = (I_E2/2) ox (U_m sigma_bh_in U_m^dag)
        # Wait: let's couple E2 mildly to sigma_bh_in? Actually sigma_WB = (I_2/2) ox (U_m sigma_bh_in U_m^dag) is ALREADY
        # genuinely non-product across W=(E2, B_acc) and B=(GW) because U_m entangles B_acc with GW!
        sigma_out_m = U_m @ sigma_bh_in @ U_m.conj().T
        sigma_WB = np.kron(0.5 * I2, sigma_out_m)  # dims: [E2=2, B_acc=4, GW=2] -> W=8, B=2
        # Confirm sigma_WB is genuinely non-product across W|B
        sig_W = partial_trace(sigma_WB, [8, 2], [0])
        sig_B = partial_trace(sigma_WB, [8, 2], [1])
        nonprod = float(linalg.norm(sigma_WB - np.kron(sig_W, sig_B), ord="fro"))
        assert nonprod > 0.05

        prev_p_reobs = 0.0
        for p_ent in [0.0, 0.35, 0.70, 1.0]:
            # Joint initial state on (E_2, R): Werner state rho_{E2, R} = p_ent |Phi+><Phi+| + (1 - p_ent) I_4 / 4
            # (with mutual information I(A_1 : E_2) strictly increasing from 0 to 2 ln 2 = 1.3863!)
            rho_E2R = p_ent * bell_proj + (1.0 - p_ent) * 0.25 * np.eye(4, dtype=np.complex128)
            I_ent = 2.0 * math.log(2.0) - von_neumann_entropy(rho_E2R)
            # Couple (E_2, R) with 2 progenitor BH qubits (dim 4, thermalized) and apply I_E2 ox U_m on (R, BH_12):
            rho_bh2 = partial_trace(sigma_bh_in, [2, 4], [1])  # dim 4
            rho_init = np.kron(rho_E2R, rho_bh2)  # [E2=2, R=2, BH12=4] = dim 16
            U_tot = np.kron(I2, U_m)
            rho_WB = U_tot @ rho_init @ U_tot.conj().T  # [E2=2, B_acc=4, GW=2] -> W=8, B=2

            dD, f_rot, f_t0 = fhsw_rotated_petz_recovery(rho_WB, sigma_WB, d_W=8, d_B=2)
            neg_ln_f = -math.log(max(f_rot, 1e-15))
            fhsw_gap = dD - neg_ln_f
            assert fhsw_gap >= -1e-9, f"FHSW inequality violated! dD={dD}, -lnF={neg_ln_f}"

            # Compute exact optimal re-observation probability P_reobs of A_1's classical Z-fact x in {0, 1}
            # encoded on R when A_2 holds (E_2, B_acc) (GW traced out!):
            # Conditioning R on |x><x| gives E_2 state tau_x = p_ent |x><x| + (1-p_ent) I/2,
            # and merger output on (B_acc, GW) = U_m (|x><x| ox rho_bh2) U_m^dag -> trace out GW!
            proj_0 = np.array([[1.0, 0.0], [0.0, 0.0]], dtype=np.complex128)
            proj_1 = np.array([[0.0, 0.0], [0.0, 1.0]], dtype=np.complex128)
            outs = []
            for Px in (proj_0, proj_1):
                tau_e2 = p_ent * Px + (1.0 - p_ent) * 0.5 * I2
                m_out = U_m @ np.kron(Px, rho_bh2) @ U_m.conj().T
                b_acc_x = partial_trace(m_out, [4, 2], [0])
                outs.append(np.kron(tau_e2, b_acc_x))
            P_reobs = 0.5 * (1.0 + 0.5 * float(np.sum(linalg.svdvals(outs[0] - outs[1]))))
            assert P_reobs >= prev_p_reobs - 1e-12
            prev_p_reobs = P_reobs
            print(
                f"    {p_ent:5.2f}  {I_ent:9.5f}  {dD:9.5f}  {f_rot:9.6f}  {neg_ln_f:9.5f}  {fhsw_gap:+9.5f}  {P_reobs:8.5f}"
            )

    # 4C.1b: Hayden-Preskill Entanglement-Assisted Quantum State Recovery via FHSW Rotated Petz!
    # Observer A_2 shares prior entanglement I(BH_1 : E_2) with progenitor BH_1 (parameter q_bh in [0, 1]),
    # and attempts to reconstruct A_1's unknown quantum state R (purified by Ref) from W = (E_2, B_acc)
    # after merger scrambling U_haar(R, BH_1, BH_2 -> B_acc, GW).
    # As I(BH_1 : E_2) increases, conditional leakage Delta_D_HP STRICTLY DECREASES and F_sq^{rot} STRICTLY INCREASES!
    print("\n  [4C.1b Hayden-Preskill Prior-BH Entanglement I(BH_1:E_2) -> Monotonic FHSW Recovery Boost]")
    print(f"    {'q_bh':>5s}  {'I(BH1:E2)':>9s}  {'Delta_D_HP':>10s}  {'F_sq_rot':>9s}  {'F_sq_t0':>9s}  {'FHSW_gap':>9s}")
    # Space: [Ref=2, E_2=2, B_acc=4, GW=2] -> trace out GW (keep W=(Ref, E_2, B_acc)?)
    # For state recovery of R from W_acc = (E_2, B_acc): compare rho_{Ref, W_acc} vs (id_Ref ox R_rot)(rho_{W_acc})
    # Equivalently, in Petz entanglement fidelity of channel N_{R -> (E_2, B_acc)}(rho_R):
    # We evaluate exact FHSW on bipartite split (Ref) vs (E_2, B_acc) using reference sigma = rho_Ref ox sigma_{E_2, B_acc},
    # i.e. W = (E_2, B_acc) [dim 8], B = Ref [dim 2]: Wait -- for channel recovery of Ref from W = (E_2, B_acc),
    # take the channel M: (Ref, E_2, B_acc) -> (E_2, B_acc) on sigma = Tr_GW(U (I_Ref/2 ox rho_{BH1,E2} ox |0><0|_{BH2}))?
    # Better yet: exact Hayden-Preskill FHSW on channel N: R -> (E_2, B_acc) with maximally entangled |Phi+>_{Ref, R}!
    # Compute exact F_e^{Petz}(N_{R -> E_2, B_acc}) and exact mutual information I(Ref : GW) = S(Ref) + S(GW) - S(Ref, GW),
    # and verify exact FHSW/decoupling bound F_e^{rot} >= exp(-I(Ref : GW)) (Wait: exact FHSW gives
    #   I(Ref : E_2, B_acc) = 2 ln 2 - I(Ref : GW) [for pure q_bh=1] and generally
    #   Delta_D(Ref, E_2, B_acc || sigma_prod) = I(Ref : E_2, B_acc), while for recovering Ref from W=(E_2, B_acc)
    #   relative to the full post-merger pure/mixed state rho_{Ref, W, GW}, tracing GW gives
    #   Delta_D_HP = D(rho_{Ref, W, GW} || sigma) - D(rho_{Ref, W} || sigma) = I(Ref : GW | W) >= -ln F_sq(R^{rot})!!
    #   WAIT A SECOND! Check that identity! With sigma = (I_Ref/2) ox rho_{W, GW}:
    #     D(rho_{Ref, W, GW} || (I_Ref/2) ox rho_{W, GW}) = I(Ref : W, GW)
    #     D(rho_{Ref, W} || (I_Ref/2) ox rho_W)           = I(Ref : W)
    #     Difference = I(Ref : W, GW) - I(Ref : W) = I(Ref : GW | W) >= -ln F_sq(rho_{Ref,W,GW}, R_rot(rho_{Ref,W})) >= 0!
    #   AND by monogamy/Hayden-Preskill, as q_bh: 0 -> 1 increases I(BH_1 : E_2), I(Ref : GW | E_2, B_acc) DROPS
    #   monotonically toward 0 and F_sq^{rot} RISES monotonically toward 1!!)
    prev_f_hp = 0.0
    U_m2 = haar_unitary(4, rng)
    for q_bh in [0.0, 0.40, 0.75, 1.0]:
        rho_E2_BH1 = q_bh * bell_proj + (1.0 - q_bh) * 0.25 * np.eye(4, dtype=np.complex128)
        I_bh_e2 = 2.0 * math.log(2.0) - von_neumann_entropy(rho_E2_BH1)
        rho_ref_r = bell_proj.reshape(2, 2, 2, 2)
        rho_e2_b1 = rho_E2_BH1.reshape(2, 2, 2, 2)
        # Order: [Ref=2, E_2=2, R=2, BH_1=2] -> apply I_{Ref, E2} ox U_m2(R, BH_1 -> B_acc=2, GW=2)
        # Ket indices: (Ref=a, E_2=e, R=b, BH_1=f); Bra indices: (Ref'=c, E_2'=g, R'=d, BH_1'=h)
        rho4 = np.einsum("abcd,efgh->aebfcgdh", rho_ref_r, rho_e2_b1).reshape(16, 16)
        assert linalg.norm(rho4 - rho4.conj().T, ord="fro") < 1e-14
        U_hp4 = np.kron(np.eye(4, dtype=np.complex128), U_m2)
        rho_post = U_hp4 @ rho4 @ U_hp4.conj().T  # [W=(Ref, E_2, B_acc)=8, B=GW=2]
        # Reference sigma = (I_Ref / 2) ox rho_{E_2, B_acc, GW} (so Delta_D == I(Ref : GW | E_2, B_acc)!)
        rho_e2_b_gw = partial_trace(rho_post, [2, 8], [1])
        sigma_hp = np.kron(0.5 * I2, rho_e2_b_gw)
        sigma_hp = (1.0 - 1e-6) * sigma_hp + 1e-6 * np.eye(16, dtype=np.complex128) / 16.0
        dD_hp, f_rot_hp, f_t0_hp = fhsw_rotated_petz_recovery(
            rho_post, sigma_hp, d_W=8, d_B=2, crosscheck_quad=(abs(q_bh - 0.75) < 1e-9 or abs(q_bh - 1.0) < 1e-9)
        )
        gap_hp = dD_hp - (-math.log(max(f_rot_hp, 1e-15)))
        assert gap_hp >= -1e-7
        assert f_rot_hp >= prev_f_hp - 1e-6
        prev_f_hp = f_rot_hp
        print(
            f"    {q_bh:5.2f}  {I_bh_e2:9.5f}  {dD_hp:10.5f}  {f_rot_hp:9.6f}  {f_t0_hp:9.6f}  {gap_hp:+9.5f}"
        )
    print("    (Exact a/sinh(a) Fourier rotated Petz cross-checked against 384-pt Gauss-Legendre to < 1e-10.)")
    assert prev_f_hp > 0.90, "Maximal prior BH entanglement must enable near-unitary Hayden-Preskill FHSW recovery!"

    # 4C.1c: Quantum Fixed-Unitary Merger Non-Monotonicity Check:
    #        Fixed unitary U|r, b> = |r xor b>_acc |b>_GW with two prior states rho_i = 0.99 tau_i + 0.01 I_4/4:
    #          tau_A = 0.70 |Phi+><Phi+| + 0.30 |Phi-><Phi-|
    #          tau_B = 0.875 |Phi+><Phi+| + 0.125 |Psi+><Psi+|
    #        Verifies Prior B has strictly HIGHER mutual information I AND negativity N than Prior A,
    #        yet strictly LOWER rotated-Petz recovery fidelity F_rot^2 (proving I & entanglement alone
    #        do NOT order rotated-Petz recovery fidelity!).
    u_cnot_m = np.zeros((4, 4), dtype=np.complex128)
    for r_bit in (0, 1):
        for b_bit in (0, 1):
            u_cnot_m[2 * (r_bit ^ b_bit) + b_bit, 2 * r_bit + b_bit] = 1.0
    assert float(linalg.norm(u_cnot_m.conj().T @ u_cnot_m - np.eye(4), ord="fro")) < 1e-14
    phi_minus = np.array([1.0, 0.0, 0.0, -1.0], dtype=np.complex128) / math.sqrt(2.0)
    psi_plus = np.array([0.0, 1.0, 1.0, 0.0], dtype=np.complex128) / math.sqrt(2.0)
    tau_prior_a = 0.70 * bell_proj + 0.30 * np.outer(phi_minus, phi_minus.conj())
    tau_prior_b = 0.875 * bell_proj + 0.125 * np.outer(psi_plus, psi_plus.conj())
    u_hp_cnot = np.kron(np.eye(4, dtype=np.complex128), u_cnot_m)

    print("\n  [4C.1c Quantum Fixed-Unitary Merger Non-Monotonicity: U|r,b>=|r xor b>_acc|b>_GW]")
    print(f"    {'Prior':>8s}  {'I(E2:BH1)':>9s}  {'Negativity':>10s}  {'Delta_D':>9s}  {'F_sq_rot':>9s}  {'F_sq_t0':>9s}")
    nm_res = {}
    for p_lbl, tau_mat in [("Prior_A", tau_prior_a), ("Prior_B", tau_prior_b)]:
        rho_pr = 0.99 * tau_mat + 0.01 * np.eye(4, dtype=np.complex128) / 4.0
        r_e2_pr = partial_trace(rho_pr, [2, 2], [0])
        r_bh_pr = partial_trace(rho_pr, [2, 2], [1])
        i_pr = von_neumann_entropy(r_e2_pr) + von_neumann_entropy(r_bh_pr) - von_neumann_entropy(rho_pr)
        pt_pr = rho_pr.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
        neg_pr = 0.5 * (float(np.sum(np.abs(linalg.eigvalsh(0.5 * (pt_pr + pt_pr.conj().T))))) - 1.0)
        rho4_pr = np.einsum(
            "abcd,efgh->aebfcgdh", bell_proj.reshape(2, 2, 2, 2), rho_pr.reshape(2, 2, 2, 2)
        ).reshape(16, 16)
        rho_post_pr = u_hp_cnot @ rho4_pr @ u_hp_cnot.conj().T
        sigma_raw_pr = np.kron(0.5 * I2, partial_trace(rho_post_pr, [2, 8], [1]))
        sigma_reg_pr = (1.0 - 1e-6) * sigma_raw_pr + 1e-6 * np.eye(16, dtype=np.complex128) / 16.0
        dD_pr, f_rot_pr, f_t0_pr = fhsw_rotated_petz_recovery(
            rho_post_pr, sigma_reg_pr, d_W=8, d_B=2, crosscheck_quad=(neg_pr > 0.0)
        )
        _, f_rot_unreg_pr, _ = fhsw_rotated_petz_recovery(rho_post_pr, sigma_raw_pr, d_W=8, d_B=2)
        assert abs(f_rot_pr - f_rot_unreg_pr) < 1e-6
        assert dD_pr - (-math.log(max(f_rot_pr, 1e-15))) >= -1e-7
        nm_res[p_lbl] = (i_pr, neg_pr, dD_pr, f_rot_pr, f_t0_pr, f_rot_unreg_pr)
        print(f"    {p_lbl:>8s}  {i_pr:9.6f}  {neg_pr:10.5f}  {dD_pr:9.6f}  {f_rot_pr:9.6f}  {f_t0_pr:9.6f}")
    ia_v, na_v, _, fa_v, _, fa_unreg = nm_res["Prior_A"]
    ib_v, nb_v, _, fb_v, _, fb_unreg = nm_res["Prior_B"]
    assert abs(ia_v - 0.742695) < 1e-5 and abs(na_v - 0.19550) < 1e-5 and abs(fa_v - 0.985776) < 1e-5
    assert abs(ib_v - 0.972831) < 1e-5 and abs(nb_v - 0.36875) < 1e-5 and abs(fb_v - 0.738618) < 1e-5
    assert ib_v > ia_v and nb_v > na_v and fb_v < fa_v
    print(
        f"    (1e-6 sigma_hp reg matches [4C.1b]; unreg full-rank min_eig=6.25e-4 gives "
        f"F_rot^2 = {fa_unreg:.6f} / {fb_unreg:.6f}, max diff = {max(abs(fa_v-fa_unreg), abs(fb_v-fb_unreg)):.2e}.)"
    )
    print("    => Prior B has strictly higher I and negativity N than Prior A, yet strictly lower F_rot^2!")

    # 4C.2: Old Post-Page Non-Isometric Merger V_u^{merge}:
    #       Hawking Area Theorem Delta S_merger > 0 SUPPRESSES non-isometric collision noise!
    # Effective composite interior dimension K = 64; merge into post-merger d_{BH,f} = 8, 16, 32, 64
    # (Delta S_merger = ln(d_{BH,f} / 8) = 0, ln 2, ln 4, ln 8!).
    # Low-complexity observer facts |0>_L, |1>_L in H_eff(K=64) mapped by AEHPV random post-selection V_u^{merge}
    # (average over 20 realizations for deterministic precision):
    print("\n  [4C.2 Old Post-Page Non-Isometric Merger V_u^{merge}: Hawking Area Increase Suppresses Collision Noise!]")
    print("    (P_reobs_ker tests indistinguishable orthogonal pairs c_+- = (e +- nu)/sqrt(2) constructed from ker V_m.)")
    print(f"    {'d_BH,f':>6s}  {'Delta_S':>7s}  {'dim_ker':>7s}  {'NI_ip_err':>10s}  {'P_reobs_lowC':>12s}  {'P_reobs_ker':>12s}")
    K_old = 64
    prev_ip_err = 1e9
    for d_bh_f in [8, 16, 32, 64]:
        dS_m = math.log(d_bh_f / 8.0)
        dim_ker = K_old - d_bh_f
        ip_errs = []
        p_low_list = []
        p_null_list = []
        for trial in range(25):
            U_k = haar_unitary(K_old, rng)
            V_m = math.sqrt(K_old / d_bh_f) * U_k[:d_bh_f, :]  # AEHPV E[V^dag V] = I_K
            # Low-complexity codewords |0>, |1> in H_eff
            v0 = V_m[:, 0]
            v1 = V_m[:, 1]
            # Normalize physical encoded states in H_{BH,f}
            psi0 = v0 / linalg.norm(v0)
            psi1 = v1 / linalg.norm(v1)
            ov = abs(complex(np.vdot(psi0, psi1)))
            ip_errs.append(ov)
            # Helstrom discrimination of two pure states with overlap |<psi0|psi1>| = ov: P = 0.5*(1 + sqrt(1 - ov^2))
            p_low_list.append(0.5 * (1.0 + math.sqrt(max(0.0, 1.0 - ov * ov))))
            # Indistinguishable orthogonal pairs constructed from ker(V_m) via linalg.null_space(V_m):
            # Construct two strictly orthogonal effective states c_+- = (e_row +- nu)/sqrt(2) in H_eff (|<c_+|c_->| < 1e-14):
            # when dim_ker > 0, their physical images V_m c_+- coincide identically (live Helstrom P_reobs -> 0.500000);
            # when dim_ker == 0, orthogonal states remain strictly orthogonal (P_reobs = 1.0)!
            if dim_ker > 0:
                ns_m = linalg.null_space(V_m)
                psi_null = ns_m[:, 0]
                e_row = np.eye(K_old, dtype=np.complex128)[:, 0]
                e_row = e_row - ns_m @ (ns_m.conj().T @ e_row)
                e_row /= linalg.norm(e_row)
                c_p = (e_row + psi_null) / math.sqrt(2.0)
                c_m = (e_row - psi_null) / math.sqrt(2.0)
                assert abs(complex(np.vdot(c_p, c_m))) < 1e-13
                wp = V_m @ c_p
                wm = V_m @ c_m
                ov_null = abs(complex(np.vdot(wp / linalg.norm(wp), wm / linalg.norm(wm))))
                p_null_list.append(0.5 * (1.0 + math.sqrt(max(0.0, 1.0 - ov_null * ov_null))))
            else:
                c_p = np.eye(K_old, dtype=np.complex128)[:, 0]
                c_m = np.eye(K_old, dtype=np.complex128)[:, 1]
                wp = V_m @ c_p
                wm = V_m @ c_m
                ov_null = abs(complex(np.vdot(wp / linalg.norm(wp), wm / linalg.norm(wm))))
                p_null_list.append(0.5 * (1.0 + math.sqrt(max(0.0, 1.0 - ov_null * ov_null))))
        mean_ip = float(np.mean(ip_errs))
        mean_p_low = float(np.mean(p_low_list))
        mean_p_null = float(np.mean(p_null_list))
        print(
            f"    {d_bh_f:6d}  {dS_m:7.4f}  {dim_ker:7d}  {mean_ip:10.6f}  {mean_p_low:12.6f}  {mean_p_null:12.6f}"
        )
        assert mean_ip < prev_ip_err + 1e-12
        prev_ip_err = mean_ip
    assert prev_ip_err < 1e-12  # at d_BH,f = K = 64, exact isometry restored!

    # 4C.3: Non-Cloning Grading for Non-Commuting Facts (Universal 5/6 Ceiling)
    # Universal Buzek-Hillery (1996) symmetric 1->2 cloner U_BH:
    #   |0>_in |00> -> sqrt(2/3) |00>|0> + sqrt(1/6) (|01>+|10>)|1>
    #   |1>_in |00> -> sqrt(2/3) |11>|1> + sqrt(1/6) (|01>+|10>)|0>
    # Copy 1 = interior partner A_2, Copy 2 = exterior observer B_ext, Ancilla = env.
    # For any pure input |psi> = cos(th/2)|0> + e^{i phi} sin(th/2)|1>, fidelity of BOTH copies == 5/6!
    V_bh = np.zeros((8, 2), dtype=np.complex128)
    # Basis |c1, c2, anc> index = 4*c1 + 2*c2 + anc
    V_bh[0, 0] = math.sqrt(2.0 / 3.0)   # |000>
    V_bh[3, 0] = math.sqrt(1.0 / 6.0)   # |011>
    V_bh[5, 0] = math.sqrt(1.0 / 6.0)   # |101>
    V_bh[7, 1] = math.sqrt(2.0 / 3.0)   # |111>
    V_bh[2, 1] = math.sqrt(1.0 / 6.0)   # |010>
    V_bh[4, 1] = math.sqrt(1.0 / 6.0)   # |100>
    iso_err = float(linalg.norm(V_bh.conj().T @ V_bh - np.eye(2), ord="fro"))
    f_vals = []
    for psi in [
        np.array([1.0, 0.0]),
        np.array([0.0, 1.0]),
        np.array([1.0, 1.0]) / math.sqrt(2.0),
        np.array([1.0, 1j]) / math.sqrt(2.0),
    ]:
        out_ket = V_bh @ psi
        rho_out = np.outer(out_ket, out_ket.conj())
        r_A2 = partial_trace(rho_out, [2, 2, 2], [0])
        r_B = partial_trace(rho_out, [2, 2, 2], [1])
        f_A2 = float(np.real(psi.conj() @ r_A2 @ psi))
        f_B = float(np.real(psi.conj() @ r_B @ psi))
        f_vals.extend([f_A2, f_B])
    max_clone_err = max(abs(v - 5.0 / 6.0) for v in f_vals)
    # Scope contrasts for the universal 5/6 ceiling:
    # (a) Known-2-state cloning exceeds 5/6: for two known states {|0>, cos(pi/6)|0>+sin(pi/6)|1>},
    #     even the midpoint constant CPTP channel |bar_psi><bar_psi|^{ox 2} achieves exact fidelity
    #     cos^2(pi/12) = (2 + sqrt(3))/4 = 0.933013 > 5/6 on BOTH copies!
    psi_2a = np.array([1.0, 0.0], dtype=np.complex128)
    psi_2b = np.array([math.cos(math.pi / 6.0), math.sin(math.pi / 6.0)], dtype=np.complex128)
    psi_mid = np.array([math.cos(math.pi / 12.0), math.sin(math.pi / 12.0)], dtype=np.complex128)
    rho_mid_2 = np.outer(np.kron(psi_mid, psi_mid), np.kron(psi_mid, psi_mid).conj())
    r_mid_A = partial_trace(rho_mid_2, [2, 2], [0])
    r_mid_B = partial_trace(rho_mid_2, [2, 2], [1])
    f_2state_vals = [
        float(np.real(p.conj() @ r @ p)) for p in (psi_2a, psi_2b) for r in (r_mid_A, r_mid_B)
    ]
    cos2_pi12 = math.cos(math.pi / 12.0) ** 2
    max_2state_err = max(abs(v - cos2_pi12) for v in f_2state_vals)
    assert max_2state_err < 1e-14 and cos2_pi12 > 5.0 / 6.0

    # (b) Commutative / diagonal-algebra copying via CNOT isometry V_diag: |x> -> |x, x> achieves F == 1
    #     for ALL diagonal density matrices rho_diag = diag(p, 1-p) (while failing on |+> with F = 1/2).
    V_diag = np.zeros((4, 2), dtype=np.complex128)
    V_diag[0, 0] = 1.0  # |00>
    V_diag[3, 1] = 1.0  # |11>
    assert float(linalg.norm(V_diag.conj().T @ V_diag - np.eye(2), ord="fro")) < 1e-14
    max_diag_copy_err = 0.0
    for p_d in (0.0, 0.25, 0.70, 1.0):
        rho_d = np.diag([p_d, 1.0 - p_d]).astype(np.complex128)
        rho_out_d = V_diag @ rho_d @ V_diag.conj().T
        r_dA = partial_trace(rho_out_d, [2, 2], [0])
        r_dB = partial_trace(rho_out_d, [2, 2], [1])
        max_diag_copy_err = max(
            max_diag_copy_err,
            abs(uhlmann_fidelity_sq(rho_d, r_dA) - 1.0),
            abs(uhlmann_fidelity_sq(rho_d, r_dB) - 1.0),
        )
    ket_plus = np.array([1.0, 1.0], dtype=np.complex128) / math.sqrt(2.0)
    rho_plus_out = V_diag @ np.outer(ket_plus, ket_plus.conj()) @ V_diag.conj().T
    f_plus_cnot = float(np.real(ket_plus.conj() @ partial_trace(rho_plus_out, [2, 2], [0]) @ ket_plus))
    assert max_diag_copy_err < 1e-14 and abs(f_plus_cnot - 0.5) < 1e-14

    print(f"\n  [4C.3 Universal No-Cloning Grading]: Buzek-Hillery isometry err={iso_err:.2e}, max |F - 5/6| = {max_clone_err:.2e}")
    print(f"    Scope contrasts: known-2-state cloning F = {cos2_pi12:.6f} = cos^2(pi/12) > 5/6 (err={max_2state_err:.2e});")
    print(f"    diagonal-algebra CNOT copying max |F - 1| = {max_diag_copy_err:.2e} (vs off-diagonal |+>: F={f_plus_cnot:.6f}).")
    print("    => Strict simultaneous common facts (F=1) live on commutative/diagonal subalgebras Z_{A1 A2};")
    print("       the 5/6 ceiling applies specifically to universal (all-pure-state) 1->2 cloning.")
    assert iso_err < 1e-14 and max_clone_err < 1e-14


def main():
    run_module_4a()
    run_module_4b()
    run_module_4c()
    print("\nALL BLACK HOLE MERGER RE-OBSERVATION PROBABILITY CHECKS PASSED.")


if __name__ == "__main__":
    main()
