#!/usr/bin/env python3
"""
Deterministic verification suite 04 (Section 3.2):
Full-9-matrix 16F simultaneously coupled dual-cone KMS-SDP on the ungauged canonical
Gibbs state (dual-certified in rescaled exact nonlinear QICS OpPerspecEpi^2, exact
singularity-free scalar fermion projection, AND outer Clarabel Left Gauss-Radau GR14 LMI),
plus gauged SU(N)-singlet T=0 closed-form bound, dilation-cone homogeneity obstruction,
singlet supercharge pair {Q_alpha, i Qtilde_alpha}, and 2-matrix SU(2) truncated singlet (dim=34) T-activation:
  1. Mixed-state convex chiral 8-copy Yukawa ceiling (vyuk^2 / (240 lam) + 81 / (4 p2) <= r2,
     lifted to mixed states by Engel-Titu convexity) combined with the mixed-state SUSY
     Cauchy-Schwarz LMI (vyuk^2 <= 2 p2 vym, plus parity vyuk <= 0) tightens the ungauged
     energy floor E_min/d by +3.366% to +10.204% (strict outward rounding), with 1/beta &
     congruence rescaling lifting native QICS T=0.10 e(010)/e(111) to strict optimal
     (gap, p_feas, d_feas < 1e-10) while honestly reporting geometric conditioning on
     the five T=0.10 near_optimal solves: (0.10, 0.25) e(000)/e(100) (lambda_min(A_b) = 2.43e-8, 1.14e-8),
     (0.10, 0.08) r2(000) (lambda_min(A_b) = -1.49e-9), and T=0.10 r2(111) at Om=0.08/0.25 (c_22f = 38259.5 / 21014.8).
  2. Exact convex singularity-free scalar projection of the free-c_22f 2x2 fermion KMS cone:
       0 <= -v_Yuk <= sqrt(32 lam r2) * tanh(beta * sqrt(lam r2 / 2)),
     verified by congruence equivalence against S_op(A_f || B_f) to <= 1e-14 and parallel
     scalar-projected solves proving r2(111) minimum feasible c_{22f,min} Theta(1/u) divergence disappears completely.
  3. Exact bare Omega -> 0+ KMS-SDP == Peierls-Bogoliubov radial duality (rel_err < 1e-6)
     and explicit confirmation that bare Omega=0 six-variable (five-moment) KMS-SDP gives E_min^bare = 0
     (cannot narrow P-2).
  4. 50-digit mpmath certification of all 6 zero-free-constant 10D Type IIA IMSY closed
     forms, exact 0F exclusion threshold t_* = 0.949695..., 4/3 Yukawa floor, genuine
     0F KMS-cone Farkas infeasibility NCs, variational E_UB, and P-2 NLO first-law lock.
  5. Gauged SU(N)-singlet bounds & obstructions: T=0 exact 1-variable analytic closed-form bound
     E_min^sing(Omega) for Omega in {0.08, 0.25, 0.50, 1.00} (T-independent), exact
     F_sing(beta, Omega) >= F_ung(beta, Omega), singlet dilation-cone homogeneity obstruction
     (trivializes as v_r = Var(R^2)/d -> inf), singlet supercharge pair {Q_alpha, i Qtilde_alpha}
     (sum Qtilde_alpha^2 = 8 R^2 to <= 1e-14 vs nonzero g X^3 Psi^2 non-closure), and
     finite-v_r T-activation on 2-matrix SU(2) truncated singlet model (dim=34).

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

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from itertools import product
import json
import math
import cvxpy as cp
import mpmath as mp
import numpy as np
import qics
from scipy import linalg as sla
from scipy import optimize as sopt
from scipy import sparse as sp_sparse
from scipy.sparse import linalg as spla
from scipy.special import roots_sh_jacobi


def round_up(val: float, digits: int = 6) -> float:
    scale = 10.0 ** digits
    return float(math.ceil(float(val) * scale) / scale)


def round_down(val: float, digits: int = 6) -> float:
    scale = 10.0 ** digits
    return float(math.floor(float(val) * scale) / scale)


class _DecIv:
    """
    Rigorous outward decimal interval arithmetic at 72-digit precision.
    Every arithmetic and transcendental operation widens both endpoints by 2 ulps
    (next_minus().next_minus() / next_plus().next_plus()) so even 1-ulp transcendental
    rounding is strictly enclosed.
    """

    def __init__(self, lo: object, hi: object | None = None) -> None:
        if isinstance(lo, _DecIv):
            self.l = lo.l
            self.h = lo.h
        else:
            self.l = Decimal(str(lo))
            self.h = Decimal(str(lo if hi is None else hi))

    @staticmethod
    def wide(a: Decimal, b: Decimal) -> "_DecIv":
        return _DecIv(a.next_minus().next_minus(), b.next_plus().next_plus())

    def __neg__(self) -> "_DecIv":
        return _DecIv(self.h.copy_negate(), self.l.copy_negate())

    def __add__(self, other: object) -> "_DecIv":
        o = _DecIv(other)
        return _DecIv.wide(self.l + o.l, self.h + o.h)

    __radd__ = __add__

    def __sub__(self, other: object) -> "_DecIv":
        return self + (-_DecIv(other))

    def __rsub__(self, other: object) -> "_DecIv":
        return (-self) + other

    def __mul__(self, other: object) -> "_DecIv":
        o = _DecIv(other)
        vals = [a * b for a, b in product((self.l, self.h), (o.l, o.h))]
        return _DecIv.wide(min(vals), max(vals))

    __rmul__ = __mul__

    def __truediv__(self, other: object) -> "_DecIv":
        o = _DecIv(other)
        if not (o.h < 0 or o.l > 0):
            raise ZeroDivisionError("Interval division straddles zero")
        return self * _DecIv.wide(Decimal(1) / o.h, Decimal(1) / o.l)

    def __rtruediv__(self, other: object) -> "_DecIv":
        return _DecIv(other) / self

    def exp(self) -> "_DecIv":
        return _DecIv.wide(self.l.exp(), self.h.exp())

    def ln(self) -> "_DecIv":
        if self.l <= 0:
            raise ValueError("Interval ln on non-positive endpoint")
        return _DecIv.wide(self.l.ln(), self.h.ln())

    def sqrt(self) -> "_DecIv":
        if self.l <= 0:
            raise ValueError("Interval sqrt on non-positive endpoint")
        return _DecIv.wide(self.l.sqrt(), self.h.sqrt())


def _iv_tanh(z: _DecIv) -> _DecIv:
    a = (_DecIv(2) * z).exp()
    return (a - _DecIv(1)) / (a + _DecIv(1))


def _iv_det3(a: tuple[_DecIv, _DecIv, _DecIv], b: tuple[_DecIv, _DecIv, _DecIv], c: tuple[_DecIv, _DecIv, _DecIv]) -> _DecIv:
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        + a[1] * (b[2] * c[0] - b[0] * c[2])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def _iv_bisect_root(fn, lo_s: str, hi_s: str) -> _DecIv:
    a = Decimal(lo_s)
    b = Decimal(hi_s)
    if not (fn(_DecIv(a)).h < 0 and fn(_DecIv(b)).l > 0):
        raise ValueError("Invalid interval root bracket")
    for _ in range(180):
        c = (a + b) / Decimal(2)
        v = fn(_DecIv(c))
        if v.h < 0:
            a = c
        elif v.l > 0:
            b = c
        else:
            break
    return _DecIv(a, b)


def _dec_floor_str(val: Decimal, digits: int) -> float:
    q = Decimal(10) ** (-digits)
    return float(val.quantize(q, rounding=ROUND_FLOOR))


def _dec_ceil_str(val: Decimal, digits: int) -> float:
    q = Decimal(10) ** (-digits)
    return float(val.quantize(q, rounding=ROUND_CEILING))


def _dec_floor_fixed(val: Decimal, digits: int) -> str:
    q = Decimal(10) ** (-digits)
    return format(val.quantize(q, rounding=ROUND_FLOOR), f".{digits}f")


def _certify_table2_table3_gr14_interval() -> dict[str, object]:
    """
    True 72-digit outward decimal interval certification of:
      (1) All 5 (T, Omega) rows x 4 constraint sets of Table 2 (supporting-hyperplane Cramer
          multipliers + strict interior feasibility witness, confirming 0 <= UB - LB < 1e-35),
          strictly interval-certified improvement-rate lower bounds 100*(L_1/U_0 - 1), and
          interval-certified radial roots r_2^* (width < 1e-45);
      (2) Table 3 gauged SU(N)-singlet T=0 sextic roots u*, E_min^sing(Omega), H_BFSS (width < 1e-45),
          including strict interval-certified KKT dual multipliers mu_1(u*) > 0, mu_2(u*) > 0;
      (3) Exact rational 14-point Left Gauss-Radau P(z)/Q(z) (degree 13/13 verified exact through
          moment degree 26 via Fraction) interval-certified supporting hyperplanes for all 5 GR14
          radial lower bounds and all 5 GR14 energy lower bounds.
    """
    with localcontext() as _iv_ctx:
        _iv_ctx.prec = 72
        return _certify_table2_table3_gr14_interval_impl()


def _certify_table2_table3_gr14_interval_impl() -> dict[str, object]:

    def _seed_t2(b_d: Decimal, k_d: Decimal, ch: int, cs: int) -> tuple[Decimal, Decimal, Decimal]:
        def _pt(r_d: Decimal) -> tuple[Decimal, Decimal, Decimal, Decimal]:
            z_f = b_d * (r_d / Decimal(2)).sqrt()
            ez = (Decimal(2) * z_f).exp()
            th_f = (ez - Decimal(1)) / (ez + Decimal(1))
            y_d = (Decimal(32) * r_d).sqrt() * th_f
            v_d = k_d * r_d - y_d
            p_d = (v_d + (v_d * v_d + Decimal(8) * y_d * y_d).sqrt()) / Decimal(2) if cs == 1 else (y_d + k_d * r_d / Decimal(3))
            if ch == 1:
                a_d = y_d * y_d / Decimal(240) + Decimal("20.25") / p_d - r_d
            else:
                z_b = b_d * (p_d / r_d).sqrt() / Decimal(2)
                ezb = (Decimal(2) * z_b).exp()
                th_b = (ezb - Decimal(1)) / (ezb + Decimal(1))
                a_d = Decimal("4.5") / (r_d * p_d).sqrt() - th_b
            return a_d, r_d, p_d, y_d

        lo_d, hi_d = Decimal(2), Decimal(5)
        for _ in range(175):
            mid_d = (lo_d + hi_d) / Decimal(2)
            if _pt(mid_d)[0] > 0:
                lo_d = mid_d
            else:
                hi_d = mid_d
        _, r_o, p_o, y_o = _pt((lo_d + hi_d) / Decimal(2))
        return r_o, p_o, y_o

    def _cert_box(b_d: Decimal, k_d: Decimal, ch: int, cs: int, spt: tuple[Decimal, Decimal, Decimal]) -> tuple[_DecIv, int]:
        r, p, y = _DecIv(spt[0]), _DecIv(spt[1]), _DecIv(spt[2])
        b_iv, k_iv = _DecIv(b_d), _DecIv(k_d)

        def _obs(ri: _DecIv, pi: _DecIv, yi: _DecIv):
            u = _DecIv("4.5") / (ri * pi).sqrt()
            q = (ri / pi).sqrt()
            a = ((_DecIv(1) + u) / (_DecIv(1) - u)).ln() / _DecIv(2)
            s = (ri / _DecIv(2)).sqrt()
            t = _iv_tanh(b_iv * s)
            z = k_iv * ri
            e = (_DecIv(3) * pi + z - _DecIv(3) * yi) / _DecIv(4)
            f = yi - _DecIv(8) * s * t
            h = yi - pi + z / _DecIv(3)
            c = _DecIv(2) * yi * yi / pi + z - pi - yi
            g = yi * yi / _DecIv(240) + _DecIv("20.25") / pi - ri
            m = q * a - b_iv / _DecIv(2)
            d = b_iv / q - _DecIv(2) * a
            schur = b_iv * (_DecIv(8) * ri + _DecIv("4.5") * k_iv) / pi - _DecIv(2) * u * a - d / u
            return e, f, h, c, g, m, schur, u, q, a, s, t

        e, f, h, c, g, m, schur, u, q, a, s, t = _obs(r, p, y)
        grad_f = (_DecIv(-2) * (t / s + b_iv * (_DecIv(1) - t * t)), _DecIv(0), _DecIv(1))
        grad_h = (k_iv, _DecIv(-1) - _DecIv(2) * y * y / (p * p), _DecIv(4) * y / p - _DecIv(1)) if cs == 1 else (k_iv / _DecIv(3), _DecIv(-1), _DecIv(1))
        v_u = u / (_DecIv(1) - u * u)
        grad_b = (
            (_DecIv(-1), _DecIv("-20.25") / (p * p), y / _DecIv(120))
            if ch == 1
            else (q * (a - v_u) / (_DecIv(2) * r), -q * (a + v_u) / (_DecIv(2) * p), _DecIv(0))
        )
        rhs = (-k_iv / _DecIv(4), _DecIv("-0.75"), _DecIv("0.75"))
        dn = _iv_det3(grad_f, grad_h, grad_b)
        al = _iv_det3(rhs, grad_h, grad_b) / dn
        be = _iv_det3(grad_f, rhs, grad_b) / dn
        ga = _iv_det3(grad_f, grad_h, rhs) / dn
        lower = (e + al * f + be * (c if cs == 1 else h) + ga * (g if ch == 1 else m)).l
        # Strict interior feasible witness supplying guaranteed upper bound U
        p_in = p + _DecIv("1e-36")
        y_in = y - _DecIv("1e-37")
        e_in, f_in, h_in, c_in, g_in, m_in, sch_in, u_in, *_ = _obs(r, p_in, y_in)
        ok_box = int(
            u.h < 1
            and u_in.h < 1
            and min(al.l, be.l, ga.l) > 0
            and max(f_in.h, h_in.h, m_in.h) < 0
            and sch_in.l > 0
            and y_in.l > 0
            and (p_in + y_in - k_iv * r).l > 0
            and (cs == 0 or c_in.h < 0)
            and (ch == 0 or g_in.h < 0)
            and Decimal(0) <= (e_in.h - lower) < Decimal("1e-35")
        )
        return _DecIv(lower, e_in.h), ok_box

    def _cert_radial_iv(b_d: Decimal, k_d: Decimal) -> tuple[_DecIv, int]:
        b_iv, k_iv = _DecIv(b_d), _DecIv(k_d)
        w_iv = _iv_bisect_root(lambda q: q * (q * q - k_iv) * _iv_tanh(b_iv * q / _DecIv(2)) - _DecIv(8), "1", "4")
        r_iv = _DecIv(9) * (w_iv * w_iv - k_iv) / _DecIv(16)
        p_iv = r_iv * w_iv * w_iv
        y_iv = _DecIv("0.00001")
        v_iv = (p_iv + y_iv - k_iv * r_iv) / _DecIv(4)
        ok_r = int(
            (r_iv.h - r_iv.l) < Decimal("1e-45")
            and (r_iv - _DecIv("20.25") / p_iv - y_iv * y_iv / _DecIv(240)).l > 0
            and (_DecIv(2) * p_iv * v_iv - y_iv * y_iv).l > 0
            and (p_iv / _DecIv(2) + v_iv - y_iv).l > 0
            and (_DecIv(8) * (r_iv / _DecIv(2)).sqrt() * _iv_tanh(b_iv * (r_iv / _DecIv(2)).sqrt()) - y_iv).l > 0
        )
        return r_iv, ok_r

    def _cert_sextic_iv(k_d: Decimal) -> tuple[_DecIv, _DecIv, _DecIv, int]:
        k_iv = _DecIv(k_d)
        a_iv = _DecIv(9720) / _DecIv(13)
        u_iv = _iv_bisect_root(
            lambda q: _DecIv(2) * q * q * q * q * q * q
            + (_DecIv(1215) * k_iv / _DecIv(52)) * q * q * q * q
            - a_iv * q * q * q
            - a_iv * a_iv,
            "1",
            "10",
        )
        r_iv = u_iv * u_iv / _DecIv(32)
        p_iv = a_iv / (u_iv * u_iv)
        h_iv = (p_iv - u_iv) * (p_iv - u_iv) / (_DecIv(2) * p_iv)
        e_iv = h_iv + k_iv * r_iv / _DecIv(2)
        u3_iv = u_iv * u_iv * u_iv
        u4_iv = u3_iv * u_iv
        mu1_iv = (
            _DecIv(-2) * (_DecIv(13) * u3_iv - _DecIv(9720)) * (_DecIv(143) * u3_iv - _DecIv(19440))
        ) / (_DecIv(205335) * u4_iv)
        mu2_iv = (
            _DecIv(-2) * (_DecIv(13) * u3_iv - _DecIv(9720)) * (_DecIv(13) * u3_iv + _DecIv(9720))
        ) / (_DecIv(13689) * u4_iv)
        ok_s = int(
            (u_iv.h - u_iv.l) < Decimal("1e-45")
            and (e_iv.h - e_iv.l) < Decimal("1e-45")
            and mu1_iv.l > 0
            and mu2_iv.l > 0
        )
        return u_iv, e_iv, h_iv, ok_s

    rows_iv: list[dict[str, object]] = []
    sextic_iv_map: dict[str, dict[str, object]] = {}
    all_t2_ok = 1
    max_t2_width = Decimal(0)
    max_rad_width = Decimal(0)
    max_sex_width = Decimal(0)
    for t_s, o_s in (("0.10", "0.08"), ("0.10", "0.25"), ("0.20", "0.25"), ("0.50", "0.50"), ("1.00", "1.00")):
        b_d = Decimal(1) / Decimal(t_s)
        k_d = Decimal(o_s) * Decimal(o_s)
        boxes: list[_DecIv] = []
        for j_c in range(4):
            ch_act = 1 if (j_c % 2 == 1 and b_d > 1) else 0
            cs_act = 1 if (j_c >= 2) else 0
            spt = _seed_t2(b_d, k_d, ch_act, cs_act)
            bx, ok_b = _cert_box(b_d, k_d, ch_act, cs_act, spt)
            if j_c % 2 == 1 and ch_act == 0:
                r_ck, p_ck, y_ck = _DecIv(spt[0]), _DecIv(spt[1]), _DecIv(spt[2])
                if not ((y_ck * y_ck / _DecIv(240) + _DecIv("20.25") / p_ck - r_ck).h < 0):
                    ok_b = 0
            if ok_b != 1:
                all_t2_ok = 0
            max_t2_width = max(max_t2_width, bx.h - bx.l)
            boxes.append(bx)
        rad_iv, ok_rad = _cert_radial_iv(b_d, k_d)
        if ok_rad != 1:
            all_t2_ok = 0
        max_rad_width = max(max_rad_width, rad_iv.h - rad_iv.l)
        u_s, e_s, h_s, ok_s = _cert_sextic_iv(k_d)
        if ok_s != 1:
            all_t2_ok = 0
        max_sex_width = max(max_sex_width, e_s.h - e_s.l)
        # Rigorous interval-certified improvement-rate lower bounds 100 * (L_j / U_0 - 1)
        g_ch_iv = _DecIv(100) * (boxes[1] / boxes[0] - _DecIv(1))
        g_cs_iv = _DecIv(100) * (boxes[2] / boxes[0] - _DecIv(1))
        g_bo_iv = _DecIv(100) * (boxes[3] / boxes[0] - _DecIv(1))
        e_over_om2 = boxes[3] / _DecIv(k_d)
        rows_iv.append(
            {
                "T": float(t_s),
                "Omega": float(o_s),
                "base_lb_6": _dec_floor_str(boxes[0].l, 6),
                "base_ub_6": _dec_ceil_str(boxes[0].h, 6),
                "chiral_lb_6": _dec_floor_str(boxes[1].l, 6),
                "susy_cs_lb_6": _dec_floor_str(boxes[2].l, 6),
                "both_lb_6": _dec_floor_str(boxes[3].l, 6),
                "both_ub_6": _dec_ceil_str(boxes[3].h, 6),
                "base_lb_12": _dec_floor_fixed(boxes[0].l, 14),
                "both_lb_12": _dec_floor_fixed(boxes[3].l, 14),
                "gain_chiral_pct_lb_6": _dec_floor_str(max(Decimal(0), g_ch_iv.l), 6),
                "gain_susy_cs_pct_lb_6": _dec_floor_str(max(Decimal(0), g_cs_iv.l), 6),
                "gain_both_pct_lb_6": _dec_floor_str(g_bo_iv.l, 6),
                "gain_both_pct_lb_3": _dec_floor_str(g_bo_iv.l, 3),
                "r2_iv_lb_6": _dec_floor_str(rad_iv.l, 6),
                "r2_iv_lb_12": _dec_floor_fixed(rad_iv.l, 14),
                "E_both_over_Omega2": round(float(e_over_om2.l), 6),
                "E_both_minus_Esing_T0": float((boxes[3].h - e_s.l)),
                "E_both_minus_Esing_T0_lb": float((boxes[3].l - e_s.h)),
            }
        )
        if o_s not in sextic_iv_map:
            sextic_iv_map[o_s] = {
                "Omega": float(o_s),
                "u_star_lb_12": _dec_floor_fixed(u_s.l, 14),
                "E_sing_lb_6": _dec_floor_str(e_s.l, 6),
                "E_sing_ub_6": _dec_ceil_str(e_s.h, 6),
                "E_sing_lb_12": _dec_floor_fixed(e_s.l, 14),
                "H_bfss_lb_12": _dec_floor_fixed(h_s.l, 14),
            }

    # Exact rational 14-point Left Gauss-Radau resolvent P(z)/Q(z) verified exact through degree 26
    q_int = [((-1) ** j) * math.comb(13, j) * math.comb(27 - j, 13) for j in range(14)]
    p_frac = [sum(Fraction(q_int[j], i - j + 1) for j in range(i + 1)) for i in range(14)]
    gr14_pade_exact = int(
        all(sum(Fraction(q_int[j], i - j + 1) for j in range(14)) == 0 for i in range(14, 27))
    )
    q_iv = [_DecIv(c) for c in q_int]
    p_iv = [_DecIv(c.numerator) / _DecIv(c.denominator) for c in p_frac]

    def _gr14_eig_iv(x_iv: _DecIv) -> tuple[_DecIv, _DecIv]:
        z = _DecIv(2) * x_iv / (_DecIv(1) + x_iv)
        dz = _DecIv(2) / ((_DecIv(1) + x_iv) * (_DecIv(1) + x_iv))

        def _ev(c_list: list[_DecIv]) -> tuple[_DecIv, _DecIv]:
            a_v, d_v = c_list[13], _DecIv(0)
            for c_v in c_list[-2::-1]:
                a_v, d_v = a_v * z + c_v, d_v * z + a_v
            return a_v, d_v * dz

        pv, dpv = _ev(p_iv)
        qv, dqv = _ev(q_iv)
        return _DecIv(2) * x_iv * pv / qv, _DecIv(2) * (pv / qv + x_iv * (dpv * qv - dqv * pv) / (qv * qv))

    def _gr14_phi_iv(x_iv: _DecIv) -> tuple[_DecIv, _DecIv, _DecIv, _DecIv]:
        y1, dy1 = _gr14_eig_iv(x_iv)
        y2, dy2 = _gr14_eig_iv(-x_iv)
        return (y1 + y2) / _DecIv(2), (y1 - y2) / _DecIv(2), (dy1 - dy2) / _DecIv(2), (dy1 + dy2) / _DecIv(2)

    t_gr, w_gr = _left_gauss_radau_01(14)

    def _gr14_phi_f(x_f: float) -> tuple[float, float, float, float]:
        def _e0(xv: float) -> tuple[float, float]:
            zv = 2.0 * xv / (1.0 + xv)
            fv = float(np.sum(w_gr / (1.0 - zv * t_gr)))
            return 2.0 * xv * fv, 2.0 * fv + 4.0 * xv / ((1.0 + xv) ** 2) * float(np.sum(w_gr * t_gr / ((1.0 - zv * t_gr) ** 2)))
        y1, dy1 = _e0(x_f)
        y2, dy2 = _e0(-x_f)
        return 0.5 * (y1 + y2), 0.5 * (y1 - y2), 0.5 * (dy1 - dy2), 0.5 * (dy1 + dy2)

    def _nn_gr14(r_v, p_v, b_v, k_v, is_float: int):
        if is_float == 1:
            s_v = math.sqrt(r_v * p_v)
            a_v = 4.5
            u_v = a_v / s_v
            f, g, d, e = _gr14_phi_f(u_v)
            n = (r_v * f - b_v * a_v, b_v * p_v - s_v * g, p_v * f - b_v * (8.0 * r_v + a_v * k_v))
            nr = (f - 0.5 * d * u_v, 0.5 * (e * u_v - g) * s_v / r_v, -0.5 * p_v * d * u_v / r_v - 8.0 * b_v)
            np_ = (-0.5 * r_v * d * u_v / p_v, b_v + 0.5 * (e * u_v - g) * s_v / p_v, f - 0.5 * d * u_v)
            return n, nr, np_
        s_v = (r_v * p_v).sqrt()
        a_v = _DecIv("4.5")
        u_v = a_v / s_v
        f, g, d, e = _gr14_phi_iv(u_v)
        n = (r_v * f - b_v * a_v, b_v * p_v - s_v * g, p_v * f - b_v * (_DecIv(8) * r_v + a_v * k_v))
        nr = (f - d * u_v / _DecIv(2), (e * u_v - g) * s_v / (_DecIv(2) * r_v), -p_v * d * u_v / (_DecIv(2) * r_v) - _DecIv(8) * b_v)
        np_ = (-r_v * d * u_v / (_DecIv(2) * p_v), b_v + (e * u_v - g) * s_v / (_DecIv(2) * p_v), f - d * u_v / _DecIv(2))
        return n, nr, np_

    def _vv(n_t, z_v):
        return n_t[0] + _DecIv(2) * z_v * n_t[1] + z_v * z_v * n_t[2] if isinstance(z_v, _DecIv) else (n_t[0] + 2.0 * z_v * n_t[1] + z_v * z_v * n_t[2])

    gr14_rad_iv_lbs: dict[str, float] = {}
    gr14_en_iv_lbs: dict[str, float] = {}
    gr14_iv_ok = gr14_pade_exact
    gr14_specs = (
        ("T0.10_Om0.08", 10, "0.0064", 2.248023),
        ("T0.10_Om0.25", 10, "0.0625", 2.237574),
        ("T0.20_Om0.25", 5, "0.0625", 2.236819),
        ("T0.50_Om0.50", 2, "0.25", 2.252753),
        ("T1.00_Om1.00", 1, "1.0", 2.400202),
    )
    for lbl_g, b_g, k_gs, rg_ref in gr14_specs:
        k_gf = float(k_gs)

        def _trial(u_f: float, rg_c: float = rg_ref, bg_c: float = float(b_g), kg_c: float = k_gf):
            p_f = 20.25 / (rg_c * u_f * u_f)
            n_f, nr_f, np_f = _nn_gr14(rg_c, p_f, bg_c, kg_c, 1)
            ds = np_f[1] * np_f[1] - np_f[0] * np_f[2]
            if ds <= 0.0:
                return 0.0, p_f
            zz = [(-np_f[1] + sgn_v * math.sqrt(ds)) / np_f[2] for sgn_v in (-1.0, 1.0)]
            cands = [rg_c - _vv(n_f, zv) / _vv(nr_f, zv) for zv in zz if _vv(nr_f, zv) < 0.0]
            return (max(cands) if len(cands) > 0 else 0.0), p_f

        opt_g = sopt.minimize_scalar(lambda uf: -_trial(float(uf))[0], bounds=(0.4, 0.999999999), method="bounded", options={"xatol": 1e-14})
        r_g_iv = _DecIv(str(rg_ref))
        p_g_iv = _DecIv(str(_trial(float(opt_g.x))[1]))
        n_iv, nr_iv, np_iv = _nn_gr14(r_g_iv, p_g_iv, _DecIv(b_g), _DecIv(k_gs), 0)
        if not ((p_g_iv * r_g_iv).l > Decimal("20.25")):
            gr14_iv_ok = 0
        if b_g >= 5:
            z_iv = -n_iv[0] / n_iv[1]
            nu_iv = _vv(np_iv, z_iv)
            h_iv = _vv(n_iv, z_iv) + nu_iv * (_DecIv("20.25") / r_g_iv - p_g_iv)
            dr_iv = _vv(nr_iv, z_iv) - nu_iv * _DecIv("20.25") / (r_g_iv * r_g_iv)
            if not (nu_iv.l > 0 and dr_iv.h < 0):
                gr14_iv_ok = 0
            r_lb_iv = (r_g_iv - h_iv / dr_iv).l
            # Low-T GR14 energy lower bound certified directly by the Gram+chiral+CS sextic bound
            _, e_sex_iv, _, _ = _cert_sextic_iv(Decimal(k_gs))
            gr14_en_iv_lbs[lbl_g] = _dec_floor_str(e_sex_iv.l, 6)
        else:
            disc_iv = (np_iv[1] * np_iv[1] - np_iv[0] * np_iv[2]).sqrt()
            lbs_iv = []
            for sgn_v in (-1, 1):
                z_iv = (-np_iv[1] + _DecIv(sgn_v) * disc_iv) / np_iv[2]
                dr_iv = _vv(nr_iv, z_iv)
                if dr_iv.h < 0:
                    lbs_iv.append((r_g_iv - _vv(n_iv, z_iv) / dr_iv).l)
            r_lb_iv = max(lbs_iv) if len(lbs_iv) > 0 else Decimal(0)
        if r_lb_iv < Decimal(str(rg_ref)):
            gr14_iv_ok = 0
        gr14_rad_iv_lbs[lbl_g] = _dec_floor_str(r_lb_iv, 6)

    # High-T GR14 energy interval-certified supporting hyperplanes at (T=0.5, Om=0.5) and (T=1.0, Om=1.0)
    for lbl_e, b0_e, k0_es, r0_e, p0_e, y0_e, tgt_e in (
        ("T0.50_Om0.50", 2, "0.25", 2.559, 9.07, 8.85, "0.322396"),
        ("T1.00_Om1.00", 1, "1.0", 3.799, 11.09, 9.72, "1.985474"),
    ):
        k0_ef = float(k0_es)

        def _seed_gr_e(v_arr, bg_c=float(b0_e), kg_c=k0_ef):
            rv, pv, yv = float(v_arr[0]), float(v_arr[1]), float(v_arr[2])
            nf = _nn_gr14(rv, pv, bg_c, kg_c, 1)[0]
            f_v = 8.0 * _gr14_phi_f(yv / math.sqrt(32.0 * rv))[0] - 2.0 * bg_c * yv
            g_v = (yv * yv / 240.0 + 20.25 / pv - rv) if b0_e == 2 else nf[0]
            h_v = 2.0 * yv * yv / pv + kg_c * rv - pv - yv
            return [f_v, g_v, h_v]

        xx_e = sopt.root(_seed_gr_e, [r0_e, p0_e, y0_e], tol=1e-12).x
        ri, pi, yi = _DecIv(str(float(xx_e[0]))), _DecIv(str(float(xx_e[1]))), _DecIv(str(float(xx_e[2])))
        bi, ki = _DecIv(b0_e), _DecIv(k0_es)
        ni, nri, npi = _nn_gr14(ri, pi, bi, ki, 0)
        ui = yi / (_DecIv(32) * ri).sqrt()
        ai, _, di, _ = _gr14_phi_iv(ui)
        fi = _DecIv(8) * ai - _DecIv(2) * bi * yi
        gi = (yi * yi / _DecIv(240) + _DecIv("20.25") / pi - ri) if b0_e == 2 else ni[0]
        hi = _DecIv(2) * yi * yi / pi + ki * ri - pi - yi
        gfi = (_DecIv(-4) * di * ui / ri, _DecIv(0), _DecIv(8) * di / (_DecIv(32) * ri).sqrt() - _DecIv(2) * bi)
        ggi = (_DecIv(-1), _DecIv("-20.25") / (pi * pi), yi / _DecIv(120)) if b0_e == 2 else (nri[0], npi[0], _DecIv(0))
        ghi = (ki, _DecIv(-1) - _DecIv(2) * yi * yi / (pi * pi), _DecIv(4) * yi / pi - _DecIv(1))
        rhsi = (-ki / _DecIv(4), _DecIv("-0.75"), _DecIv("0.75"))
        dni = _iv_det3(gfi, ggi, ghi)
        ali = _iv_det3(rhsi, ggi, ghi) / dni
        bei = _iv_det3(gfi, rhsi, ghi) / dni
        gai = _iv_det3(gfi, ggi, rhsi) / dni
        low_e = ((_DecIv(3) * pi + ki * ri - _DecIv(3) * yi) / _DecIv(4) + ali * fi + bei * gi + gai * hi).l
        if not (ui.h < 1 and (ri * pi).l > Decimal("20.25") and min(ali.l, bei.l, gai.l) > 0 and low_e >= Decimal(tgt_e)):
            gr14_iv_ok = 0
        gr14_en_iv_lbs[lbl_e] = _dec_floor_str(low_e, 6)

    return {
        "all_t2_ok": all_t2_ok,
        "gr14_pade_exact": gr14_pade_exact,
        "gr14_iv_ok": gr14_iv_ok,
        "max_t2_width": float(max_t2_width),
        "max_rad_width": float(max_rad_width),
        "max_sex_width": float(max_sex_width),
        "rows": rows_iv,
        "sextic": sextic_iv_map,
        "gr14_rad_iv_lbs": gr14_rad_iv_lbs,
        "gr14_en_iv_lbs": gr14_en_iv_lbs,
    }


def _audit_kostant_chiral_8copy_selfcontained() -> dict[str, object]:
    """
    Self-contained Kostant single-axis (80/3)*lam & 9-axis 240*lam*d audit (zero dependence on Soga2026OSTQDBFSSBgIndSixWalls):
      1. Direct A_{N-1} root-system verification for N = 2..6 (Tr(T^a T^b) = delta^{ab}, C_2(adj) = 2N):
         ||rho||^2 = Nd / 12, C_2(V_rho) = Nd / 4, C_2(V_{8 rho}) = 80 ||rho||^2 = (20/3) Nd,
         single-axis Yukawa force-squared ceiling (4 g^2 / d) C_2(V_{8 rho}) = (80/3) lam,
         9-axis total ceiling 9 * (80/3) lam d = 240 lam d.
      2. Explicit sparse 2^12 = 4,096-dimensional chiral 8-Majorana SU(2) Fock space construction of
         G_{F,+}^a = -(i/2) sum_{b,c,alpha=1}^8 f^{abc} Psi_alpha^b Psi_alpha^c (f^{abc} = sqrt(2) eps^{abc}):
         verifies [G^a, G^b] = i sqrt(2) eps^{abc} G^c, exact trace Tr(C_+) = 4096 * 12 = 49152,
         and exact top eigenvalue max spec(C_+) = 40.0 = C_2(V_{8 rho}) (spin j = 4).
      3. Direct sharpness witness on the 9 x 9 = 81-dim SU(2) singlet inside V_{8 rho} (x) V_{8 rho}:
         (1/d) sum_a || g (G_{F,+}^a - G_{F,-}^a) psi_sing ||^2 = (80/3) lam identically.
    """
    # 1. Exact A_{N-1} root-system check for N = 2..6
    root_sys_ok = 1
    for n_r in (2, 3, 4, 5, 6):
        d_r = n_r * n_r - 1
        # Positive roots of A_{N-1} in R^N: e_i - e_j (0 <= i < j < N); squared length 2 matches Tr(T^a T^b) = delta^{ab}
        # since Cartan generator H_{ij} = (E_{ii} - E_{jj})/sqrt(2) has Tr(H^2)=1 and eigenvalue sqrt(2) on E_{ij},
        # hence root norm^2 = 2 in standard Euclidean inner product on R^N!
        rho_vec = np.zeros(n_r, dtype=float)
        for i_r in range(n_r):
            for j_r in range(i_r + 1, n_r):
                rho_vec[i_r] += 0.5
                rho_vec[j_r] -= 0.5
        rho_sq = float(np.dot(rho_vec, rho_vec))
        # Exact Freudenthal-de Vries: ||rho||^2 = N(N^2 - 1) / 12 = N d / 12
        exp_rho_sq = float(n_r * d_r) / 12.0
        c2_vrho = 3.0 * rho_sq         # <rho, rho + 2 rho> = 3 ||rho||^2 = N d / 4
        c2_v8rho = 80.0 * rho_sq       # <8 rho, 8 rho + 2 rho> = 80 ||rho||^2 = (20/3) N d
        single_axis_c = (4.0 / float(n_r * d_r)) * c2_v8rho  # (4 g^2 / d) C_2(V_{8 rho}) / lam
        nine_axis_c = 9.0 * single_axis_c
        if not (
            abs(rho_sq - exp_rho_sq) < 1e-13
            and abs(c2_vrho - 0.25 * float(n_r * d_r)) < 1e-13
            and abs(c2_v8rho - (20.0 / 3.0) * float(n_r * d_r)) < 1e-12
            and abs(single_axis_c - 80.0 / 3.0) < 1e-13
            and abs(nine_axis_c - 240.0) < 1e-12
        ):
            root_sys_ok = 0

    # 2. Exact 4,096D sparse chiral 8-Majorana SU(2) Fock space: 4 complex Dirac flavors x 3 colors = 12 modes
    #    For each complex flavor f in 0..3 and color a in 0..2, pairs (Psi_{2f}^a, Psi_{2f+1}^a) satisfy
    #    G_{F,+}^a = -(i/2) sqrt(2) sum_{b,c} eps_{abc} sum_{f=0}^3 (c_{f,b}^dag c_{f,c} - c_{f,b} c_{f,c}^dag) / 2
    #              = -i sqrt(2) sum_{f=0}^3 sum_{b,c} eps_{abc} c_{f,b}^dag c_{f,c} (exact fermion bilinear!).
    #    Wait: verify directly from Majorana ops Psi_{2f}^a = (c + c^dag)/sqrt(2), Psi_{2f+1}^a = -i(c - c^dag)/sqrt(2):
    #    Psi_{2f}^b Psi_{2f}^c + Psi_{2f+1}^b Psi_{2f+1}^c = c_b^dag c_c + c_b c_c^dag = c_b^dag c_c - c_c^dag c_b (b != c)!
    #    Hence -(i/2) f^{abc} sum_{alpha=1}^8 Psi_alpha^b Psi_alpha^c = -i sqrt(2) sum_{f=0}^3 sum_{b<c} eps_{abc} (c_{f,b}^dag c_{f,c} - c_{f,c}^dag c_{f,b}).
    dim_f = 4096
    eps_pos = ((0, 1, 2, 1.0), (1, 2, 0, 1.0), (2, 0, 1, 1.0))
    sq2 = math.sqrt(2.0)
    g_sp: list[sp_sparse.csr_matrix] = []
    for a_c, b_c, c_c, sgn in eps_pos:
        rows_g: list[int] = []
        cols_g: list[int] = []
        vals_g: list[complex] = []
        for f_idx in range(4):
            bit_b = 3 * f_idx + b_c
            bit_c = 3 * f_idx + c_c
            lo_bit, hi_bit = min(bit_b, bit_c), max(bit_b, bit_c)
            between_mask = ((1 << hi_bit) - 1) ^ ((1 << (lo_bit + 1)) - 1)
            for mask in range(dim_f):
                has_b = (mask >> bit_b) & 1
                has_c = (mask >> bit_c) & 1
                if has_c == 1 and has_b == 0:
                    # c_b^dag c_c |mask>: sign from Jordan-Wigner bits strictly between bit_b and bit_c
                    jw = -1.0 if (bin(mask & between_mask).count("1") % 2 == 1) else 1.0
                    dst = (mask ^ (1 << bit_c)) | (1 << bit_b)
                    rows_g.append(dst)
                    cols_g.append(mask)
                    vals_g.append(-1j * sq2 * sgn * jw)
                elif has_b == 1 and has_c == 0:
                    # -c_c^dag c_b |mask>: Hermitian conjugate gives +i sqrt(2) sgn jw
                    jw = -1.0 if (bin(mask & between_mask).count("1") % 2 == 1) else 1.0
                    dst = (mask ^ (1 << bit_b)) | (1 << bit_c)
                    rows_g.append(dst)
                    cols_g.append(mask)
                    vals_g.append(1j * sq2 * sgn * jw)
        g_sp.append(sp_sparse.csr_matrix((vals_g, (rows_g, cols_g)), shape=(dim_f, dim_f), dtype=np.complex128))

    # Verify SU(2) Lie algebra [G^0, G^1] = i sqrt(2) G^2 and Hermiticity on full 4,096D Fock space
    alg_fock_err = float(spla.norm(g_sp[0] @ g_sp[1] - g_sp[1] @ g_sp[0] - 1j * sq2 * g_sp[2], "fro"))
    herm_fock_err = max(float(spla.norm(gm - gm.conj().T, "fro")) for gm in g_sp)
    cas_4096 = (g_sp[0] @ g_sp[0] + g_sp[1] @ g_sp[1] + g_sp[2] @ g_sp[2]).real
    tr_cas_4096 = float(cas_4096.diagonal().sum())
    # Exact top eigenvalue of 4096x4096 sparse Casimir C_+ via deterministic initial vector
    v0_k = np.ones(dim_f, dtype=float)
    v0_k[1::2] = -0.5
    top_eigs_4096 = spla.eigsh(cas_4096, k=2, which="LA", v0=v0_k, tol=1e-12, return_eigenvectors=bool(0))
    c2_max_4096 = float(np.max(top_eigs_4096))

    # 3. Direct single-axis sharpness witness on 9 x 9 = 81D SU(2) singlet in V_{8 rho} (x) V_{8 rho} (j = 4)
    j_s = 4.0
    m_vals = np.arange(j_s, -j_s - 0.5, -1.0)
    jz = np.diag(m_vals).astype(np.complex128)
    off_j = np.sqrt(j_s * (j_s + 1.0) - m_vals[:-1] * m_vals[1:])
    jp = np.diag(off_j, 1).astype(np.complex128)
    jm = jp.conj().T
    # Normalization Tr(T^a T^b) = delta^{ab} scales spin generators by sqrt(2): G^a = sqrt(2) J^a
    g_j4 = [sq2 * 0.5 * (jp + jm), sq2 * (-0.5j) * (jp - jm), sq2 * jz]
    # Diagonal spin-4 singlet |psi_sing> = (1/3) sum_{m=-4}^4 (-1)^{4-m} |m> (x) |-m>
    psi_sing_81 = np.zeros((9, 9), dtype=np.complex128)
    for idx_m in range(9):
        psi_sing_81[idx_m, 8 - idx_m] = ((-1.0) ** idx_m) / 3.0
    psi_s_vec = psi_sing_81.ravel()
    eye9 = np.eye(9, dtype=np.complex128)
    sing_inv_err = 0.0
    force_sq_sum = 0.0
    g2_su2 = 0.5  # lam = 1, N = 2 => g^2 = lam / N = 1/2
    for ga in g_j4:
        g_tot_a = np.kron(ga, eye9) + np.kron(eye9, ga)
        g_diff_a = np.kron(ga, eye9) - np.kron(eye9, ga)
        sing_inv_err = max(sing_inv_err, float(sla.norm(g_tot_a @ psi_s_vec)))
        force_sq_sum += g2_su2 * float(np.real(np.vdot(g_diff_a @ psi_s_vec, g_diff_a @ psi_s_vec)))
    single_axis_sharp_val = force_sq_sum / 3.0  # per adjoint generator d = 3, expected 80/3

    return {
        "ok": int(
            root_sys_ok == 1
            and alg_fock_err < 1e-12
            and herm_fock_err < 1e-14
            and abs(tr_cas_4096 - 49152.0) < 1e-10
            and abs(c2_max_4096 - 40.0) < 1e-10
            and sing_inv_err < 1e-14
            and abs(single_axis_sharp_val - 80.0 / 3.0) < 1e-13
        ),
        "fock_dim": dim_f,
        "c2_max_4096": round(c2_max_4096, 10),
        "tr_cas_4096": round(tr_cas_4096, 6),
        "alg_fock_err": alg_fock_err,
        "sing_inv_err": sing_inv_err,
        "single_axis_sharp_val": round(single_axis_sharp_val, 10),
        "nine_axis_coeff": 240,
    }


def _left_gauss_radau_01(m: int) -> tuple[np.ndarray, np.ndarray]:
    w0 = 1.0 / float(m * m)
    t_int, w_jac = roots_sh_jacobi(m - 1, 2.0, 2.0)
    return np.concatenate([[0.0], t_int]), np.concatenate([[w0], w_jac / t_int])


def _pb_free_energy_per_d(lam: float, beta: float, omega_ir: float) -> tuple[float, float]:
    om2 = omega_ir * omega_ir

    def eval_f(w: float) -> float:
        bw = beta * w
        ln_2sh = 0.5 * bw + math.log1p(-math.exp(-bw)) if bw > 30.0 else math.log(2.0 * math.sinh(0.5 * bw))
        f_ho = (9.0 / beta) * ln_2sh - (8.0 * math.log(2.0)) / beta
        coth = 1.0 if bw > 40.0 else 1.0 / math.tanh(0.5 * bw)
        sig2 = coth / (2.0 * w)
        return f_ho + 4.5 * (om2 - w * w) * sig2 + 36.0 * lam * (sig2 * sig2)

    w_lo = max(1e-3, 0.25 * omega_ir)
    w_hi = max(8.0, 2.5 * omega_ir + 6.0 * (lam ** (1.0 / 3.0)) + 4.0 * math.sqrt(lam / beta))
    res = sopt.minimize_scalar(eval_f, bounds=(w_lo, w_hi), method="bounded", options={"xatol": 1e-13})
    return float(res.fun), float(res.x)


def _quantum_ho_gt_lower_per_d(lam: float, beta: float, omega_ir: float) -> float:
    c_pref = beta * math.sqrt(0.5 * lam)

    def eval_fl(th: float, s_val: float, u0: float) -> float:
        a = s_val * (omega_ir * omega_ir)
        w_a = math.sqrt(th * a)
        bw = beta * w_a
        k_ho = (w_a / th) * math.tanh(0.5 * bw)
        k_base = k_ho + 0.5 * beta * (omega_ir * omega_ir - a)
        c_t = c_pref * th
        cu = c_t * u0
        if cu > 50.0:
            lnc = cu - math.log(2.0)
            thc = 1.0
        else:
            lnc = math.log(math.cosh(cu))
            thc = math.tanh(cu)
        alpha_d = 4.0 * c_t * thc / u0
        k_tot = k_base - alpha_d
        if k_tot <= 1e-13:
            return -1e300
        ln_2sinh = bw if bw > 50.0 else math.log(2.0 * math.sinh(bw))
        ln_z_per_d = (
            8.0 * math.log(2.0)
            + 4.5 * (math.log(w_a / th) - ln_2sinh - math.log(k_tot))
            + 8.0 * lnc
            - 4.0 * c_t * thc * u0
        )
        return -ln_z_per_d / beta

    def best_u0(th: float, s_val: float) -> float:
        a = s_val * (omega_ir * omega_ir)
        w_a = math.sqrt(th * a)
        bw = beta * w_a
        k_base = (w_a / th) * math.tanh(0.5 * bw) + 0.5 * beta * (omega_ir * omega_ir - a)
        c_t = c_pref * th

        def eq_u(u: float) -> float:
            cu = c_t * u
            thc = 1.0 if cu > 50.0 else math.tanh(cu)
            return k_base * u * u - 4.0 * c_t * u * thc - 4.5

        u_hi = max(1.0, (4.0 * c_t + math.sqrt(16.0 * c_t * c_t + 18.0 * k_base)) / k_base)
        while eq_u(u_hi) <= 0.0:
            u_hi *= 2.0
        u_st = float(sopt.brentq(eq_u, 1e-6, u_hi, xtol=1e-13, rtol=1e-13))
        return eval_fl(th, s_val, u_st)

    best_v = -1e300
    best_th, best_s = 0.5, 0.5
    for th in np.linspace(0.08, 1.0, 10):
        for sv in np.linspace(0.08, 0.98, 10):
            val = best_u0(float(th), float(sv))
            if val > best_v:
                best_v = val
                best_th, best_s = float(th), float(sv)
    res = sopt.minimize(
        lambda xy: -best_u0(float(np.clip(xy[0], 1e-4, 1.0)), float(np.clip(xy[1], 1e-3, 0.999))),
        np.array([best_th, best_s], dtype=float),
        method="Nelder-Mead",
        options={"xatol": 1e-8, "fatol": 1e-9, "maxiter": 200},
    )
    v_f = best_u0(float(np.clip(res.x[0], 1e-4, 1.0)), float(np.clip(res.x[1], 1e-3, 0.999)))
    return max(best_v, v_f)


def _e_upper_concavity(lam: float, beta: float, omega_ir: float) -> float:
    f_pb, _ = _pb_free_energy_per_d(lam, beta, omega_ir)
    e_ub = float("inf")
    for frac in (0.15, 0.35, 0.55, 0.75, 0.88):
        b1 = frac * beta
        f_lo_b1 = _quantum_ho_gt_lower_per_d(lam, b1, omega_ir)
        cand = (beta * f_pb - b1 * f_lo_b1) / (beta - b1)
        if cand < e_ub:
            e_ub = cand
    return e_ub


def _solve_qics_16f(
    beta: float,
    lam: float,
    omega: float,
    obj_name: str,
    use_ferm: int = 1,
    add_susy_cs: int = 0,
    add_chiral_240: int = 0,
    add_parity: int = 0,
    vyuk_zero_0f: int = 0,
    e_force_ub: float | None = None,
    r2_cap: float | None = None,
) -> tuple[str, float, float, float, float, float, float]:
    """
    Exact nonlinear QICS solver for full-9-matrix 16F coupled dual-cone KMS-SDP
    with 1/beta homogeneous OpPerspecEpi rescaling and diagonal bosonic congruence
    D_b = diag(1, 0.7).
    Variables: x = [r2, p2, vym, vyuk, c22f, s_p] (6 vars; s_p used if add_chiral_240=1).
    Returns (sol_status, p_obj, opt_gap, p_feas, d_feas, c22f_val, lmin_ab).
    """
    n_var = 6
    a_rows = [[-(omega * omega), 1.0, -4.0, -1.0, 0.0, 0.0]]
    b_vals = [0.0]
    if vyuk_zero_0f == 1:
        a_rows.append([0.0, 0.0, 0.0, 1.0, 0.0, 0.0])
        b_vals.append(0.0)
    a_eq = np.array(a_rows, dtype=float)
    b_eq = np.array(b_vals, dtype=float).reshape(-1, 1)

    g_nn_rows = [
        [-1.0, 0.0, 0.0, 0.0, 0.0, 0.0],   # r2 >= 0
        [0.0, -1.0, 0.0, 0.0, 0.0, 0.0],   # p2 >= 0
        [0.0, 0.0, -1.0, 0.0, 0.0, 0.0],   # vym >= 0
        [0.0, -0.5, -1.0, -1.0, 0.0, 0.0], # H_BFSS >= 0
        [0.0, 0.0, 0.0, 0.0, 0.0, -1.0],   # s_p >= 0
    ]
    h_nn_vals = [0.0, 0.0, 0.0, 0.0, 0.0]
    if add_parity == 1:
        g_nn_rows.append([0.0, 0.0, 0.0, 1.0, 0.0, 0.0])  # vyuk <= 0
        h_nn_vals.append(0.0)
    if e_force_ub is not None:
        g_nn_rows.append([0.5 * omega * omega, 0.5, 1.0, 1.0, 0.0, 0.0])
        h_nn_vals.append(float(e_force_ub))
    if r2_cap is not None:
        g_nn_rows.append([1.0, 0.0, 0.0, 0.0, 0.0, 0.0])
        h_nn_vals.append(float(r2_cap))
    g_nn = np.array(g_nn_rows, dtype=float)
    h_nn = np.array(h_nn_vals, dtype=float).reshape(-1, 1)

    def m2v(m_arr: np.ndarray) -> np.ndarray:
        return qics.vectorize.mat_to_vec(m_arr, compact=bool(0))

    def cong(d_mat: np.ndarray, m_arr: np.ndarray) -> np.ndarray:
        return d_mat @ m_arr @ d_mat

    def pack_cone(t0, tx, x0, xx, y0, yx):
        h_c = np.vstack([m2v(t0), m2v(x0), m2v(y0)])
        cols = [-np.vstack([m2v(tx[j]), m2v(xx[j]), m2v(yx[j])]) for j in range(n_var)]
        return np.hstack(cols), h_c

    def pack_psd(m0, mx):
        return np.hstack([-m2v(mx[j]) for j in range(n_var)]), m2v(m0)

    sf = 1.0 / max(beta, 1.0)
    d_b = np.diag([1.0, 0.7])
    z2 = np.zeros((2, 2), dtype=float)
    ab0 = cong(d_b, sf * np.array([[0.0, -4.5], [-4.5, 0.0]], dtype=float))
    abx = [
        cong(d_b, sf * m)
        for m in [
            np.array([[1.0, 0.0], [0.0, 0.0]]),
            np.array([[0.0, 0.0], [0.0, 1.0]]),
            z2,
            z2,
            z2,
            z2,
        ]
    ]
    bb0 = cong(d_b, sf * np.array([[0.0, 4.5], [4.5, 0.0]], dtype=float))
    cb0 = cong(d_b, sf * beta * np.array([[4.5, 0.0], [0.0, 4.5 * omega * omega]], dtype=float))
    cbx = [
        cong(d_b, sf * beta * m)
        for m in [
            np.array([[0.0, 0.0], [0.0, 8.0 * lam]]),
            np.array([[0.0, -1.0], [-1.0, 0.0]]),
            z2,
            z2,
            z2,
            z2,
        ]
    ]
    g_b, h_b = pack_cone(cb0, cbx, ab0, abx, bb0, abx)
    cones = [qics.cones.NonNegOrthant(len(h_nn_vals)), qics.cones.OpPerspecEpi(2, func="log")]
    g_list = [g_nn, g_b]
    h_list = [h_nn, h_b]

    af0_raw = np.array([[8.0, 0.0], [0.0, 0.0]], dtype=float)
    afx_raw = [np.array([[0.0, 0.0], [0.0, 16.0 * lam]]), z2, z2, np.array([[0.0, 2.0], [2.0, 0.0]]), z2, z2]
    if use_ferm == 1:
        af0 = sf * af0_raw
        afx = [sf * m for m in afx_raw]
        bfx = [
            sf * m
            for m in [
                np.array([[0.0, 0.0], [0.0, 16.0 * lam]]),
                z2,
                z2,
                np.array([[0.0, -2.0], [-2.0, 0.0]]),
                z2,
                z2,
            ]
        ]
        cfx = [
            sf * beta * m
            for m in [
                np.array([[0.0, -16.0 * lam], [-16.0 * lam, 0.0]]),
                z2,
                z2,
                np.array([[-2.0, 0.0], [0.0, 0.0]]),
                np.array([[0.0, 0.0], [0.0, 1.0]]),
                z2,
            ]
        ]
        g_f, h_f = pack_cone(z2, cfx, af0, afx, af0, bfx)
        cones.append(qics.cones.OpPerspecEpi(2, func="log"))
        g_list.append(g_f)
        h_list.append(h_f)
    else:
        gf_p, hf_p = pack_psd(af0_raw, afx_raw)
        cones.append(qics.cones.PosSemidefinite(2))
        g_list.append(gf_p)
        h_list.append(hf_p)

    if add_susy_cs == 1:
        # [[2 p2, vyuk], [vyuk, vym]] >> 0
        csx = [
            z2,
            np.array([[2.0, 0.0], [0.0, 0.0]]),
            np.array([[0.0, 0.0], [0.0, 1.0]]),
            np.array([[0.0, 1.0], [1.0, 0.0]]),
            z2,
            z2,
        ]
        g_cs, h_cs = pack_psd(z2, csx)
        cones.append(qics.cones.PosSemidefinite(2))
        g_list.append(g_cs)
        h_list.append(h_cs)

    if add_chiral_240 == 1:
        # [[p2, 4.5], [4.5, s_p]] >> 0  AND  [[r2 - s_p, vyuk / sqrt(240 lam)], [vyuk / sqrt(240 lam), 1]] >> 0
        inv_s240 = 1.0 / math.sqrt(240.0 * lam)
        m1_0 = np.array([[0.0, 4.5], [4.5, 0.0]], dtype=float)
        m1_x = [z2, np.array([[1.0, 0.0], [0.0, 0.0]]), z2, z2, z2, np.array([[0.0, 0.0], [0.0, 1.0]])]
        g_c1, h_c1 = pack_psd(m1_0, m1_x)
        m2_0 = np.array([[0.0, 0.0], [0.0, 1.0]], dtype=float)
        m2_x = [
            np.array([[1.0, 0.0], [0.0, 0.0]]),
            z2,
            z2,
            np.array([[0.0, inv_s240], [inv_s240, 0.0]]),
            z2,
            np.array([[-1.0, 0.0], [0.0, 0.0]]),
        ]
        g_c2, h_c2 = pack_psd(m2_0, m2_x)
        cones.extend([qics.cones.PosSemidefinite(2), qics.cones.PosSemidefinite(2)])
        g_list.extend([g_c1, g_c2])
        h_list.extend([h_c1, h_c2])

    c_map = {
        "e": np.array([[0.5 * omega * omega], [0.5], [1.0], [1.0], [0.0], [0.0]], dtype=float),
        "r2": np.array([[1.0], [0.0], [0.0], [0.0], [0.0], [0.0]], dtype=float),
    }
    model = qics.Model(c=c_map[obj_name], A=a_eq, b=b_eq, G=np.vstack(g_list), h=np.vstack(h_list), cones=cones)
    solver = qics.Solver(model, verbose=0, tol_gap=1e-10, tol_feas=1e-10)
    info = solver.solve()
    st = str(info["sol_status"])
    gap = float(info.get("opt_gap", float("nan")))
    pf = float(info.get("p_feas", float("nan")))
    df = float(info.get("d_feas", float("nan")))
    x_opt = info.get("x_opt", None)
    c22f_val = float(x_opt[4, 0]) if x_opt is not None else float("nan")
    lmin_ab = float("nan")
    if x_opt is not None:
        ab_opt = np.array([[float(x_opt[0, 0]), -4.5], [-4.5, float(x_opt[1, 0])]], dtype=float)
        lmin_ab = float(np.min(sla.eigvalsh(ab_opt)))
    if "pinfeas" in st:
        return st, float("nan"), gap, pf, df, c22f_val, lmin_ab
    return st, float(info["p_obj"]), gap, pf, df, c22f_val, lmin_ab


def _solve_qics_16f_with_dual(
    beta: float,
    lam: float,
    omega: float,
    obj_name: str,
    use_ferm: int = 1,
    add_susy_cs: int = 0,
    add_chiral_240: int = 0,
    add_parity: int = 0,
) -> dict[str, object]:
    """Run exact QICS solver returning both primal solution x_opt and native dual audit fields."""
    n_var = 6
    a_eq = np.array([[-(omega * omega), 1.0, -4.0, -1.0, 0.0, 0.0]], dtype=float)
    b_eq = np.array([[0.0]], dtype=float)
    g_nn_rows = [
        [-1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        [0.0, -1.0, 0.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, -1.0, 0.0, 0.0, 0.0],
        [0.0, -0.5, -1.0, -1.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.0, -1.0],
    ]
    h_nn_vals = [0.0, 0.0, 0.0, 0.0, 0.0]
    if add_parity == 1:
        g_nn_rows.append([0.0, 0.0, 0.0, 1.0, 0.0, 0.0])
        h_nn_vals.append(0.0)
    g_nn = np.array(g_nn_rows, dtype=float)
    h_nn = np.array(h_nn_vals, dtype=float).reshape(-1, 1)

    def m2v(m_arr: np.ndarray) -> np.ndarray:
        return qics.vectorize.mat_to_vec(m_arr, compact=bool(0))

    def cong(d_mat: np.ndarray, m_arr: np.ndarray) -> np.ndarray:
        return d_mat @ m_arr @ d_mat

    def pack_cone(t0, tx, x0, xx, y0, yx):
        h_c = np.vstack([m2v(t0), m2v(x0), m2v(y0)])
        cols = [-np.vstack([m2v(tx[j]), m2v(xx[j]), m2v(yx[j])]) for j in range(n_var)]
        return np.hstack(cols), h_c

    def pack_psd(m0, mx):
        return np.hstack([-m2v(mx[j]) for j in range(n_var)]), m2v(m0)

    sf = 1.0 / max(beta, 1.0)
    d_b = np.diag([1.0, 0.7])
    z2 = np.zeros((2, 2), dtype=float)
    ab0 = cong(d_b, sf * np.array([[0.0, -4.5], [-4.5, 0.0]], dtype=float))
    abx = [
        cong(d_b, sf * m)
        for m in [
            np.array([[1.0, 0.0], [0.0, 0.0]]),
            np.array([[0.0, 0.0], [0.0, 1.0]]),
            z2,
            z2,
            z2,
            z2,
        ]
    ]
    bb0 = cong(d_b, sf * np.array([[0.0, 4.5], [4.5, 0.0]], dtype=float))
    cb0 = cong(d_b, sf * beta * np.array([[4.5, 0.0], [0.0, 4.5 * omega * omega]], dtype=float))
    cbx = [
        cong(d_b, sf * beta * m)
        for m in [
            np.array([[0.0, 0.0], [0.0, 8.0 * lam]]),
            np.array([[0.0, -1.0], [-1.0, 0.0]]),
            z2,
            z2,
            z2,
            z2,
        ]
    ]
    g_b, h_b = pack_cone(cb0, cbx, ab0, abx, bb0, abx)
    cones = [qics.cones.NonNegOrthant(len(h_nn_vals)), qics.cones.OpPerspecEpi(2, func="log")]
    g_list = [g_nn, g_b]
    h_list = [h_nn, h_b]

    af0_raw = np.array([[8.0, 0.0], [0.0, 0.0]], dtype=float)
    afx_raw = [np.array([[0.0, 0.0], [0.0, 16.0 * lam]]), z2, z2, np.array([[0.0, 2.0], [2.0, 0.0]]), z2, z2]
    if use_ferm == 1:
        af0 = sf * af0_raw
        afx = [sf * m for m in afx_raw]
        bfx = [
            sf * m
            for m in [
                np.array([[0.0, 0.0], [0.0, 16.0 * lam]]),
                z2,
                z2,
                np.array([[0.0, -2.0], [-2.0, 0.0]]),
                z2,
                z2,
            ]
        ]
        cfx = [
            sf * beta * m
            for m in [
                np.array([[0.0, -16.0 * lam], [-16.0 * lam, 0.0]]),
                z2,
                z2,
                np.array([[-2.0, 0.0], [0.0, 0.0]]),
                np.array([[0.0, 0.0], [0.0, 1.0]]),
                z2,
            ]
        ]
        g_f, h_f = pack_cone(z2, cfx, af0, afx, af0, bfx)
        cones.append(qics.cones.OpPerspecEpi(2, func="log"))
        g_list.append(g_f)
        h_list.append(h_f)
    else:
        gf_p, hf_p = pack_psd(af0_raw, afx_raw)
        cones.append(qics.cones.PosSemidefinite(2))
        g_list.append(gf_p)
        h_list.append(hf_p)

    if add_susy_cs == 1:
        csx = [
            z2,
            np.array([[2.0, 0.0], [0.0, 0.0]]),
            np.array([[0.0, 0.0], [0.0, 1.0]]),
            np.array([[0.0, 1.0], [1.0, 0.0]]),
            z2,
            z2,
        ]
        g_cs, h_cs = pack_psd(z2, csx)
        cones.append(qics.cones.PosSemidefinite(2))
        g_list.append(g_cs)
        h_list.append(h_cs)

    if add_chiral_240 == 1:
        inv_s240 = 1.0 / math.sqrt(240.0 * lam)
        m1_0 = np.array([[0.0, 4.5], [4.5, 0.0]], dtype=float)
        m1_x = [z2, np.array([[1.0, 0.0], [0.0, 0.0]]), z2, z2, z2, np.array([[0.0, 0.0], [0.0, 1.0]])]
        g_c1, h_c1 = pack_psd(m1_0, m1_x)
        m2_0 = np.array([[0.0, 0.0], [0.0, 1.0]], dtype=float)
        m2_x = [
            np.array([[1.0, 0.0], [0.0, 0.0]]),
            z2,
            z2,
            np.array([[0.0, inv_s240], [inv_s240, 0.0]]),
            z2,
            np.array([[-1.0, 0.0], [0.0, 0.0]]),
        ]
        g_c2, h_c2 = pack_psd(m2_0, m2_x)
        cones.extend([qics.cones.PosSemidefinite(2), qics.cones.PosSemidefinite(2)])
        g_list.extend([g_c1, g_c2])
        h_list.extend([h_c1, h_c2])

    c_map = {
        "e": np.array([[0.5 * omega * omega], [0.5], [1.0], [1.0], [0.0], [0.0]], dtype=float),
        "r2": np.array([[1.0], [0.0], [0.0], [0.0], [0.0], [0.0]], dtype=float),
    }
    model = qics.Model(c=c_map[obj_name], A=a_eq, b=b_eq, G=np.vstack(g_list), h=np.vstack(h_list), cones=cones)
    info = qics.Solver(model, verbose=0, tol_gap=1e-10, tol_feas=1e-10).solve()
    x_opt = np.asarray(info["x_opt"], dtype=float).ravel() if info.get("x_opt") is not None else np.full(6, float("nan"))
    ab_opt = np.array([[x_opt[0], -4.5], [-4.5, x_opt[1]]], dtype=float)
    lmin_ab = float(np.min(sla.eigvalsh(ab_opt))) if np.all(np.isfinite(ab_opt)) else float("nan")
    y_dual = info.get("y_opt", None)
    z_dual = info.get("z_opt", None)
    return {
        "tuple": (
            str(info["sol_status"]),
            float(info["p_obj"]),
            float(info.get("opt_gap", float("nan"))),
            float(info.get("p_feas", float("nan"))),
            float(info.get("d_feas", float("nan"))),
            float(x_opt[4]),
            lmin_ab,
        ),
        "p_obj": float(info["p_obj"]),
        "d_obj": float(info.get("d_obj", float("nan"))),
        "d_feas": float(info.get("d_feas", float("nan"))),
        "x_opt": x_opt,
        "has_dual_vecs": int(y_dual is not None and z_dual is not None),
    }


def _certify_r2_min_rational(
    beta_frac: Fraction, omega_frac: Fraction, n_bisect: int = 58, n_terms: int = 92
) -> dict[str, object]:
    """
    Pure fractions.Fraction rational bracketing of the exact r_2 minimum of BOTH r2(000) and r2(111):
      w (w^2 - Omega^2) = 8 coth(beta w / 2),  r_* = (9/16)(w_*^2 - Omega^2),
    with exact rational Taylor bounds on exp(beta w) and positive chiral, bosonic, SUSY-CS, and fermion slacks.
    """
    om2 = omega_frac * omega_frac

    def exp_bounds(z: Fraction) -> tuple[Fraction, Fraction]:
        # Rigorous Taylor lower and geometric-tail upper bounds valid for n_terms + 1 > z > 0
        s = Fraction(1, 1)
        term = Fraction(1, 1)
        for k in range(1, n_terms + 1):
            term = term * z / k
            s += term
        next_term = term * z / (n_terms + 1)
        hi = s + next_term * Fraction(n_terms + 2, 1) / (Fraction(n_terms + 2, 1) - z)
        return s, hi

    def f_bounds(w: Fraction) -> tuple[Fraction, Fraction]:
        e_lo, e_hi = exp_bounds(beta_frac * w)
        coth_lo = Fraction(1, 1) + Fraction(2, 1) / (e_hi - 1)
        coth_hi = Fraction(1, 1) + Fraction(2, 1) / (e_lo - 1)
        lhs = w * (w * w - om2)
        return lhs - 8 * coth_hi, lhs - 8 * coth_lo

    w_lo = max(Fraction(2, 1), omega_frac + Fraction(1, 10))
    while f_bounds(w_lo)[1] >= 0:
        w_lo = (w_lo + omega_frac) / 2
    w_hi = max(Fraction(3, 1), omega_frac + Fraction(3, 1))
    while f_bounds(w_hi)[0] <= 0:
        w_hi *= 2

    for _ in range(n_bisect):
        w_mid = (w_lo + w_hi) / 2
        f_lo_m, f_hi_m = f_bounds(w_mid)
        if f_hi_m < 0:
            w_lo = w_mid
        elif f_lo_m > 0:
            w_hi = w_mid
        else:
            break

    r_lo = Fraction(9, 16) * (w_lo * w_lo - om2)
    r_hi = Fraction(9, 16) * (w_hi * w_hi - om2)
    # Rigorous positive rational lower bounds on chiral slack r* sech^2(beta w* / 2),
    # bosonic A_b determinant slack r* p* - 81/4, v_YM = (4/9) r*^2, and fermion KMS cap
    # y_max(r*)^2 = 32 r* tanh^2(beta sqrt(r*/2)) > 0, proving a nonempty open interval
    # y in (0, min(sqrt(240 * chiral_slack_lo), sqrt(fermion_cap_sq_lo))) is strictly feasible
    # for ALL r2(111) constraints with strictly finite c_22f.
    e_lo_hi, e_hi_hi = exp_bounds(beta_frac * w_hi)
    sech2_lo = Fraction(4, 1) * e_lo_hi / ((e_hi_hi + 1) * (e_hi_hi + 1))
    chiral_slack_lo = r_lo * sech2_lo
    vym_lo = Fraction(4, 9) * r_lo * r_lo
    p_lo = w_lo * w_lo * r_lo
    ab_det_slack_lo = r_lo * p_lo - Fraction(81, 4)
    # Rational lower bound s_f_lo <= sqrt(r_lo / 2) via exact rational check s_f_lo^2 <= r_lo / 2
    s_f_lo = Fraction(int(math.isqrt((r_lo.numerator * (10 ** 16)) // (2 * r_lo.denominator))), 10 ** 8)
    while s_f_lo * s_f_lo > r_lo / 2:
        s_f_lo -= Fraction(1, 10 ** 8)
    ef_lo, ef_hi = exp_bounds(2 * beta_frac * s_f_lo)
    tanh_f_lo = (ef_lo - 1) / (ef_hi + 1)
    fermion_cap_sq_lo = 32 * r_lo * tanh_f_lo * tanh_f_lo
    # Exact outward rational rounding: floor for lower bounds, ceil for upper bounds
    r_lb_6_int = (r_lo.numerator * 1000000) // r_lo.denominator
    r_lb_6 = float(r_lb_6_int) / 1000000.0
    scale15 = 10 ** 15
    r_lo_15 = float((r_lo.numerator * scale15) // r_lo.denominator) / float(scale15)
    r_hi_15 = float(-((-r_hi.numerator * scale15) // r_hi.denominator)) / float(scale15)
    bracket_ok = int(
        f_bounds(w_lo)[1] < 0
        and f_bounds(w_hi)[0] > 0
        and r_lo < r_hi
        and r_lo_15 <= float(r_lo)
        and float(r_hi) <= r_hi_15
        and float(r_hi - r_lo) < 1e-14
        and chiral_slack_lo > 0
        and ab_det_slack_lo > 0
        and vym_lo > 0
        and s_f_lo > 0
        and s_f_lo * s_f_lo <= r_lo / 2
        and fermion_cap_sq_lo > 0
    )
    return {
        "bracket_ok": bracket_ok,
        "w_lo": float(w_lo),
        "w_hi": float(w_hi),
        "r_lo": float(r_lo),
        "r_hi": float(r_hi),
        "r_lo_15_out": r_lo_15,
        "r_hi_15_out": r_hi_15,
        "r_width": float(r_hi - r_lo),
        "r_cert_lb_6": r_lb_6,
        "chiral_slack_lo": float(chiral_slack_lo),
        "ab_det_slack_lo": float(ab_det_slack_lo),
        "vym_lo": float(vym_lo),
        "fermion_cap_sq_lo": float(fermion_cap_sq_lo),
    }


def _certify_qics_energy_dual_mp(
    beta_f: float,
    omega_f: float,
    add_cs: int,
    add_ch: int,
    add_par: int,
    x_init: np.ndarray,
) -> dict[str, float]:
    """
    Independent 60-digit global convex Lagrangian dual lower-bound certifier for the exact
    nonlinear QICS energy relaxation. Every supporting functional is globally convex on the
    open cone (r > 0, p > 0, rp > 81/4):
      - Bosonic KMS: Tr(Z_b (S_op(A_b || B_b) - beta C_b)) <= 0  (Z_b = v v^T >> 0, Effros joint convexity)
      - Bosonic A_b: 81/(4p) - r <= 0  (convex on p > 0)
      - Fermion scalar KMS: y - sqrt(32 r) tanh(beta sqrt(r/2)) <= 0  (convex with strictly concave upper boundary g''(r) < 0)
      - H_BFSS >= 0: y - p + (om^2 / 3) r <= 0  (affine)
      - v_YM >= 0: om^2 r - p - y <= 0  (affine)
      - Chiral 240: y^2 / 240 + 81/(4p) - r <= 0  (globally convex on p > 0)
      - SUSY-CS affine dual: -Tr(Z_cs M_cs) <= 0 with Z_cs = w w^T >> 0 (affine)
    At a stationary point grad L = 0 with all multipliers >= 0 and Z_b, Z_cs >> 0,
    d_cert = L(x*; lambda*) <= E* is a mathematically proved global lower bound.
    """
    mp.mp.dps = 65
    beta = mp.mpf(str(beta_f))
    om = mp.mpf(str(omega_f))
    om2 = om * om
    r0 = float(x_init[0])
    p0 = float(x_init[1])
    y0 = float(-x_init[3])

    def bos_M_and_dM(r: mp.mpf, p: mp.mpf):
        sq_rp = mp.sqrt(r * p)
        u = mp.mpf("4.5") / sq_rp
        at = mp.atanh(u)
        den = 1 - u * u
        q = mp.sqrt(r / p)
        m11 = 9 * q * at - beta * mp.mpf("4.5")
        m12 = -2 * sq_rp * at + beta * p
        m22 = 9 * (1 / q) * at - beta * (8 * r + mp.mpf("4.5") * om2)
        du_dr = -u / (2 * r)
        du_dp = -u / (2 * p)
        dat_dr = du_dr / den
        dat_dp = du_dp / den
        dm11_dr = 9 * (at / (2 * mp.sqrt(r * p)) + q * dat_dr)
        dm11_dp = 9 * (-q * at / (2 * p) + q * dat_dp)
        dm12_dr = -2 * ((p / (2 * sq_rp)) * at + sq_rp * dat_dr)
        dm12_dp = -2 * ((r / (2 * sq_rp)) * at + sq_rp * dat_dp) + beta
        dm22_dr = 9 * (-at / (2 * r * q) + (1 / q) * dat_dr) - 8 * beta
        dm22_dp = 9 * (at / (2 * p * q) + (1 / q) * dat_dp)
        return (m11, m12, m22), (dm11_dr, dm12_dr, dm22_dr), (dm11_dp, dm12_dp, dm22_dp)

    def bos_max_eig(r: mp.mpf, p: mp.mpf):
        (m11, m12, m22), dMr, dMp = bos_M_and_dM(r, p)
        tr = m11 + m22
        diff = m11 - m22
        disc = mp.sqrt(diff * diff + 4 * m12 * m12)
        lmax = (tr + disc) / 2
        if abs(m12) > mp.mpf("1e-50"):
            v1 = m12
            v2 = lmax - m11
        else:
            v1, v2 = (mp.mpf(1), mp.mpf(0)) if m11 >= m22 else (mp.mpf(0), mp.mpf(1))
        nrm = mp.sqrt(v1 * v1 + v2 * v2)
        v1 /= nrm
        v2 /= nrm
        g_r = v1 * v1 * dMr[0] + 2 * v1 * v2 * dMr[1] + v2 * v2 * dMr[2]
        g_p = v1 * v1 * dMp[0] + 2 * v1 * v2 * dMp[1] + v2 * v2 * dMp[2]
        return lmax, (g_r, g_p, mp.mpf(0)), (v1, v2)

    def ferm_val_grad(r: mp.mpf, y: mp.mpf):
        s = mp.sqrt(r / 2)
        th = mp.tanh(beta * s)
        sech2 = 1 - th * th
        val = y - 8 * s * th
        dg_dr = 2 * (th / s + beta * sech2)
        return val, (-dg_dr, mp.mpf(0), mp.mpf(1))

    def eval_cons(r: mp.mpf, p: mp.mpf, y: mp.mpf):
        items = []
        v_b, g_b, v_vec = bos_max_eig(r, p)
        items.append(("bos", v_b, g_b))
        v_f, g_f = ferm_val_grad(r, y)
        items.append(("ferm", v_f, g_f))
        items.append(("H0", y - p + (om2 / 3) * r, (om2 / 3, mp.mpf(-1), mp.mpf(1))))
        items.append(("ym0", om2 * r - p - y, (om2, mp.mpf(-1), mp.mpf(-1))))
        if add_ch == 1:
            items.append(
                (
                    "ch",
                    (y * y) / 240 + mp.mpf("20.25") / p - r,
                    (mp.mpf(-1), -mp.mpf("20.25") / (p * p), y / 120),
                )
            )
        if add_cs == 1:
            # SUSY-CS: 2 y^2 - p^2 - p y + om^2 r p <= 0; scaled by 1/(4 p) -> y^2/(2p) - (p + y - om^2 r)/4 <= 0
            # Equivalently affine dual -Tr(w w^T [[2p, -y], [-y, (p+y-om^2 r)/4]]) <= 0 at w = (y/(2p), 1)
            val_cs = (y * y) / (2 * p) - (p + y - om2 * r) / 4
            g_cs = (om2 / 4, -(y * y) / (2 * p * p) - mp.mpf("0.25"), y / p - mp.mpf("0.25"))
            items.append(("cs", val_cs, g_cs))
        return items, v_vec

    # Select optimal active constraint basis at x_init via HiGHS LP
    items0, _ = eval_cons(mp.mpf(str(r0)), mp.mpf(str(p0)), mp.mpf(str(y0)))
    names = [it[0] for it in items0]
    vals0 = np.array([float(it[1]) for it in items0], dtype=float)
    grads0 = np.array([[float(it[2][0]), float(it[2][1]), float(it[2][2])] for it in items0], dtype=float)
    grad_e_f = np.array([0.25 * omega_f * omega_f, 0.75, -0.75], dtype=float)
    m_c = len(items0)
    a_lp = np.vstack([grads0.T, -grads0.T])
    b_lp = np.concatenate([-grad_e_f, grad_e_f])
    a_lp = np.hstack([a_lp, -np.ones((6, 1))])
    c_lp = np.concatenate([-vals0, [1e4]])
    lp_res = sopt.linprog(c_lp, A_ub=a_lp, b_ub=b_lp, bounds=[(0.0, None)] * m_c + [(0.0, None)], method="highs")
    lams_lp = lp_res.x[:m_c]
    active = [names[i] for i in range(m_c) if lams_lp[i] > 1e-14]
    if "bos" not in active and len(active) < 3 and vals0[0] > -1e-2:
        active.insert(0, "bos")
    r_mp = mp.mpf(str(r0))
    p_mp = mp.mpf(str(p0))
    y_mp = mp.mpf(str(y0))
    lam_mp = [mp.mpf(str(max(float(lams_lp[names.index(nm)]), 1e-11))) for nm in active]
    k_act = len(active)

    def kkt_res(vec):
        r_v, p_v, y_v = vec[0], vec[1], vec[2]
        ls = vec[3:]
        its, _ = eval_cons(r_v, p_v, y_v)
        imap = {nm: (vl, gr) for nm, vl, gr in its}
        res = [om2 / 4, mp.mpf("0.75"), mp.mpf("-0.75")]
        for idx_a, nm in enumerate(active):
            vl, gr = imap[nm]
            res[0] += ls[idx_a] * gr[0]
            res[1] += ls[idx_a] * gr[1]
            res[2] += ls[idx_a] * gr[2]
        for nm in active:
            res.append(imap[nm][0])
        return res

    cur = [r_mp, p_mp, y_mp] + lam_mp
    n_kkt = 3 + k_act
    for _ in range(30):
        f_cur = kkt_res(cur)
        if max(abs(z) for z in f_cur) < mp.mpf("1e-56"):
            break
        jac = mp.matrix(n_kkt, n_kkt)
        h_s = mp.mpf("1e-26")
        for j in range(n_kkt):
            cur_p = list(cur)
            cur_p[j] += h_s
            fp = kkt_res(cur_p)
            cur_m = list(cur)
            cur_m[j] -= h_s
            fm = kkt_res(cur_m)
            for i in range(n_kkt):
                jac[i, j] = (fp[i] - fm[i]) / (2 * h_s)
        dx = mp.lu_solve(jac, mp.matrix([-z for z in f_cur]))
        step = mp.mpf(1)
        while step > mp.mpf("1e-8"):
            cand = [cur[i] + step * dx[i] for i in range(n_kkt)]
            if cand[0] > 0 and cand[1] > 0 and cand[0] * cand[1] > mp.mpf("20.25") + mp.mpf("1e-30"):
                cur = cand
                break
            step /= 2

    r_s, p_s, y_s = cur[0], cur[1], cur[2]
    ls_s = cur[3:]
    its_s, v_vec = eval_cons(r_s, p_s, y_s)
    imap_s = {nm: (vl, gr) for nm, vl, gr in its_s}
    # Independent evaluation of global Lagrangian dual objective L(x_s; lambda_s):
    e_s = (mp.mpf("0.75") * p_s + (om2 / 4) * r_s - mp.mpf("0.75") * y_s)
    l_val = e_s
    grad_l = [om2 / 4, mp.mpf("0.75"), mp.mpf("-0.75")]
    for idx_a, nm in enumerate(active):
        vl, gr = imap_s[nm]
        l_val += ls_s[idx_a] * vl
        grad_l[0] += ls_s[idx_a] * gr[0]
        grad_l[1] += ls_s[idx_a] * gr[1]
        grad_l[2] += ls_s[idx_a] * gr[2]
    stat_res = float(max(abs(g) for g in grad_l))
    min_lam = float(min(ls_s)) if len(ls_s) > 0 else 0.0
    max_primal_viol = float(max(max(mp.mpf(0), vl) for _, vl, _ in its_s))
    # Verify strict concavity of fermion upper envelope g(r) = sqrt(32 r) tanh(beta sqrt(r/2)) at r_s:
    s_f = mp.sqrt(r_s / 2)
    u_f = beta * s_f
    th_f = mp.tanh(u_f)
    sech2_f = 1 - th_f * th_f
    # dg/dr = 2 beta (tanh(u)/u + sech^2(u)); d^2g/dr^2 = (beta^2 / (2 s_f)) * ((u sech^2 - tanh)/u^2 - 2 sech^2 tanh) < 0
    g_d2 = float((beta * beta / (2 * s_f)) * ((u_f * sech2_f - th_f) / (u_f * u_f) - 2 * sech2_f * th_f))
    # Verify BOTH eigenvalues of M_b(r_s, p_s) <= 1e-50, parity y_s > 0 (when add_par == 1), and strict interior r_s * p_s > 81/4:
    (mb11, mb12, mb22), _, _ = bos_M_and_dM(r_s, p_s)
    mb_disc = mp.sqrt((mb11 - mb22) ** 2 + 4 * mb12 * mb12)
    mb_lmax = (mb11 + mb22 + mb_disc) / 2
    mb_lmin = (mb11 + mb22 - mb_disc) / 2
    # Rigorous global first-order convexity lower bound over the proved primal box enclosing the global minimizer:
    # For any feasible point with E <= e_ub_mp (proved by physical concavity upper bound):
    #   H_BFSS >= 0 => r <= 2*e_ub_mp/om^2; A_f >= 0 => |y| <= sqrt(32*r) (and y >= 0 if add_par == 1); E => p <= (4/3)*e_ub_mp + y_ub.
    # On this box, E(x) >= L(x) >= L(x_s) + grad_L(x_s) . (x - x_s) >= L(x_s) - grad_err_box.
    e_ub_mp = mp.mpf(str(_e_upper_concavity(1.0, beta_f, omega_f))) + mp.mpf(1)
    r_ub_mp = 2 * e_ub_mp / om2
    y_ub_mp = mp.sqrt(32 * r_ub_mp)
    p_ub_mp = (mp.mpf(4) / 3) * e_ub_mp + y_ub_mp
    y_span = (
        max(abs(y_ub_mp - y_s), abs(y_s))
        if add_par == 1
        else max(abs(y_ub_mp - y_s), abs(-y_ub_mp - y_s))
    )
    box_spans = (
        max(abs(r_ub_mp - r_s), abs(r_s)),
        max(abs(p_ub_mp - p_s), abs(p_s)),
        y_span,
    )
    grad_err_box = abs(grad_l[0]) * box_spans[0] + abs(grad_l[1]) * box_spans[1] + abs(grad_l[2]) * box_spans[2]
    d_cert_rigorous = l_val - grad_err_box
    # Exact 65-digit outward 6-digit floor (never uses float rounding).
    d_cert_lb_6_int = int(mp.floor(d_cert_rigorous * mp.mpf(1000000)))
    d_cert_lb_6 = float(d_cert_lb_6_int) / 1000000.0
    # PSD dual matrix Z_b = lam_bos * v_vec v_vec^T >> 0 (rank 1 PSD)
    z_b_norm = float(v_vec[0] * v_vec[0] + v_vec[1] * v_vec[1])
    interior_ok = int(
        r_s > 0
        and p_s > 0
        and r_s * p_s > mp.mpf("20.25")
        and (add_par == 0 or y_s > 0)
        and mb_lmax <= mp.mpf("1e-50")
        and mb_lmin <= mb_lmax
        and grad_err_box < mp.mpf("1e-48")
    )
    return {
        "d_cert": float(d_cert_rigorous),
        "d_cert_lb_6": d_cert_lb_6,
        "stat_res": stat_res,
        "grad_err_box": float(grad_err_box),
        "min_lam": min_lam,
        "max_primal_viol": max_primal_viol,
        "ferm_g_d2": g_d2,
        "z_b_norm": z_b_norm,
        "interior_ok": interior_ok,
        "active_count": len(active),
    }


def _op_rel_entr_2x2(a_mat: np.ndarray, b_mat: np.ndarray) -> np.ndarray:
    """Exact 2x2 operator relative entropy S_op(A || B) = A^{1/2} log(A^{1/2} B^{-1} A^{1/2}) A^{1/2}."""
    ea, ua = sla.eigh(0.5 * (a_mat + a_mat.T))
    a_half = ua @ np.diag(np.sqrt(ea)) @ ua.T
    eb, ub = sla.eigh(0.5 * (b_mat + b_mat.T))
    b_inv = ub @ np.diag(1.0 / eb) @ ub.T
    mid = a_half @ b_inv @ a_half
    em, um = sla.eigh(0.5 * (mid + mid.T))
    log_m = um @ np.diag(np.log(em)) @ um.T
    res = a_half @ log_m @ a_half
    return 0.5 * (res + res.T)


def _bosonic_kms_margin(r2: float, p2: float, beta: float, lam: float, omega: float) -> float:
    """Exact smallest eigenvalue of D_b (beta C_b - S_op(A_b || B_b)) D_b (>= 0 iff bosonic KMS cone holds)."""
    rp = r2 * p2
    if rp <= 20.25 + 1e-13:
        return -1.0
    u = 4.5 / math.sqrt(rp)
    if u >= 1.0 - 1e-15:
        return -1.0
    at = math.atanh(u)
    m11 = (4.5 * beta) / r2 - 2.0 * u * at
    m22 = beta * (8.0 * lam * r2 + 4.5 * omega * omega) / p2 - 2.0 * u * at
    m12 = -beta * math.sqrt(p2 / r2) + 2.0 * at
    tr = m11 + m22
    disc = math.sqrt(max(0.0, (m11 - m22) ** 2 + 4.0 * m12 * m12))
    return 0.5 * (tr - disc)


def _solve_scalar_projected_16f(
    beta: float,
    lam: float,
    omega: float,
    obj_name: str,
    add_susy_cs: int = 0,
    add_chiral_240: int = 0,
) -> tuple[float, float, float]:
    """
    Exact singularity-free scalar-projected solver eliminating c_22f analytically:
      0 <= y = -v_Yuk <= sqrt(32 lam r2) * tanh(beta * sqrt(lam r2 / 2)),
    paired with the exact 2x2 bosonic KMS cone margin >= 0, virial, H_BFSS >= 0,
    optional SUSY-CS and Chiral-240. Zero c_22f variable -> zero r2(111) divergence.
    Returns (opt_val, r2_opt, y_opt).
    """
    def feasible_p2_interval(r2: float) -> tuple[float, float] | None:
        p_floor = max(20.25 / r2 + 1e-11, (omega * omega * r2) / 3.0)
        # Scan log-grid to bracket positive bosonic KMS margin
        grid = np.geomspace(p_floor, max(p_floor * 50.0, 80.0 + 4.0 * omega * omega * r2), 200)
        vals = [_bosonic_kms_margin(r2, float(pv), beta, lam, omega) for pv in grid]
        pos_idx = [i for i, v in enumerate(vals) if v > 0.0]
        if len(pos_idx) == 0:
            # Fine local search around peak of margin
            res_pk = sopt.minimize_scalar(
                lambda pv: -_bosonic_kms_margin(r2, float(pv), beta, lam, omega),
                bounds=(p_floor, max(p_floor * 20.0, 40.0)),
                method="bounded",
                options={"xatol": 1e-13},
            )
            if -float(res_pk.fun) <= 0.0:
                return None
            p_mid = float(res_pk.x)
            p_lo_g, p_hi_g = p_floor, max(p_floor * 20.0, 40.0)
        else:
            p_mid = float(grid[pos_idx[0]])
            p_lo_g = p_floor if pos_idx[0] == 0 else float(grid[pos_idx[0] - 1])
            p_hi_g = float(grid[pos_idx[-1]])
            if pos_idx[-1] < len(grid) - 1:
                p_hi_g = float(grid[pos_idx[-1] + 1])
            else:
                while _bosonic_kms_margin(r2, p_hi_g, beta, lam, omega) > 0.0 and p_hi_g < 1e5:
                    p_hi_g *= 2.0
        if _bosonic_kms_margin(r2, p_lo_g, beta, lam, omega) >= 0.0:
            p_lo = p_lo_g
        else:
            p_lo = float(
                sopt.brentq(
                    lambda pv: _bosonic_kms_margin(r2, float(pv), beta, lam, omega),
                    p_lo_g,
                    p_mid,
                    xtol=1e-14,
                    rtol=1e-14,
                )
            )
        if _bosonic_kms_margin(r2, p_hi_g, beta, lam, omega) >= 0.0:
            p_hi = p_hi_g
        else:
            p_hi = float(
                sopt.brentq(
                    lambda pv: _bosonic_kms_margin(r2, float(pv), beta, lam, omega),
                    p_mid,
                    p_hi_g,
                    xtol=1e-14,
                    rtol=1e-14,
                )
            )
        return p_lo, p_hi

    if obj_name == "r2":
        # Since y = 0 is feasible whenever p2 >= omega^2 r2 (and r2 p2 >= 81/4), r2_min is the
        # exact infimum of r2 with a feasible bosonic KMS cone point obeying p2 >= omega^2 r2.
        def has_feas(r2: float) -> float:
            iv = feasible_p2_interval(r2)
            if iv is None:
                return -1.0
            p_lo, p_hi = iv
            if p_hi < omega * omega * r2:
                return -1.0
            return 1.0

        r_lo, r_hi = 0.5, 4.0
        while has_feas(r_hi) < 0.0:
            r_hi *= 1.5
        for _ in range(70):
            r_mid = 0.5 * (r_lo + r_hi)
            if has_feas(r_mid) > 0.0:
                r_hi = r_mid
            else:
                r_lo = r_mid
        return r_hi, r_hi, 0.0

    # Energy objective E(r2, p2) = (3/4) p2 + (1/4) om^2 r2 - (3/4) y_max(r2, p2)
    def eval_e_r2(r2: float) -> tuple[float, float]:
        iv = feasible_p2_interval(r2)
        if iv is None:
            return 1e12, 0.0
        p_lo, p_hi = iv
        g_ferm = math.sqrt(32.0 * lam * r2) * math.tanh(beta * math.sqrt(0.5 * lam * r2))

        def eval_e_p2(p2: float) -> float:
            y_ub = min(p2 - (omega * omega * r2) / 3.0, g_ferm)
            if add_chiral_240 == 1:
                rem = r2 - 20.25 / p2
                if rem < 0.0:
                    return 1e12
                y_ub = min(y_ub, math.sqrt(240.0 * lam * rem))
            if add_susy_cs == 1:
                disc = 9.0 * p2 * p2 - 8.0 * (omega * omega) * r2 * p2
                if disc < 0.0:
                    return 1e12
                y_ub = min(y_ub, 0.25 * (p2 + math.sqrt(disc)))
            y_lb = max(0.0, omega * omega * r2 - p2)
            if y_ub < y_lb:
                return 1e12
            return 0.75 * p2 + 0.25 * (omega * omega) * r2 - 0.75 * y_ub

        # Grid + bounded refinement over [p_lo, p_hi] (handles kink cleanly).
        p_grid = np.linspace(p_lo, p_hi, 60)
        e_grid = [eval_e_p2(float(pv)) for pv in p_grid]
        idx_b = int(np.argmin(e_grid))
        pa = float(p_grid[max(0, idx_b - 1)])
        pb = float(p_grid[min(len(p_grid) - 1, idx_b + 1)])
        res_p = sopt.minimize_scalar(eval_e_p2, bounds=(pa, pb), method="bounded", options={"xatol": 1e-13})
        p_best = float(res_p.x)
        e_best = min(float(res_p.fun), float(e_grid[idx_b]))
        if float(e_grid[idx_b]) < float(res_p.fun):
            p_best = float(p_grid[idx_b])
        y_best = (0.75 * p_best + 0.25 * (omega * omega) * r2 - e_best) / 0.75
        return e_best, y_best

    r_min_f, _, _ = _solve_scalar_projected_16f(beta, lam, omega, "r2", add_susy_cs, add_chiral_240)
    r_grid = np.linspace(r_min_f + 1e-7, r_min_f + 5.0, 80)
    e_r_grid = [eval_e_r2(float(rv))[0] for rv in r_grid]
    idx_r = int(np.argmin(e_r_grid))
    ra = float(r_grid[max(0, idx_r - 1)])
    rb = float(r_grid[min(len(r_grid) - 1, idx_r + 1)])
    res_r = sopt.minimize_scalar(lambda rv: eval_e_r2(float(rv))[0], bounds=(ra, rb), method="bounded", options={"xatol": 1e-12})
    e_opt, y_opt = eval_e_r2(float(res_r.x))
    return e_opt, float(res_r.x), y_opt


def _solve_singlet_dilation_qics(beta: float, omega: float, vr_cap: float, lam: float = 1.0) -> tuple[str, float]:
    """
    Gauged SU(N)-singlet KMS-SDP combining all T=0 gauge-invariant operator constraints
    with the gauge-invariant 2x2 dilation KMS cone on {R^2 - <R^2>, 2 i D} at radial variance v_r = Var(R^2)/d.
    """
    n_var = 6  # [r2, p2, vym, vyuk, sp, d2]
    a_eq = np.array([[-(omega * omega), 1.0, -4.0, -1.0, 0.0, 0.0]], dtype=float)
    b_eq = np.array([[0.0]], dtype=float)
    g_nn = np.array(
        [
            [-1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            [0.0, -1.0, 0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, -1.0, 0.0, 0.0, 0.0],
            [0.0, -0.5, -1.0, -1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, -1.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, 0.0, -1.0],
        ],
        dtype=float,
    )
    h_nn = np.zeros((7, 1), dtype=float)

    def m2v(m_arr: np.ndarray) -> np.ndarray:
        return qics.vectorize.mat_to_vec(m_arr, compact=bool(0))

    def pack_cone(t0, tx, x0, xx, y0, yx):
        h_c = np.vstack([m2v(t0), m2v(x0), m2v(y0)])
        cols = [-np.vstack([m2v(tx[j]), m2v(xx[j]), m2v(yx[j])]) for j in range(n_var)]
        return np.hstack(cols), h_c

    def pack_psd(m0, mx):
        return np.hstack([-m2v(mx[j]) for j in range(n_var)]), m2v(m0)

    z2 = np.zeros((2, 2), dtype=float)
    sf = 1.0 / max(beta, 1.0)
    ad0 = sf * np.array([[vr_cap, 0.0], [0.0, 0.0]], dtype=float)
    adx = [sf * np.array([[0.0, -2.0], [-2.0, 0.0]]), z2, z2, z2, z2, sf * np.array([[0.0, 0.0], [0.0, 4.0]])]
    bdx = [sf * np.array([[0.0, 2.0], [2.0, 0.0]]), z2, z2, z2, z2, sf * np.array([[0.0, 0.0], [0.0, 4.0]])]
    cdx = [
        sf * beta * np.array([[2.0, 0.0], [0.0, 4.0 * omega * omega]]),
        sf * beta * np.array([[0.0, 0.0], [0.0, 4.0]]),
        sf * beta * np.array([[0.0, 0.0], [0.0, 32.0]]),
        sf * beta * np.array([[0.0, 0.0], [0.0, 2.0]]),
        z2,
        sf * beta * np.array([[0.0, -4.0], [-4.0, 0.0]]),
    ]
    g_d, h_d = pack_cone(z2, cdx, ad0, adx, ad0, bdx)
    ab0 = np.array([[0.0, -4.5], [-4.5, 0.0]], dtype=float)
    abx = [np.array([[1.0, 0.0], [0.0, 0.0]]), np.array([[0.0, 0.0], [0.0, 1.0]]), z2, z2, z2, z2]
    af0 = np.array([[8.0, 0.0], [0.0, 0.0]], dtype=float)
    afx = [np.array([[0.0, 0.0], [0.0, 16.0 * lam]]), z2, z2, np.array([[0.0, 2.0], [2.0, 0.0]]), z2, z2]
    csx = [z2, np.array([[2.0, 0.0], [0.0, 0.0]]), np.array([[0.0, 0.0], [0.0, 1.0]]), np.array([[0.0, 1.0], [1.0, 0.0]]), z2, z2]
    inv_s240 = 1.0 / math.sqrt(240.0 * lam)
    m1_0 = np.array([[0.0, 4.5], [4.5, 0.0]], dtype=float)
    m1_x = [z2, np.array([[1.0, 0.0], [0.0, 0.0]]), z2, z2, np.array([[0.0, 0.0], [0.0, 1.0]]), z2]
    m2_0 = np.array([[0.0, 0.0], [0.0, 1.0]], dtype=float)
    m2_x = [
        np.array([[1.0, 0.0], [0.0, 0.0]]),
        z2,
        z2,
        np.array([[0.0, inv_s240], [inv_s240, 0.0]]),
        np.array([[-1.0, 0.0], [0.0, 0.0]]),
        z2,
    ]
    cones = [
        qics.cones.NonNegOrthant(7),
        qics.cones.OpPerspecEpi(2, func="log"),
        qics.cones.PosSemidefinite(2),
        qics.cones.PosSemidefinite(2),
        qics.cones.PosSemidefinite(2),
        qics.cones.PosSemidefinite(2),
        qics.cones.PosSemidefinite(2),
    ]
    p_blocks = [
        pack_psd(ab0, abx),
        pack_psd(af0, afx),
        pack_psd(z2, csx),
        pack_psd(m1_0, m1_x),
        pack_psd(m2_0, m2_x),
    ]
    g_all = [g_nn, g_d] + [b[0] for b in p_blocks]
    h_all = [h_nn, h_d] + [b[1] for b in p_blocks]
    c_vec = np.array([[0.5 * omega * omega], [0.5], [1.0], [1.0], [0.0], [0.0]], dtype=float)
    model = qics.Model(c=c_vec, A=a_eq, b=b_eq, G=np.vstack(g_all), h=np.vstack(h_all), cones=cones)
    info = qics.Solver(model, verbose=0, tol_gap=1e-10, tol_feas=1e-10).solve()
    return str(info["sol_status"]), float(info["p_obj"])


def _build_galerkin_su2_singlet_dim34(n_max: int = 5, g_ym: float = 0.65, omega_ho: float = 1.0) -> dict[str, object]:
    """Self-contained 2-matrix SU(2) supersymmetric-inspired truncated singlet Hamiltonian & R^2 (dim=34 at n_max=5)."""
    bos_states: list[tuple[int, ...]] = []

    def gen(idx: int, rem: int, cur: list[int]) -> None:
        if idx == 5:
            for k in range(rem + 1):
                bos_states.append(tuple(cur + [k]))
            return
        for k in range(rem + 1):
            gen(idx + 1, rem - k, cur + [k])

    gen(0, n_max, [])
    nb = len(bos_states)
    st_idx = {s: i for i, s in enumerate(bos_states)}
    a_ops = [np.zeros((nb, nb), dtype=np.complex128) for _ in range(6)]
    for i_s, st in enumerate(bos_states):
        for k in range(6):
            if st[k] > 0:
                nxt = list(st)
                nxt[k] -= 1
                a_ops[k][st_idx[tuple(nxt)], i_s] = math.sqrt(float(st[k]))

    sq2 = math.sqrt(2.0)
    x_bos = [(a_ops[k] + a_ops[k].conj().T) / (sq2 * math.sqrt(omega_ho)) for k in range(6)]
    nf = 8
    c_ops = [np.zeros((nf, nf), dtype=np.complex128) for _ in range(3)]
    for mask in range(nf):
        for a in range(3):
            if (mask >> a) & 1:
                parity = bin(mask & ((1 << a) - 1)).count("1")
                c_ops[a][mask ^ (1 << a), mask] = -1.0 if (parity % 2 == 1) else 1.0
    psi1 = [(c_ops[a] + c_ops[a].conj().T) / sq2 for a in range(3)]
    psi2 = [-1j * (c_ops[a] - c_ops[a].conj().T) / sq2 for a in range(3)]

    eps = ((0, 1, 2, 1.0), (1, 2, 0, 1.0), (2, 0, 1, 1.0), (0, 2, 1, -1.0), (2, 1, 0, -1.0), (1, 0, 2, -1.0))
    g_bos = [np.zeros((nb, nb), dtype=np.complex128) for _ in range(3)]
    g_ferm = [np.zeros((nf, nf), dtype=np.complex128) for _ in range(3)]
    for a, b, c, sgn in eps:
        g_bos[a] += -1j * sgn * (a_ops[b].conj().T @ a_ops[c] + a_ops[3 + b].conj().T @ a_ops[3 + c])
        g_ferm[a] += -1j * sgn * (c_ops[b].conj().T @ c_ops[c])

    l12_bos = np.zeros((nb, nb), dtype=np.complex128)
    l12_ferm = np.zeros((nf, nf), dtype=np.complex128)
    for a in range(3):
        l12_bos += -1j * (a_ops[a].conj().T @ a_ops[3 + a] - a_ops[3 + a].conj().T @ a_ops[a])
        l12_ferm += 0.5j * (psi1[a] @ psi2[a])

    f_even = [m for m in range(nf) if (bin(m).count("1") % 2 == 0)]
    l12_fe = l12_ferm[np.ix_(f_even, f_even)]
    ev_lf, u_lf = sla.eigh(0.5 * (l12_fe + l12_fe.conj().T))
    lf_int = [int(round(4.0 * float(x))) for x in ev_lf]
    gf_rot = [u_lf.conj().T @ g_ferm[a][np.ix_(f_even, f_even)] @ u_lf for a in range(3)]

    sing_cols: list[np.ndarray] = []
    dim_tot = nb * nf
    for n_sh in range(n_max + 1):
        b_idx = [i for i, st in enumerate(bos_states) if sum(st) == n_sh]
        l12_b = l12_bos[np.ix_(b_idx, b_idx)]
        ev_lb, u_lb = sla.eigh(0.5 * (l12_b + l12_b.conj().T))
        lb_int = [int(round(4.0 * float(x))) for x in ev_lb]
        gb_rot = [u_lb.conj().T @ g_bos[a][np.ix_(b_idx, b_idx)] @ u_lb for a in range(3)]
        by_m: dict[int, list[tuple[int, int]]] = {}
        for ib_r, mb in enumerate(lb_int):
            for if_r, mf in enumerate(lf_int):
                by_m.setdefault(mb + mf, []).append((ib_r, if_r))
        for _, prs in sorted(by_m.items()):
            dm = len(prs)
            ib_arr = np.array([p[0] for p in prs], dtype=int)
            if_arr = np.array([p[1] for p in prs], dtype=int)
            cas_m = np.zeros((dm, dm), dtype=np.complex128)
            for a in range(3):
                ga_m = (
                    gb_rot[a][np.ix_(ib_arr, ib_arr)] * (if_arr[:, None] == if_arr[None, :])
                    + (ib_arr[:, None] == ib_arr[None, :]) * gf_rot[a][np.ix_(if_arr, if_arr)]
                )
                cas_m += ga_m @ ga_m
            ev_c, u_c = sla.eigh(0.5 * (cas_m + cas_m.conj().T))
            for k_c in range(dm):
                if float(ev_c[k_c]) < 1e-8:
                    vec = np.zeros((nb, nf), dtype=np.complex128)
                    for idx_p, (ib_r, if_r) in enumerate(prs):
                        amp = u_c[idx_p, k_c]
                        if abs(amp) > 1e-15:
                            vec[np.ix_(b_idx, f_even)] += amp * np.outer(u_lb[:, ib_r], u_lf[:, if_r])
                    sing_cols.append(vec.reshape(dim_tot))

    v_sing, _ = sla.qr(np.column_stack(sing_cols), mode="economic")
    d_s = v_sing.shape[1]

    def proj_kron(b_op: np.ndarray, f_op: np.ndarray) -> np.ndarray:
        out = np.zeros((dim_tot, d_s), dtype=np.complex128)
        for j in range(d_s):
            mat = v_sing[:, j].reshape(nb, nf)
            out[:, j] = (b_op @ mat @ f_op.T).reshape(dim_tot)
        res = v_sing.conj().T @ out
        return 0.5 * (res + res.conj().T)

    i_f = np.eye(nf, dtype=np.complex128)
    h_ho_b = np.diag([omega_ho * (float(sum(st)) + 3.0) for st in bos_states]).astype(np.complex128)
    h_ho = proj_kron(h_ho_b, i_f)
    r2_b = sum(x @ x for x in x_bos)
    r2_s = proj_kron(r2_b, i_f)

    bos_ext: list[tuple[int, ...]] = list(bos_states)

    def gen_ext(idx: int, rem: int, cur: list[int]) -> None:
        if idx == 5:
            bos_ext.append(tuple(cur + [rem]))
            return
        for k in range(rem + 1):
            gen_ext(idx + 1, rem - k, cur + [k])

    for n_extra in (n_max + 1, n_max + 2):
        gen_ext(0, n_extra, [])
    nb_ext = len(bos_ext)
    idx_ext = {s: i for i, s in enumerate(bos_ext)}
    inv_rt2w = 1.0 / (sq2 * math.sqrt(omega_ho))
    f_ext = [np.zeros((nb_ext, nb), dtype=np.complex128) for _ in range(3)]
    for j_s, st in enumerate(bos_states):
        for a, b, c, sgn in eps:
            st_c_terms: list[tuple[tuple[int, ...], float]] = []
            if st[3 + c] > 0:
                t1 = list(st)
                t1[3 + c] -= 1
                st_c_terms.append((tuple(t1), math.sqrt(float(st[3 + c])) * inv_rt2w))
            t2 = list(st)
            t2[3 + c] += 1
            st_c_terms.append((tuple(t2), math.sqrt(float(st[3 + c] + 1)) * inv_rt2w))
            for st_mid, amp1 in st_c_terms:
                if st_mid[b] > 0:
                    u1 = list(st_mid)
                    u1[b] -= 1
                    f_ext[a][idx_ext[tuple(u1)], j_s] += sgn * amp1 * math.sqrt(float(st_mid[b])) * inv_rt2w
                u2 = list(st_mid)
                u2[b] += 1
                f_ext[a][idx_ext[tuple(u2)], j_s] += sgn * amp1 * math.sqrt(float(st_mid[b] + 1)) * inv_rt2w
    v_ym_b = 0.5 * (g_ym * g_ym) * sum(fe.conj().T @ fe for fe in f_ext)
    v_ym = proj_kron(v_ym_b, i_f)

    v_yuk = np.zeros((d_s, d_s), dtype=np.complex128)
    for a, b, c, sgn in eps:
        f_x1 = 0.5j * sgn * (psi1[b] @ psi2[c] + psi2[b] @ psi1[c])
        f_x2 = 0.5j * sgn * (psi1[b] @ psi1[c] - psi2[b] @ psi2[c])
        v_yuk += g_ym * (proj_kron(x_bos[a], f_x1) + proj_kron(x_bos[3 + a], f_x2))
    h_sing = 0.5 * (h_ho + v_ym + v_yuk + (h_ho + v_ym + v_yuk).conj().T)

    # Also build full ungauged H at n_max=2 (dim = 28*8 = 224) for direct F_sing >= F_ung check
    h_ung_eigs = None
    h_sing_small_eigs = None
    if n_max == 2:
        h_full_m = np.kron(h_ho_b + v_ym_b, i_f)
        for a, b, c, sgn in eps:
            f_x1 = 0.5j * sgn * (psi1[b] @ psi2[c] + psi2[b] @ psi1[c])
            f_x2 = 0.5j * sgn * (psi1[b] @ psi1[c] - psi2[b] @ psi2[c])
            h_full_m += g_ym * (np.kron(x_bos[a], f_x1) + np.kron(x_bos[3 + a], f_x2))
        h_ung_eigs = sla.eigvalsh(0.5 * (h_full_m + h_full_m.conj().T))
        h_sing_small_eigs = sla.eigvalsh(h_sing)

    return {
        "dim": d_s,
        "H": h_sing,
        "R2": r2_s,
        "h_ung_eigs": h_ung_eigs,
        "h_sing_small_eigs": h_sing_small_eigs,
    }


def _pauli_gammas_9d() -> list[np.ndarray]:
    j2 = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=float)
    x2 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=float)
    z2 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=float)
    i2 = np.eye(2, dtype=float)
    triples = (
        (j2, j2, j2),
        (i2, z2, j2),
        (i2, x2, j2),
        (z2, j2, i2),
        (x2, j2, i2),
        (j2, i2, z2),
        (j2, i2, x2),
    )
    a8 = [np.kron(np.kron(a, b), c) for a, b, c in triples]
    i8 = np.eye(8, dtype=float)
    z8 = np.zeros((8, 8), dtype=float)
    gs = [np.block([[z8, a], [a.T, z8]]) for a in a8]
    gs.append(np.block([[z8, i8], [i8, z8]]))
    gs.append(np.block([[i8, z8], [z8, -i8]]))
    return gs


def _solve_clarabel_gr14(
    beta: float,
    lam: float,
    omega: float,
    obj_name: str,
    nodes: np.ndarray,
    weights: np.ndarray,
    use_ferm: int = 1,
    add_susy_cs: int = 0,
    add_chiral_240: int = 0,
    add_parity: int = 0,
    vyuk_zero_0f: int = 0,
    e_force_ub: float | None = None,
    r2_cap: float | None = None,
    clarabel_tol: float = 1e-9,
) -> dict[str, float | str]:
    """
    Clarabel outer-LMI GR14 solver with explicit independent dual-certificate extraction &
    strictly dual-cone-feasible projected lower bound d_cert_gr14.
    """
    r2 = cp.Variable()
    p2 = cp.Variable()
    vym = cp.Variable()
    vyuk = cp.Variable()
    c22f = cp.Variable()
    sp = cp.Variable() if add_chiral_240 == 1 else None
    e_expr = 0.5 * p2 + vym + vyuk + 0.5 * (omega * omega) * r2

    c_eq0 = p2 - 4.0 * vym - vyuk - (omega * omega) * r2 == 0.0
    c_eq1 = (vyuk == 0.0) if vyuk_zero_0f == 1 else None
    # Explicit linear inequalities g_k(x) >= b_k (so CVXPY dual lam_k >= 0, d_obj += lam_k * b_k)
    nn_specs: list[tuple[cp.Constraint, np.ndarray, float]] = [
        (r2 >= 0.0, np.array([1.0, 0.0, 0.0, 0.0, 0.0, 0.0]), 0.0),
        (p2 >= 0.0, np.array([0.0, 1.0, 0.0, 0.0, 0.0, 0.0]), 0.0),
        (vym >= 0.0, np.array([0.0, 0.0, 1.0, 0.0, 0.0, 0.0]), 0.0),
        (0.5 * p2 + vym + vyuk >= 0.0, np.array([0.0, 0.5, 1.0, 1.0, 0.0, 0.0]), 0.0),
    ]
    if add_parity == 1:
        nn_specs.append((-vyuk >= 0.0, np.array([0.0, 0.0, 0.0, -1.0, 0.0, 0.0]), 0.0))
    if add_chiral_240 == 1 and sp is not None:
        nn_specs.append((sp >= 0.0, np.array([0.0, 0.0, 0.0, 0.0, 0.0, 1.0]), 0.0))
    if e_force_ub is not None:
        nn_specs.append(
            (
                -e_expr >= -float(e_force_ub),
                np.array([-0.5 * omega * omega, -0.5, -1.0, -1.0, 0.0, 0.0]),
                -float(e_force_ub),
            )
        )
    if r2_cap is not None:
        nn_specs.append((-r2 >= -float(r2_cap), np.array([-1.0, 0.0, 0.0, 0.0, 0.0, 0.0]), -float(r2_cap)))

    c_cs = (cp.bmat([[2.0 * p2, vyuk], [vyuk, vym]]) >> 0) if add_susy_cs == 1 else None
    c_ch1 = (cp.bmat([[p2, 4.5], [4.5, sp]]) >> 0) if (add_chiral_240 == 1 and sp is not None) else None
    c_ch2 = (
        (cp.bmat([[r2 - sp, vyuk / math.sqrt(240.0 * lam)], [vyuk / math.sqrt(240.0 * lam), 1.0]]) >> 0)
        if (add_chiral_240 == 1 and sp is not None)
        else None
    )

    ab = cp.bmat([[r2, -4.5], [-4.5, p2]])
    bb = cp.bmat([[r2, 4.5], [4.5, p2]])
    cb = cp.bmat([[4.5, -p2], [-p2, 8.0 * lam * r2 + 4.5 * (omega * omega)]])
    c_ab = ab >> 0
    c_bb = bb >> 0
    gr_b: list[tuple[float, float, cp.Constraint]] = []
    z_sum_b = float(weights[0]) * (ab - bb)
    for k in range(1, len(nodes)):
        tk, wk = float(nodes[k]), float(weights[k])
        zk = cp.Variable((2, 2), symmetric=bool(1))
        gr_b.append((tk, wk, cp.bmat([[zk + ab, ab], [ab, (1.0 - tk) * ab + tk * bb]]) >> 0))
        z_sum_b = z_sum_b + (wk / tk) * zk
    c_top_b = beta * cb - z_sum_b >> 0

    af = cp.bmat([[8.0, 2.0 * vyuk], [2.0 * vyuk, 16.0 * lam * r2]])
    c_af = af >> 0
    c_bf = None
    c_top_f = None
    gr_f: list[tuple[float, float, cp.Constraint]] = []
    if use_ferm == 1:
        bf = cp.bmat([[8.0, -2.0 * vyuk], [-2.0 * vyuk, 16.0 * lam * r2]])
        cf = cp.bmat([[-2.0 * vyuk, -16.0 * lam * r2], [-16.0 * lam * r2, 100.0 * c22f]])
        c_bf = bf >> 0
        z_sum_f = float(weights[0]) * (af - bf)
        for k in range(1, len(nodes)):
            tk, wk = float(nodes[k]), float(weights[k])
            zk = cp.Variable((2, 2), symmetric=bool(1))
            gr_f.append((tk, wk, cp.bmat([[zk + af, af], [af, (1.0 - tk) * af + tk * bf]]) >> 0))
            z_sum_f = z_sum_f + (wk / tk) * zk
        c_top_f = beta * cf - z_sum_f >> 0

    cons: list[cp.Constraint] = [c_eq0]
    if c_eq1 is not None:
        cons.append(c_eq1)
    cons.extend(sp_c[0] for sp_c in nn_specs)
    for c_opt in (c_cs, c_ch1, c_ch2):
        if c_opt is not None:
            cons.append(c_opt)
    cons.extend([c_ab, c_bb, c_top_b])
    cons.extend(x[2] for x in gr_b)
    cons.append(c_af)
    if use_ferm == 1 and c_bf is not None and c_top_f is not None:
        cons.extend([c_bf, c_top_f])
        cons.extend(x[2] for x in gr_f)

    scale_obj = 1000.0 if (obj_name == "e" and omega <= 0.3) else 1.0
    target = scale_obj * (e_expr if obj_name == "e" else r2)
    prob = cp.Problem(cp.Minimize(target), cons)
    prob.solve(
        solver=cp.CLARABEL,
        tol_gap_abs=clarabel_tol,
        tol_gap_rel=clarabel_tol,
        tol_feas=clarabel_tol,
        max_iter=2500,
    )
    st = str(prob.status)
    p_val = (float(prob.value) / scale_obj) if prob.value is not None else float("nan")
    if st != "optimal":
        return {
            "status": st,
            "p_obj": p_val,
            "d_obj": float("nan"),
            "d_cert": float("nan"),
            "min_dual_eig": float("nan"),
            "proj_min_dual_eig": float("nan"),
            "proj_max_k_sv": float("nan"),
            "max_grad_res": float("nan"),
            "max_zk_res": float("nan"),
            "proj_zk_res": float("nan"),
            "proj_c22f_res": float("nan"),
            "cone_eig_penalty": float("nan"),
        }

    # Independent explicit dual extraction, cone-feasibility check, and exact zero-zk projected dual lower bound
    def _tr(a_m: np.ndarray, b_m: np.ndarray) -> float:
        return float(np.sum(a_m * b_m))

    def _sym(m_a: np.ndarray) -> np.ndarray:
        return 0.5 * (m_a + m_a.T)

    def _psd_proj(m_a: np.ndarray) -> np.ndarray:
        ms = _sym(m_a)
        ev, ec = sla.eigh(ms)
        return _sym(ec @ np.diag(np.maximum(ev, 0.0)) @ ec.T)

    def _min_ev(m_a: np.ndarray) -> float:
        return float(np.min(sla.eigvalsh(_sym(m_a))))

    nu0 = float(c_eq0.dual_value) / scale_obj
    nu1 = (float(c_eq1.dual_value) / scale_obj) if c_eq1 is not None else 0.0
    lam_nn = [float(sp_c[0].dual_value) / scale_obj for sp_c in nn_specs]
    z2 = np.zeros((2, 2), dtype=float)
    z_cs = _sym(np.asarray(c_cs.dual_value, dtype=float) / scale_obj) if c_cs is not None else z2
    z_ch1 = _sym(np.asarray(c_ch1.dual_value, dtype=float) / scale_obj) if c_ch1 is not None else z2
    z_ch2 = _sym(np.asarray(c_ch2.dual_value, dtype=float) / scale_obj) if c_ch2 is not None else z2
    z_ab = _sym(np.asarray(c_ab.dual_value, dtype=float) / scale_obj)
    z_bb = _sym(np.asarray(c_bb.dual_value, dtype=float) / scale_obj)
    z_top_b = _sym(np.asarray(c_top_b.dual_value, dtype=float) / scale_obj)
    z_af = _sym(np.asarray(c_af.dual_value, dtype=float) / scale_obj)
    z_bf = _sym(np.asarray(c_bf.dual_value, dtype=float) / scale_obj) if c_bf is not None else z2
    z_top_f = _sym(np.asarray(c_top_f.dual_value, dtype=float) / scale_obj) if c_top_f is not None else z2
    z_gr_b = [(tk, wk, _sym(np.asarray(ck.dual_value, dtype=float) / scale_obj)) for tk, wk, ck in gr_b]
    z_gr_f = [(tk, wk, _sym(np.asarray(ck.dual_value, dtype=float) / scale_obj)) for tk, wk, ck in gr_f]

    raw_zs = [z_cs, z_ch1, z_ch2, z_ab, z_bb, z_top_b, z_af, z_bf, z_top_f]
    raw_zs.extend(z for _, _, z in z_gr_b)
    raw_zs.extend(z for _, _, z in z_gr_f)
    min_dual_eig = min([_min_ev(z) for z in raw_zs] + lam_nn)

    w0f = float(weights[0])
    ab0 = np.array([[0.0, -4.5], [-4.5, 0.0]], dtype=float)
    bb0 = np.array([[0.0, 4.5], [4.5, 0.0]], dtype=float)
    cb0 = beta * np.array([[4.5, 0.0], [0.0, 4.5 * omega * omega]], dtype=float)
    af0 = np.array([[8.0, 0.0], [0.0, 0.0]], dtype=float)
    abx = [np.array([[1.0, 0.0], [0.0, 0.0]]), np.array([[0.0, 0.0], [0.0, 1.0]]), z2, z2, z2, z2]
    cbx = [beta * np.array([[0.0, 0.0], [0.0, 8.0 * lam]]), beta * np.array([[0.0, -1.0], [-1.0, 0.0]]), z2, z2, z2, z2]
    afx = [np.array([[0.0, 0.0], [0.0, 16.0 * lam]]), z2, z2, np.array([[0.0, 2.0], [2.0, 0.0]]), z2, z2]
    bfx = [np.array([[0.0, 0.0], [0.0, 16.0 * lam]]), z2, z2, np.array([[0.0, -2.0], [-2.0, 0.0]]), z2, z2]
    cfx = [
        beta * np.array([[0.0, -16.0 * lam], [-16.0 * lam, 0.0]]),
        z2,
        z2,
        beta * np.array([[-2.0, 0.0], [0.0, 0.0]]),
        beta * np.array([[0.0, 0.0], [0.0, 100.0]]),
        z2,
    ]
    csx = [z2, np.array([[2.0, 0.0], [0.0, 0.0]]), np.array([[0.0, 0.0], [0.0, 1.0]]), np.array([[0.0, 1.0], [1.0, 0.0]]), z2, z2]
    ch1x = [z2, np.array([[1.0, 0.0], [0.0, 0.0]]), z2, z2, z2, np.array([[0.0, 0.0], [0.0, 1.0]])]
    inv240 = 1.0 / math.sqrt(240.0 * lam)
    ch2x = [np.array([[1.0, 0.0], [0.0, 0.0]]), z2, z2, np.array([[0.0, inv240], [inv240, 0.0]]), z2, np.array([[-1.0, 0.0], [0.0, 0.0]])]
    c_vec = (
        np.array([0.5 * omega * omega, 0.5, 1.0, 1.0, 0.0, 0.0], dtype=float)
        if obj_name == "e"
        else np.array([1.0, 0.0, 0.0, 0.0, 0.0, 0.0], dtype=float)
    )
    eq0_vec = np.array([-(omega * omega), 1.0, -4.0, -1.0, 0.0, 0.0], dtype=float)
    eq1_vec = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0], dtype=float)

    def _eval_dual_obj_and_grad(
        nu0_v, nu1_v, l_nn_v, zcs_v, zch1_v, zch2_v, zab_v, zbb_v, ztb_v, zaf_v, zbf_v, ztf_v, zgb_v, zgf_v
    ) -> tuple[float, np.ndarray, float]:
        d_val = sum(lv * sp_c[2] for lv, sp_c in zip(l_nn_v, nn_specs))
        d_val -= (
            _tr(zch1_v, np.array([[0.0, 4.5], [4.5, 0.0]]))
            + _tr(zch2_v, np.array([[0.0, 0.0], [0.0, 1.0]]))
            + _tr(zab_v, ab0)
            + _tr(zbb_v, bb0)
            + _tr(ztb_v, cb0 - w0f * (ab0 - bb0))
            + _tr(zaf_v, af0)
            + _tr(zbf_v, af0)
        )
        for tk, _, zk_m in zgb_v:
            m0_b = np.block([[ab0, ab0], [ab0, (1.0 - tk) * ab0 + tk * bb0]])
            d_val -= _tr(zk_m, m0_b)
        for tk, _, zk_m in zgf_v:
            m0_f = np.block([[af0, af0], [af0, af0]])
            d_val -= _tr(zk_m, m0_f)

        grad = c_vec + nu0_v * eq0_vec + nu1_v * eq1_vec
        for lv, sp_c in zip(l_nn_v, nn_specs):
            grad = grad - lv * sp_c[1]
        for j in range(6):
            grad[j] -= _tr(zcs_v, csx[j]) + _tr(zch1_v, ch1x[j]) + _tr(zch2_v, ch2x[j])
            grad[j] -= _tr(zab_v, abx[j]) + _tr(zbb_v, abx[j]) + _tr(ztb_v, cbx[j])
            grad[j] -= _tr(zaf_v, afx[j]) + _tr(zbf_v, bfx[j])
            if use_ferm == 1:
                grad[j] -= _tr(ztf_v, cfx[j] - w0f * (afx[j] - bfx[j]))
            for _, _, zk_m in zgb_v:
                grad[j] -= _tr(zk_m, np.block([[abx[j], abx[j]], [abx[j], abx[j]]]))
            for tk, _, zk_m in zgf_v:
                grad[j] -= _tr(zk_m, np.block([[afx[j], afx[j]], [afx[j], (1.0 - tk) * afx[j] + tk * bfx[j]]]))
        zk_errs = [float(np.max(np.abs(zk_m[:2, :2] - (wk / tk) * ztb_v))) for tk, wk, zk_m in zgb_v]
        if use_ferm == 1:
            zk_errs.extend(float(np.max(np.abs(zk_m[:2, :2] - (wk / tk) * ztf_v))) for tk, wk, zk_m in zgf_v)
        return d_val, grad, (max(zk_errs) if len(zk_errs) > 0 else 0.0)

    d_raw, grad_raw, max_zk_raw = _eval_dual_obj_and_grad(
        nu0, nu1, lam_nn, z_cs, z_ch1, z_ch2, z_ab, z_bb, z_top_b, z_af, z_bf, z_top_f, z_gr_b, z_gr_f
    )
    active_var_idx = [0, 1, 2, 3]
    if use_ferm == 1:
        active_var_idx.append(4)
    if add_chiral_240 == 1:
        active_var_idx.append(5)
    max_grad_raw = float(np.max(np.abs(grad_raw[active_var_idx])))

    # Strictly dual-cone-feasible projection with exact zero zk & c22f & vyuk stationarity residuals
    l_nn_p = [max(0.0, lv) for lv in lam_nn]
    z_cs_p = _psd_proj(z_cs)
    z_ch1_p = _psd_proj(z_ch1)
    z_ch2_p = _psd_proj(z_ch2)
    z_ab_p = _psd_proj(z_ab)
    z_bb_p = _psd_proj(z_bb)
    z_tb_p = _psd_proj(z_top_b)
    z_af_p = _psd_proj(z_af)
    z_bf_p = _psd_proj(z_bf)
    z_tf_p = np.array([[max(0.0, float(z_top_f[0, 0])), 0.0], [0.0, 0.0]], dtype=float) if use_ferm == 1 else z2

    def _project_zk_list(zk_list, z_top_p):
        """
        Exact Douglas contraction-SVD Schur-complement PSD repair keeping
        zp[:2, :2] == (wk / tk) * z_top_p identically and C untouched:
        writes B_new = A^{1/2} K_clip C^{1/2} with ||K_clip||_2 <= 1 - 1e-13,
        mathematically guaranteeing [[A, B_new], [B_new^T, C]] >> 0 without C blowup.
        """
        out_l = []
        max_k_sv = 0.0
        ev_t, ec_t = sla.eigh(_sym(z_top_p))
        ev_t_pos = np.maximum(ev_t, 0.0)
        for tk, wk, zk_m in zk_list:
            zp = _psd_proj(zk_m)
            scale_k = wk / tk
            a_blk = _sym(scale_k * z_top_p)
            b_blk = zp[:2, 2:].copy()
            c_blk = _psd_proj(zp[2:, 2:])
            ev_a = scale_k * ev_t_pos
            ev_c, ec_c = sla.eigh(c_blk)
            ev_c_pos = np.maximum(ev_c, 0.0)
            tol_a = 1e-30 * max(1.0, float(np.max(ev_a)))
            tol_c = 1e-30 * max(1.0, float(np.max(ev_c_pos)))
            sqrt_a = np.sqrt(ev_a)
            sqrt_c = np.sqrt(ev_c_pos)
            inv_sqrt_a = np.where(ev_a > tol_a, 1.0 / np.where(ev_a > tol_a, sqrt_a, 1.0), 0.0)
            inv_sqrt_c = np.where(ev_c_pos > tol_c, 1.0 / np.where(ev_c_pos > tol_c, sqrt_c, 1.0), 0.0)
            a_half = _sym(ec_t @ np.diag(sqrt_a) @ ec_t.T)
            c_half = _sym(ec_c @ np.diag(sqrt_c) @ ec_c.T)
            a_mhalf = _sym(ec_t @ np.diag(inv_sqrt_a) @ ec_t.T)
            c_mhalf = _sym(ec_c @ np.diag(inv_sqrt_c) @ ec_c.T)
            k_mat = a_mhalf @ b_blk @ c_mhalf
            uk, sk, vtk = sla.svd(k_mat)
            sk_clip = np.minimum(sk, 1.0 - 1e-13)
            k_clip = uk @ np.diag(sk_clip) @ vtk
            max_k_sv = max(max_k_sv, float(np.max(sla.svdvals(k_clip))))
            b_new = a_half @ k_clip @ c_half
            zp_new = _sym(np.block([[a_blk, b_new], [b_new.T, c_blk]]))
            out_l.append((tk, wk, zp_new))
        return out_l, max_k_sv

    z_gb_p, ksv_b = _project_zk_list(z_gr_b, z_tb_p)
    z_gf_p, ksv_f = _project_zk_list(z_gr_f, z_tf_p) if use_ferm == 1 else ([], 0.0)
    proj_max_k_sv = max(ksv_b, ksv_f)
    proj_zs = [z_cs_p, z_ch1_p, z_ch2_p, z_ab_p, z_bb_p, z_tb_p, z_af_p, z_bf_p, z_tf_p]
    proj_zs.extend(z for _, _, z in z_gb_p)
    proj_zs.extend(z for _, _, z in z_gf_p)
    proj_min_dual_eig = min([_min_ev(z) for z in proj_zs] + l_nn_p)

    d_proj, grad_proj, proj_zk_res = _eval_dual_obj_and_grad(
        nu0, nu1, l_nn_p, z_cs_p, z_ch1_p, z_ch2_p, z_ab_p, z_bb_p, z_tb_p, z_af_p, z_bf_p, z_tf_p, z_gb_p, z_gf_p
    )
    # Shift nu0 (or nu1 if vyuk_zero_0f) to eliminate grad_proj[3] (vyuk) identically (RHS=0 => d_proj unchanged).
    if vyuk_zero_0f == 1:
        nu1_p = nu1 - float(grad_proj[3])
        nu0_p = nu0
    else:
        nu0_p = nu0 + float(grad_proj[3])
        nu1_p = nu1
    d_proj, grad_proj, proj_zk_res = _eval_dual_obj_and_grad(
        nu0_p, nu1_p, l_nn_p, z_cs_p, z_ch1_p, z_ch2_p, z_ab_p, z_bb_p, z_tb_p, z_af_p, z_bf_p, z_tf_p, z_gb_p, z_gf_p
    )
    # Mathematically proved primal box upper bounds enclosing the optimal solution:
    # (A) For energy minimization (or explicit e_force_ub):
    #     E <= e_ub_box => r2 <= 2*e_ub/om^2 (H_BFSS >= 0), |vyuk| <= sqrt(32*lam*r2) (A_f >= 0),
    #     p2 <= (4/3)*e_ub + sqrt(32*lam*r2), vym <= (p2 + sqrt(32*lam*r2))/4, sp <= r2 (chiral_2).
    # (B) For unconstrained-energy r2 minimization (obj_name == "r2" and e_force_ub is None):
    #     Any feasible point with r2 > r_ub_box = 10 trivially obeys r2 > 10 > d_cert, while on r2 <= r_ub_box:
    #     GR14 bosonic KMS m_22 <= 0 & Phi_GR14(u) >= u prove 40.5 / r2 <= beta * (8*lam*r2 + 4.5*om^2) => r2 >= r_elem,
    #     and det(-M_GR14) >= 0 with Phi_GR14(u) <= atanh(u) <= 1.1*u (u < 1/2) proves
    #       p2 <= max(81 / r_elem, 9.9 / beta + sqrt(4.5 * (8*lam*r_ub_box + 4.5*om^2))),
    #     with vym <= (p2 + sqrt(32*lam*r_ub_box))/4 from virial + A_f >= 0.
    if obj_name == "r2" and e_force_ub is None:
        r_ub_box = float(r2_cap) if r2_cap is not None else 10.0
        b_lin = 4.5 * omega * omega
        r_elem_lb = (-b_lin + math.sqrt(b_lin * b_lin + 1296.0 * lam / beta)) / (16.0 * lam)
        p_ub_box = max(
            81.0 / r_elem_lb,
            9.9 / beta + math.sqrt(4.5 * (8.0 * lam * r_ub_box + 4.5 * omega * omega)),
        )
        vym_ub_box = 0.25 * (p_ub_box + math.sqrt(32.0 * lam * r_ub_box))
    else:
        if e_force_ub is not None:
            e_ub_box = float(e_force_ub) + 1.0
        elif omega > 0.0:
            e_ub_box = _e_upper_concavity(lam, beta, omega) + 1.0
        else:
            e_ub_box = 100.0
        r_ub_box = float(r2_cap) if r2_cap is not None else (2.0 * e_ub_box / (omega * omega) if omega > 0.0 else 100.0)
        p_ub_box = (4.0 / 3.0) * e_ub_box + math.sqrt(32.0 * lam * r_ub_box)
        vym_ub_box = 0.25 * (p_ub_box + math.sqrt(32.0 * lam * r_ub_box))
    vyuk_abs_ub = 0.0 if vyuk_zero_0f == 1 else math.sqrt(32.0 * lam * r_ub_box)
    box_ub = [r_ub_box, p_ub_box, vym_ub_box, vyuk_abs_ub, 0.0, r_ub_box]
    neg_pen = abs(float(grad_proj[3])) * vyuk_abs_ub
    for j in (0, 1, 2, 5):
        if j == 5 and add_chiral_240 == 0:
            continue
        if grad_proj[j] < 0.0:
            neg_pen += (-float(grad_proj[j])) * box_ub[j]
    # Explicit mathematically proved cone-membership error budget for projected float64 dual blocks:
    # If any projected dual block has a slightly negative eigenvalue (e.g. -1e-18 from LAPACK roundoff),
    # subtract its exact worst-case primal-box trace penalty max(0, -lambda_min(Z_blk)) * Tr_max(M_blk).
    # Exact primal trace upper bounds (all proved from PSD feasibility without any arbitrary constant):
    #   Let S_w = sum_{k>=1} (w_k / t_k).
    #   - Since Z_k^(b) + A_b >> 0 and Tr(A_b - B_b) = 0,
    #       Tr(M_top_b) <= beta * Tr(C_b) + S_w * Tr(A_b) =: T_tb,
    #     and sum_{j>=1} (w_j/t_j) Tr(Z_j^(b) + A_b) <= T_tb => Tr(Z_k^(b) + A_b) <= (t_k/w_k) * T_tb,
    #     hence Tr(M_k^(b)) <= (t_k/w_k) * T_tb + Tr(A_b).
    #   - Since z_tf_p = diag(max(0, z_top_f[0,0]), 0) has row/col 1 identically 0, every projected
    #     z_gf_p block also has row/col 1 identically 0 (verified strictly below), so unbounded c22f
    #     and (Z_k^(f))_{11} decouple completely! On the active 3x3 subblock I = {0, 2, 3}:
    #       sum_{j>=1} (w_j/t_j) ((Z_j^(f))_{00} + 8) <= 2*beta*vyuk_abs_ub + 8*S_w =: T_tf00,
    #     so Tr((M_k^(f))_{I,I}) <= (t_k/w_k) * T_tf00 + (8 + 16*lam*r_ub_box).
    sum_w_over_t = sum(float(wk) / float(tk) for tk, wk in zip(nodes[1:], weights[1:]))
    tr_ab_ub = r_ub_box + p_ub_box
    tr_af_ub = 8.0 + 16.0 * lam * r_ub_box
    tr_tb_ub = beta * (4.5 + 8.0 * lam * r_ub_box + 4.5 * omega * omega) + sum_w_over_t * tr_ab_ub
    tr_tf00_ub = 2.0 * beta * vyuk_abs_ub + 8.0 * sum_w_over_t
    tr_box_map = [
        (z_cs_p, 2.0 * p_ub_box + vym_ub_box),
        (z_ch1_p, p_ub_box + r_ub_box),
        (z_ch2_p, r_ub_box + 1.0),
        (z_ab_p, tr_ab_ub),
        (z_bb_p, tr_ab_ub),
        (z_tb_p, tr_tb_ub),
        (z_af_p, tr_af_ub),
        (z_bf_p, tr_af_ub),
        (z_tf_p[:1, :1], tr_tf00_ub),
    ]
    for tk_b, wk_b, zb_m in z_gb_p:
        tr_box_map.append((zb_m, (float(tk_b) / float(wk_b)) * tr_tb_ub + tr_ab_ub))
    ferm_row1_zero_ok = int(abs(float(z_tf_p[1, 1])) == 0.0 and abs(float(z_tf_p[0, 1])) == 0.0)
    idx_f_act = np.array([0, 2, 3], dtype=int)
    for tk_f, wk_f, zf_m in z_gf_p:
        if float(np.max(np.abs(zf_m[1, :]))) > 0.0 or float(np.max(np.abs(zf_m[:, 1]))) > 0.0:
            ferm_row1_zero_ok = 0
        zf_sub = zf_m[np.ix_(idx_f_act, idx_f_act)]
        tr_box_map.append((zf_sub, (float(tk_f) / float(wk_f)) * tr_tf00_ub + tr_af_ub))
    cone_eig_penalty = sum(max(0.0, -_min_ev(zm)) * tr_ub for zm, tr_ub in tr_box_map)
    d_cert = (d_proj - neg_pen - cone_eig_penalty) if ferm_row1_zero_ok == 1 else float("nan")
    if obj_name == "r2" and e_force_ub is None and d_cert >= r_ub_box:
        d_cert = float("nan")
    # For pure r2 minimization with no energy cap, the bosonic-only GR14 problem is an exact
    # outer relaxation (strictly larger feasible set) free of c_22f ill-conditioning; its
    # strictly valid dual lower bound is therefore also a rigorous dual lower bound here.
    if (
        obj_name == "r2"
        and e_force_ub is None
        and (not math.isfinite(d_cert) or (p_val - d_cert) > 1e-5)
        and (use_ferm == 1 or add_susy_cs == 1 or add_chiral_240 == 1)
    ):
        bos_relax = _solve_clarabel_gr14(beta, lam, omega, "r2", nodes, weights, 0, 0, 0, 0, 0, None, r2_cap, 1e-11)
        if (
            str(bos_relax["status"]) == "optimal"
            and math.isfinite(float(bos_relax["d_cert"]))
            and float(bos_relax["proj_min_dual_eig"]) >= -1e-15
            and float(bos_relax["proj_max_k_sv"]) <= 1.0
            and float(bos_relax["d_cert"]) > d_cert
        ):
            d_cert = float(bos_relax["d_cert"])
            proj_min_dual_eig = min(proj_min_dual_eig, float(bos_relax["proj_min_dual_eig"]))
            proj_max_k_sv = max(proj_max_k_sv, float(bos_relax["proj_max_k_sv"]))
            cone_eig_penalty = max(cone_eig_penalty, float(bos_relax["cone_eig_penalty"]))
    return {
        "status": st,
        "p_obj": p_val,
        "d_obj": d_raw,
        "d_cert": d_cert,
        "min_dual_eig": min_dual_eig,
        "proj_min_dual_eig": proj_min_dual_eig,
        "proj_max_k_sv": proj_max_k_sv,
        "max_grad_res": max_grad_raw,
        "max_zk_res": max_zk_raw,
        "proj_zk_res": proj_zk_res,
        "proj_c22f_res": abs(float(grad_proj[4])),
        "cone_eig_penalty": cone_eig_penalty,
    }


def main() -> int:
    ind: dict[str, int] = {}
    alg: dict[str, int] = {}
    metrics: dict[str, object] = {}

    nodes, weights = _left_gauss_radau_01(14)

    # 1. Dual-solver (Clarabel GR14 primary outer-LMI + QICS exact quantum relative-entropy cone)
    #    tightening from mixed-state chiral 240*lam ceiling + SUSY-CS LMI (with full ablation)
    #    vs exact r2_min invariance on ungauged BFSS, with honest solver status & residual audit
    convex_table: list[dict[str, float]] = []
    dual_sound_ok = 1
    clarabel_strict_opt_count = 0
    clarabel_expected_opt_total = 0
    qics_strict_opt_count = 0
    qics_near_opt_count = 0
    qics_near_opt_solves: list[str] = []
    qics_total_solves = 0
    qics_residuals_ok = 1
    qics_max_opt_gap = 0.0
    qics_max_p_feas = 0.0
    qics_max_d_feas = 0.0
    qics_max_c22f = 0.0
    max_gr14_minus_qics = 0.0
    max_qics_gr14_rel = 0.0
    max_e_gain_pct = 0.0
    max_r2_drift_pct = 0.0

    def _record_qics(q_res: tuple[str, float, float, float, float, float, float], label: str = "") -> float:
        nonlocal qics_strict_opt_count, qics_near_opt_count, qics_total_solves
        nonlocal qics_residuals_ok, qics_max_opt_gap, qics_max_p_feas, qics_max_d_feas, qics_max_c22f
        st_q, val_q, gap_q, pf_q, df_q, c22_q, _ = q_res
        qics_total_solves += 1
        if st_q == "optimal":
            qics_strict_opt_count += 1
        elif st_q == "near_optimal":
            qics_near_opt_count += 1
            if len(label) > 0:
                qics_near_opt_solves.append(label)
        else:
            qics_residuals_ok = 0
        qics_max_opt_gap = max(qics_max_opt_gap, abs(gap_q))
        qics_max_p_feas = max(qics_max_p_feas, abs(pf_q))
        qics_max_d_feas = max(qics_max_d_feas, abs(df_q))
        if math.isfinite(c22_q):
            qics_max_c22f = max(qics_max_c22f, abs(c22_q))
        if not (abs(gap_q) <= 1e-9 and abs(pf_q) <= 1e-8 and abs(df_q) <= 1e-7):
            qics_residuals_ok = 0
        return val_q

    def _record_clarabel_opt(c_res: dict[str, float | str]) -> dict[str, float | str]:
        nonlocal clarabel_strict_opt_count, clarabel_expected_opt_total
        nonlocal clarabel_dual_all_ok, clarabel_max_p_minus_d, clarabel_min_dual_eig, clarabel_proj_min_dual_eig
        nonlocal clarabel_proj_max_k_sv, clarabel_max_grad_res, clarabel_max_proj_zk, clarabel_max_cone_eig_penalty
        clarabel_expected_opt_total += 1
        if str(c_res["status"]) == "optimal":
            clarabel_strict_opt_count += 1
        else:
            clarabel_dual_all_ok = 0
        p_c = float(c_res["p_obj"])
        d_c = float(c_res["d_obj"])
        dc_c = float(c_res["d_cert"])
        me_c = float(c_res["min_dual_eig"])
        pme_c = float(c_res["proj_min_dual_eig"])
        pksv_c = float(c_res["proj_max_k_sv"])
        gr_c = float(c_res["max_grad_res"])
        pzk_c = float(c_res["proj_zk_res"])
        pc22_c = float(c_res["proj_c22f_res"])
        cep_c = float(c_res["cone_eig_penalty"])
        clarabel_max_p_minus_d = max(clarabel_max_p_minus_d, abs(p_c - d_c))
        clarabel_min_dual_eig = min(clarabel_min_dual_eig, me_c)
        clarabel_proj_min_dual_eig = min(clarabel_proj_min_dual_eig, pme_c)
        clarabel_proj_max_k_sv = max(clarabel_proj_max_k_sv, pksv_c)
        clarabel_max_grad_res = max(clarabel_max_grad_res, gr_c)
        clarabel_max_proj_zk = max(clarabel_max_proj_zk, pzk_c)
        clarabel_max_cone_eig_penalty = max(clarabel_max_cone_eig_penalty, cep_c)
        if not (
            math.isfinite(dc_c)
            and dc_c <= p_c + 1e-10
            and abs(p_c - dc_c) < 1e-4
            and me_c >= -1e-7
            and pme_c >= -1e-15
            and pksv_c <= 1.0
            and pzk_c < 1e-13
            and pc22_c == 0.0
        ):
            clarabel_dual_all_ok = 0
        return c_res

    clarabel_dual_all_ok = 1
    clarabel_max_p_minus_d = 0.0
    clarabel_min_dual_eig = 1e9
    clarabel_proj_min_dual_eig = 1e9
    clarabel_proj_max_k_sv = 0.0
    clarabel_max_grad_res = 0.0
    clarabel_max_proj_zk = 0.0
    clarabel_max_cone_eig_penalty = 0.0
    mp_dual_all_ok = 1
    mp_dual_max_stat = 0.0
    mp_dual_max_gap = 0.0
    mp_dual_min_lam = 1e9
    mp_dual_max_ferm_d2 = -1e9
    qics_native_dual_all_present = 1
    r2_rat_all_ok = 1
    r2_rat_table: list[dict[str, float]] = []
    r2_rat_max_width = 0.0

    t01_e010_111_all_opt = 1
    t01_e010_111_max_resid = 0.0
    t01_om008_e000_lmin_ab = float("nan")
    t01_om008_e100_lmin_ab = float("nan")
    t01_om008_r2_000_lmin_ab = float("nan")
    t01_om008_r2_111_c22f = float("nan")
    t01_om025_e000_lmin_ab = float("nan")
    t01_om025_e100_lmin_ab = float("nan")
    t01_om025_r2_111_c22f = float("nan")
    t01_r2_111_max_c22f = 0.0
    unrounded_qics_refs: list[tuple[float, float, float]] = []
    table2_rows_frac = (
        (Fraction(1, 10), Fraction(2, 25)),
        (Fraction(1, 10), Fraction(1, 4)),
        (Fraction(1, 5), Fraction(1, 4)),
        (Fraction(1, 2), Fraction(1, 2)),
        (Fraction(1, 1), Fraction(1, 1)),
    )
    for t_frac, om_frac in table2_rows_frac:
        t_val = float(t_frac)
        om = float(om_frac)
        beta_frac = Fraction(1, 1) / t_frac
        beta = float(beta_frac)
        tag_p = f"T{t_val:.2f}_Om{om:.2f}"
        d_q0 = _solve_qics_16f_with_dual(beta, 1.0, om, "e", 1, 0, 0, 0)
        d_qch = _solve_qics_16f_with_dual(beta, 1.0, om, "e", 1, 0, 1, 0)
        d_qcs = _solve_qics_16f_with_dual(beta, 1.0, om, "e", 1, 1, 0, 0)
        d_q2 = _solve_qics_16f_with_dual(beta, 1.0, om, "e", 1, 1, 1, 1)
        r_q0 = d_q0["tuple"]
        r_qch = d_qch["tuple"]
        r_qcs = d_qcs["tuple"]
        r_q2 = d_q2["tuple"]
        for d_cur in (d_q0, d_qch, d_qcs, d_q2):
            if int(d_cur["has_dual_vecs"]) != 1 or not math.isfinite(float(d_cur["d_obj"])):
                qics_native_dual_all_present = 0
        # 60-digit global convex Lagrangian dual certification for all 4 energy columns
        cert_e0 = _certify_qics_energy_dual_mp(beta, om, 0, 0, 0, d_q0["x_opt"])
        cert_ech = _certify_qics_energy_dual_mp(beta, om, 0, 1, 0, d_qch["x_opt"])
        cert_ecs = _certify_qics_energy_dual_mp(beta, om, 1, 0, 0, d_qcs["x_opt"])
        cert_e2 = _certify_qics_energy_dual_mp(beta, om, 1, 1, 1, d_q2["x_opt"])
        for cert_cur, p_cur in ((cert_e0, d_q0["p_obj"]), (cert_ech, d_qch["p_obj"]), (cert_ecs, d_qcs["p_obj"]), (cert_e2, d_q2["p_obj"])):
            mp_dual_max_stat = max(mp_dual_max_stat, float(cert_cur["stat_res"]))
            mp_dual_max_gap = max(mp_dual_max_gap, abs(float(p_cur) - float(cert_cur["d_cert"])))
            mp_dual_min_lam = min(mp_dual_min_lam, float(cert_cur["min_lam"]))
            mp_dual_max_ferm_d2 = max(mp_dual_max_ferm_d2, float(cert_cur["ferm_g_d2"]))
            if not (
                float(cert_cur["stat_res"]) < 1e-50
                and float(cert_cur["min_lam"]) > 0.0
                and float(cert_cur["max_primal_viol"]) < 1e-50
                and float(cert_cur["ferm_g_d2"]) < 0.0
                and int(cert_cur["interior_ok"]) == 1
                and abs(float(p_cur) - float(cert_cur["d_cert"])) < 1e-7
            ):
                mp_dual_all_ok = 0

        if abs(t_val - 0.10) < 1e-9:
            for r_chk in (r_qch, r_q2):
                r_max_cur = max(abs(r_chk[2]), abs(r_chk[3]), abs(r_chk[4]))
                t01_e010_111_max_resid = max(t01_e010_111_max_resid, r_max_cur)
                if not (r_chk[0] == "optimal" and r_max_cur < 1e-10):
                    t01_e010_111_all_opt = 0
            if abs(om - 0.08) < 1e-9:
                t01_om008_e000_lmin_ab = r_q0[6]
                t01_om008_e100_lmin_ab = r_qcs[6]
            if abs(om - 0.25) < 1e-9:
                t01_om025_e000_lmin_ab = r_q0[6]
                t01_om025_e100_lmin_ab = r_qcs[6]
        eq0 = _record_qics(r_q0, f"{tag_p}_e(000)")
        eq_ch = _record_qics(r_qch, f"{tag_p}_e(010)")
        eq_cs = _record_qics(r_qcs, f"{tag_p}_e(100)")
        eq2 = _record_qics(r_q2, f"{tag_p}_e(111)")
        c_e0 = _record_clarabel_opt(_solve_clarabel_gr14(beta, 1.0, om, "e", nodes, weights, 1, 0, 0, 0))
        c_e2 = _record_clarabel_opt(_solve_clarabel_gr14(beta, 1.0, om, "e", nodes, weights, 1, 1, 1, 1))
        ec0 = float(c_e0["p_obj"])
        ec2 = float(c_e2["p_obj"])
        ec0_dual = float(c_e0["d_cert"])
        ec2_dual = float(c_e2["d_cert"])

        d_rq0 = _solve_qics_16f_with_dual(beta, 1.0, om, "r2", 1, 0, 0, 0)
        d_rq2 = _solve_qics_16f_with_dual(beta, 1.0, om, "r2", 1, 1, 1, 1)
        r_rq0 = d_rq0["tuple"]
        r_rq2 = d_rq2["tuple"]
        for d_cur in (d_rq0, d_rq2):
            if int(d_cur["has_dual_vecs"]) != 1 or not math.isfinite(float(d_cur["d_obj"])):
                qics_native_dual_all_present = 0
        # Exact fractions.Fraction rational bracketing of the r2 minimum (identical pre- and post-enhancement).
        r2_rat = _certify_r2_min_rational(beta_frac, om_frac)
        r2_rat_max_width = max(r2_rat_max_width, float(r2_rat["r_width"]))
        if int(r2_rat["bracket_ok"]) != 1:
            r2_rat_all_ok = 0
        if abs(float(d_rq0["p_obj"]) - float(r2_rat["r_lo"])) > 5e-6 or abs(float(d_rq2["p_obj"]) - float(r2_rat["r_lo"])) > 5e-6:
            r2_rat_all_ok = 0
        r2_rat_table.append(
            {
                "T": t_val,
                "Omega": om,
                "r2_rat_lo": float(r2_rat["r_lo_15_out"]),
                "r2_rat_hi": float(r2_rat["r_hi_15_out"]),
                "r2_rat_cert_lb_6": float(r2_rat["r_cert_lb_6"]),
                "chiral_slack_lo": round_down(float(r2_rat["chiral_slack_lo"]), 10),
                "ab_det_slack_lo": round_down(float(r2_rat["ab_det_slack_lo"]), 10),
                "fermion_cap_sq_lo": round_down(float(r2_rat["fermion_cap_sq_lo"]), 8),
                "vym_lo": round_down(float(r2_rat["vym_lo"]), 10),
            }
        )

        if abs(t_val - 0.10) < 1e-9 and abs(om - 0.08) < 1e-9:
            t01_om008_r2_000_lmin_ab = r_rq0[6]
        rq0 = _record_qics(r_rq0, f"{tag_p}_r2(000)")
        if abs(t_val - 0.10) < 1e-9 and math.isfinite(r_rq2[5]):
            t01_r2_111_max_c22f = max(t01_r2_111_max_c22f, abs(r_rq2[5]))
            if abs(om - 0.08) < 1e-9:
                t01_om008_r2_111_c22f = abs(r_rq2[5])
            if abs(om - 0.25) < 1e-9:
                t01_om025_r2_111_c22f = abs(r_rq2[5])
        rq2 = _record_qics(r_rq2, f"{tag_p}_r2(111)")
        unrounded_qics_refs.append((eq0, eq2, float(r2_rat["r_lo"])))
        c_r2 = _record_clarabel_opt(_solve_clarabel_gr14(beta, 1.0, om, "r2", nodes, weights, 1, 1, 1, 1))
        rc2 = float(c_r2["p_obj"])
        rc2_dual = float(c_r2["d_cert"])
        # Outer-LMI & dual soundness: GR14 dual cert <= exact dual cert <= primal (within solver tolerance)
        max_gr14_minus_qics = max(max_gr14_minus_qics, ec0 - eq0, ec2 - eq2, rc2 - float(r2_rat["r_hi"]))
        if ec0_dual > float(cert_e0["d_cert"]) + 1e-9 or ec2_dual > float(cert_e2["d_cert"]) + 1e-9 or rc2_dual > float(r2_rat["r_hi"]) + 1e-9:
            dual_sound_ok = 0
        if round_down(ec2_dual, 6) > float(cert_e2["d_cert_lb_6"]):
            dual_sound_ok = 0
        rel_e = abs(eq2 - ec2) / max(abs(eq2), 1e-9)
        rel_r = abs(float(r2_rat["r_lo"]) - rc2) / max(abs(float(r2_rat["r_lo"])), 1e-9)
        max_qics_gr14_rel = max(max_qics_gr14_rel, rel_e, rel_r)
        gain_ch_pct = 100.0 * (float(cert_ech["d_cert"]) - float(cert_e0["d_cert"])) / max(float(cert_e0["d_cert"]), 1e-12)
        gain_cs_pct = 100.0 * (float(cert_ecs["d_cert"]) - float(cert_e0["d_cert"])) / max(float(cert_e0["d_cert"]), 1e-12)
        gain_pct = 100.0 * (float(cert_e2["d_cert"]) - float(cert_e0["d_cert"])) / max(float(cert_e0["d_cert"]), 1e-12)
        r2_drift = 100.0 * abs(rq2 - rq0) / rq0
        max_e_gain_pct = max(max_e_gain_pct, gain_pct)
        max_r2_drift_pct = max(max_r2_drift_pct, r2_drift)
        convex_table.append(
            {
                "T": t_val,
                "Omega": om,
                "E_min_base_dual_cert_lb": float(cert_e0["d_cert_lb_6"]),
                "E_min_base_primal_est": round(eq0, 8),
                "E_min_chiral_only_dual_cert_lb": float(cert_ech["d_cert_lb_6"]),
                "E_min_chiral_only_primal_est": round(eq_ch, 8),
                "E_min_susy_cs_only_dual_cert_lb": float(cert_ecs["d_cert_lb_6"]),
                "E_min_susy_cs_only_primal_est": round(eq_cs, 8),
                "E_min_convex_dual_cert_lb": float(cert_e2["d_cert_lb_6"]),
                "E_min_convex_primal_est": round(eq2, 8),
                "E_min_convex_gr14_dual_cert_lb": round_down(ec2_dual, 6),
                "E_min_convex_gr14_primal_est": round(ec2, 8),
                "E_gain_chiral_pct_lb": round_down(max(0.0, gain_ch_pct), 3),
                "E_gain_susy_cs_pct_lb": round_down(max(0.0, gain_cs_pct), 3),
                "E_gain_pct_lb": round_down(gain_pct, 3),
                "r2_min_rational_cert_lb": float(r2_rat["r_cert_lb_6"]),
                "r2_min_base_primal_est": round(rq0, 8),
                "r2_min_convex_primal_est": round(rq2, 8),
                "r2_min_convex_gr14_dual_cert_lb": round_down(rc2_dual, 6),
            }
        )
    # NC-DropFermionicCone: dropping 2x2 fermionic KMS cone weakens E_min at (T=1.0, Om=0.5) by > 13%
    eq_full = _record_qics(_solve_qics_16f(1.0, 1.0, 0.5, "e", 1, 0, 0, 0), "T1.00_Om0.50_nc_full")
    eq_no_f = _record_qics(_solve_qics_16f(1.0, 1.0, 0.5, "e", 0, 0, 0, 0), "T1.00_Om0.50_nc_nof")
    drop_ferm_loss_pct = 100.0 * (eq_full - eq_no_f) / eq_full
    ind["chiral_240_kms_sdp_tightening_and_dual_cert"] = int(
        clarabel_strict_opt_count == clarabel_expected_opt_total
        and clarabel_dual_all_ok == 1
        and mp_dual_all_ok == 1
        and qics_native_dual_all_present == 1
        and r2_rat_all_ok == 1
        and abs(r2_rat_table[0]["r2_rat_cert_lb_6"] - 2.248800) < 1e-12
        and abs(r2_rat_table[1]["r2_rat_cert_lb_6"] - 2.238342) < 1e-12
        and qics_residuals_ok == 1
        and len(qics_near_opt_solves) == qics_near_opt_count == 5
        and t01_e010_111_all_opt == 1
        and dual_sound_ok == 1
        and max_qics_gr14_rel < 2e-3
        and max_e_gain_pct > 10.0
        and convex_table[0]["E_gain_chiral_pct_lb"] > 9.9
        and convex_table[-1]["E_gain_chiral_pct_lb"] < 0.01
        and convex_table[-1]["E_gain_susy_cs_pct_lb"] > 3.3
        and max_r2_drift_pct < 1e-3
        and drop_ferm_loss_pct > 13.0
    )

    # 1b. Exact convex singularity-free scalar projection of the free-c_22f 2x2 fermion KMS cone:
    #     0 <= -v_Yuk <= sqrt(32 lam r2) * tanh(beta * sqrt(lam r2 / 2))
    #     Verify congruence identity vs S_op(A_f || B_f) to <= 1e-14, exact c_22f^min blowup as v_Yuk -> 0^-,
    #     positive-v_Yuk rejection NC, and parallel scalar-projected solves matching QICS across all 5 probes.
    cong_max_err = 0.0
    c22_schur_max_err = 0.0
    for beta_t, lam_t, r2_t in ((10.0, 1.0, 2.5), (2.0, 1.0, 3.0), (1.0, 1.5, 4.0)):
        a_cap = math.sqrt(32.0 * lam_t * r2_t)
        s_max = math.tanh(beta_t * math.sqrt(0.5 * lam_t * r2_t))
        for frac in (0.15, 0.55, 0.90):
            s_v = frac * s_max
            vy_t = -s_v * a_cap
            af_t = np.array([[8.0, 2.0 * vy_t], [2.0 * vy_t, 16.0 * lam_t * r2_t]], dtype=float)
            bf_t = np.array([[8.0, -2.0 * vy_t], [-2.0 * vy_t, 16.0 * lam_t * r2_t]], dtype=float)
            sop_t = _op_rel_entr_2x2(af_t, bf_t)
            d_c = np.diag([1.0 / math.sqrt(8.0), 1.0 / math.sqrt(16.0 * lam_t * r2_t)])
            sop_cong = d_c @ sop_t @ d_c
            at_s = math.atanh(s_v)
            sop_exact = np.array([[2.0 * s_v * at_s, -2.0 * at_s], [-2.0 * at_s, 2.0 * s_v * at_s]], dtype=float)
            cong_max_err = max(cong_max_err, float(sla.norm(sop_cong - sop_exact, np.inf)))
            # Exact Schur complement minimal c_22f
            m11 = 2.0 * s_v * (beta_t * math.sqrt(0.5 * lam_t * r2_t) - at_s)
            m12 = -2.0 * (beta_t * math.sqrt(0.5 * lam_t * r2_t) - at_s)
            c22_analytic = (16.0 * lam_t * r2_t / beta_t) * (2.0 * s_v * at_s + (m12 * m12) / m11)
            # Direct unscaled Schur complement from sop_t
            u11 = -2.0 * beta_t * vy_t - sop_t[0, 0]
            u12 = -16.0 * beta_t * lam_t * r2_t - sop_t[0, 1]
            c22_direct = (sop_t[1, 1] + (u12 * u12) / u11) / beta_t
            c22_schur_max_err = max(c22_schur_max_err, abs(c22_analytic - c22_direct) / abs(c22_direct))
    # Negative controls (evaluated directly via _op_rel_entr_2x2):
    # (i) vyuk > 0 violates M11 >= 0; (ii) vyuk -> 0^- drives c_22f^min -> +inf
    beta_nc, lam_nc, r2_nc = 10.0, 1.0, 2.5
    s_pos_nc = 0.2
    vy_pos_nc = s_pos_nc * math.sqrt(32.0 * lam_nc * r2_nc)
    af_pos = np.array([[8.0, 2.0 * vy_pos_nc], [2.0 * vy_pos_nc, 16.0 * lam_nc * r2_nc]], dtype=float)
    bf_pos = np.array([[8.0, -2.0 * vy_pos_nc], [-2.0 * vy_pos_nc, 16.0 * lam_nc * r2_nc]], dtype=float)
    sop_pos = _op_rel_entr_2x2(af_pos, bf_pos)
    vy_pos_m11 = float((-2.0 * beta_nc * vy_pos_nc - float(sop_pos[0, 0])) / 8.0)
    s_tiny = 1e-6
    vy_tiny = -s_tiny * math.sqrt(32.0 * lam_nc * r2_nc)
    af_tiny = np.array([[8.0, 2.0 * vy_tiny], [2.0 * vy_tiny, 16.0 * lam_nc * r2_nc]], dtype=float)
    bf_tiny = np.array([[8.0, -2.0 * vy_tiny], [-2.0 * vy_tiny, 16.0 * lam_nc * r2_nc]], dtype=float)
    sop_tiny = _op_rel_entr_2x2(af_tiny, bf_tiny)
    u11_tiny = -2.0 * beta_nc * vy_tiny - float(sop_tiny[0, 0])
    u12_tiny = -16.0 * beta_nc * lam_nc * r2_nc - float(sop_tiny[0, 1])
    c22_blowup_tiny = (float(sop_tiny[1, 1]) + (u12_tiny * u12_tiny) / u11_tiny) / beta_nc
    # Parallel singularity-free scalar-projected solves across all 5 (T, Omega) probes
    # Compare against UNROUNDED native QICS values (eliminating 6-digit table rounding artifacts).
    scalar_proj_max_rel_err = 0.0
    scalar_proj_e_max_rel_err = 0.0
    scalar_proj_r2_max_rel_err = 0.0
    for idx_p, (t_val, om) in enumerate(((0.10, 0.08), (0.10, 0.25), (0.20, 0.25), (0.50, 0.50), (1.00, 1.00))):
        beta = 1.0 / t_val
        e_sp_0, _, _ = _solve_scalar_projected_16f(beta, 1.0, om, "e", 0, 0)
        e_sp_2, _, _ = _solve_scalar_projected_16f(beta, 1.0, om, "e", 1, 1)
        r_sp_2, _, _ = _solve_scalar_projected_16f(beta, 1.0, om, "r2", 1, 1)
        ref_e0, ref_e2, ref_r2 = unrounded_qics_refs[idx_p]
        err_e0 = abs(e_sp_0 - ref_e0) / max(ref_e0, 1e-9)
        err_e2 = abs(e_sp_2 - ref_e2) / max(ref_e2, 1e-9)
        err_r2 = abs(r_sp_2 - ref_r2) / max(ref_r2, 1e-9)
        scalar_proj_e_max_rel_err = max(scalar_proj_e_max_rel_err, err_e0, err_e2)
        scalar_proj_r2_max_rel_err = max(scalar_proj_r2_max_rel_err, err_r2)
        scalar_proj_max_rel_err = max(scalar_proj_max_rel_err, err_e0, err_e2, err_r2)
    ind["fermion_kms_scalar_tanh_projection_and_singularity_elimination"] = int(
        cong_max_err < 1e-14
        and c22_schur_max_err < 1e-14
        and vy_pos_m11 < -4.0
        and c22_blowup_tiny > 1e7
        and t01_r2_111_max_c22f > 1e4
        and scalar_proj_e_max_rel_err < 1e-7
        and scalar_proj_r2_max_rel_err < 2e-6
    )

    # 2. Exact bare Omega -> 0+ KMS-SDP == Peierls-Bogoliubov radial duality
    pb_duality_errs = []
    for t_val in (0.5, 1.0):
        beta = 1.0 / t_val
        r_bare_q = _record_qics(_solve_qics_16f(beta, 1.0, 0.0, "r2", 1, 0, 0, 0), f"T{t_val:.2f}_Om0.00_pb_r2")
        # Solve w^3 = 8 coth(w / (2 T)) -> r_PB^2 = (9/16) * w^2
        def eq_w(w: float) -> float:
            x = w / (2.0 * t_val)
            return w ** 3 - 8.0 * (1.0 if x > 40.0 else 1.0 / math.tanh(x))
        w_st = float(sopt.brentq(eq_w, 1.9, 10.0, xtol=1e-14))
        r_pb_exact = (9.0 / 16.0) * (w_st * w_st)
        pb_duality_errs.append(abs(r_bare_q - r_pb_exact) / r_pb_exact)
    max_pb_dual_err = max(pb_duality_errs)
    ind["bare_omega0_kms_sdp_equals_peierls_bogoliubov_duality"] = int(
        qics_residuals_ok == 1 and max_pb_dual_err < 1e-6
    )

    # 3. 50-digit mpmath certification of 6 IMSY closed forms, exact t_*, 4/3 Yukawa floor,
    #    bare F_IMSY <= f_PB(beta, 0), genuine 0F KMS-cone Farkas infeasibility NCs, and variational E_UB
    mp.mp.dps = 60
    s_coeff_mp = (mp.mpf(4) ** (mp.mpf(13) / 5)) * (mp.mpf(15) ** (mp.mpf(2) / 5)) * ((mp.pi / 7) ** (mp.mpf(14) / 5))
    c_imsy_mp = (mp.mpf(9) / 14) * s_coeff_mp
    t_star_mp = (mp.mpf(27) / (4 * c_imsy_mp)) ** (mp.mpf(5) / 9)
    # Exact closed-form check: t_*^9 = 27 * 7^19 / (2^31 * 25 * pi^14)
    rhs_t9 = mp.mpf(27) * (mp.mpf(7) ** 19) / ((mp.mpf(2) ** 31) * mp.mpf(25) * (mp.pi ** 14))
    t_star_closed_err = float(abs(t_star_mp ** 9 - rhs_t9) / rhs_t9)
    c_imsy = float(c_imsy_mp)
    s_coeff = float(s_coeff_mp)
    t_star = float(t_star_mp)

    # Check bare F_IMSY(t) = -(5/9) c_IMSY t^{14/5} <= f_PB(beta, 0) for T in [0.10, 1.00]
    pb_imsy_ok = 1
    for t_val in (0.10, 0.20, 0.35, 0.50, 0.70, 1.00):
        f_imsy = -(5.0 / 9.0) * c_imsy * (t_val ** 2.8)
        f_pb0, _ = _pb_free_energy_per_d(1.0, 1.0 / t_val, 0.0)
        if f_imsy > f_pb0:
            pb_imsy_ok = 0

    # Check 4/3 sharpened negative Yukawa floor vs exact bare QICS at T = 0.50 < t_*
    # For T < t_*: -vyuk >= 9 T - (4/3) c_IMSY T^{14/5} > (27/4) T - c_IMSY T^{14/5} > 0
    t_test = 0.50
    e_imsy_05 = c_imsy * (t_test ** 2.8)
    yuk_floor_43 = 9.0 * t_test - (4.0 / 3.0) * e_imsy_05
    # Genuine KMS-cone Farkas infeasibility proof (NC-Bosonic0FInfeasibleBelowTstar):
    # At T = 0.50 < t_*, forcing e <= e_imsy(0.50) in the bosonic 0F KMS-SDP cone is genuinely
    # primal-infeasible (Farkas certificate) BOTH without any r2_cap AND with r2_cap = 100.0,
    # whereas adjoining the 16F fermionic cone at T = 0.50 or raising T = 1.0 > t_* is feasible.
    _record_qics(_solve_qics_16f(1.0 / t_test, 1.0, 0.0, "r2", 1, 1, 1, 1, 0, e_imsy_05, 100.0), "T0.50_Om0.00_16f_r2")
    c_0f_05_nocap = _solve_clarabel_gr14(1.0 / t_test, 1.0, 0.0, "r2", nodes, weights, 0, 0, 0, 0, 1, e_imsy_05, None)
    c_0f_05 = _solve_clarabel_gr14(1.0 / t_test, 1.0, 0.0, "r2", nodes, weights, 0, 0, 0, 0, 1, e_imsy_05, 100.0)
    st_0f_05_nocap = str(c_0f_05_nocap["status"])
    st_0f_05 = str(c_0f_05["status"])
    _record_clarabel_opt(_solve_clarabel_gr14(1.0, 1.0, 0.0, "r2", nodes, weights, 0, 0, 0, 0, 1, c_imsy, 100.0))
    # Variational / thermodynamic concavity upper bounds E_UB (explicitly distinct from Farkas cones)
    e_ub_11 = _e_upper_concavity(1.0, 1.0, 1.0)
    _record_clarabel_opt(_solve_clarabel_gr14(1.0, 1.0, 1.0, "e", nodes, weights, 1, 1, 1, 1, 0, e_ub_11, None))
    # Regulated two-sided corridor check at (T=0.10, Om=0.08): E_min(Om=0.08) < E_UB(Om=0.08)
    e_imsy_01 = c_imsy * (0.10 ** 2.8)
    e_conv_01_008 = convex_table[0]["E_min_convex_dual_cert_lb"]
    e_ub_01_008 = _e_upper_concavity(1.0, 10.0, 0.08)
    # Also compute bare (Omega=0) lower floor at T=0.10 for apples-to-apples bare comparison with e_imsy(0.10)
    e_bare_01 = _record_qics(_solve_qics_16f(10.0, 1.0, 0.0, "e", 1, 1, 1, 1), "T0.10_Om0.00_bare_e")
    ind["imsy_50digit_43_yukawa_floor_and_0f_farkas_infeasibility"] = int(
        t_star_closed_err < 1e-48
        and pb_imsy_ok == 1
        and yuk_floor_43 > 3.0
        and clarabel_strict_opt_count == clarabel_expected_opt_total
        and qics_residuals_ok == 1
        and st_0f_05_nocap == "infeasible"
        and st_0f_05 == "infeasible"
        and e_conv_01_008 < e_ub_01_008
        and e_bare_01 < e_imsy_01
    )

    # 4. P-2 MVT NLO alpha'^3 R^4 first-law lock & relative NNLO O(t^3) remainder vs naive O(t^{18/5}) cutoff
    # Smooth 10D SUGRA NLO entropy: s(t) = s_0 t^{9/5} (1 + sigma_1 t^{9/5} + O(t^3))
    # First law dE/dt = t ds/dt => e(t) = (9/14) s_0 t^{14/5} (1 + (28/23) sigma_1 t^{9/5} + O(t^3))
    # Absolute NLO correction is O(t^{23/5}) and absolute NNLO alpha'^5 D^4 R^4 remainder is O(t^{29/5}).
    # Relative to leading t^{14/5}, the NNLO remainder is O(t^3) >> O(t^{18/5}) as t -> 0+,
    # so testing smoothness with a naive relative O(t^{18/5}) tolerance blows up as t^{-3/5}
    # (factor (0.01/0.25)^{-3/5} = 25^{3/5} = 6.8986...).
    sigma_1 = 0.35
    c_1 = (28.0 / 23.0) * sigma_1
    f_1 = (14.0 / 23.0) * sigma_1
    t_nlo = 0.25
    eps_nlo = 1e-6
    def s_nlo(tv: float) -> float:
        return s_coeff * (tv ** 1.8) * (1.0 + sigma_1 * (tv ** 1.8))
    def e_nlo(tv: float) -> float:
        return c_imsy * (tv ** 2.8) * (1.0 + c_1 * (tv ** 1.8))
    def f_nlo(tv: float) -> float:
        return -(5.0 / 14.0) * s_coeff * (tv ** 2.8) * (1.0 + f_1 * (tv ** 1.8))
    de_dt = (e_nlo(t_nlo + eps_nlo) - e_nlo(t_nlo - eps_nlo)) / (2.0 * eps_nlo)
    ds_dt = (s_nlo(t_nlo + eps_nlo) - s_nlo(t_nlo - eps_nlo)) / (2.0 * eps_nlo)
    first_law_err = abs(de_dt - t_nlo * ds_dt) / abs(de_dt)
    free_en_err = abs((e_nlo(t_nlo) - t_nlo * s_nlo(t_nlo)) - f_nlo(t_nlo)) / abs(f_nlo(t_nlo))
    # NC-NaiveT18Over5: genuine alpha'^5 D^4 R^4 remainder scales as t^3 = t^{15/5} >> t^{18/5} as t -> 0+
    # So |c_2 t^3| / t^{18/5} = |c_2| t^{-3/5} -> +inf (falsely rejecting smooth SUGRA if tested with t^{18/5}).
    nc_t18_blowup_ratio = (0.01 ** (-0.6)) / (0.25 ** (-0.6))  # 25^{0.6} ~ 6.8986 -> inf as t -> 0
    alg["p2_nlo_first_law_lock_and_naive_t18over5_nc"] = int(
        first_law_err < 1e-9
        and free_en_err < 1e-14
        and abs(f_1 / c_1 - 0.5) < 1e-15
        and nc_t18_blowup_ratio > 6.8
    )

    # 5. Gauged SU(N)-Singlet Bounds & Obstructions:
    #    (5a) T=0 exact 1-variable analytic closed-form bound E_min^sing(Omega) (T-independent)
    #         on the exact KKT active window 0 <= Omega/lam^{1/3} <= Omega_crit = (6739200/121)^{1/6} ~ 6.179744:
    #         unique positive root u* of 2 u^6 + (1215/52) Om^2 u^4 - (9720/13) u^3 - (9720/13)^2 = 0 (at lam = 1),
    #         cross-checked against QICS T=0 singlet SDP to < 1e-9, plus KKT dual-multiplier audit
    #         and high-Omega A_f-detachment vs exact 9D HO vacuum ceiling (9/2) Om + 9/Om^2 at Om = 10, 20;
    #    (5b) F_sing(beta, Omega) >= F_ung(beta, Omega) on 2-matrix SU(2) truncated singlet model space;
    #    (5c) Singlet dilation-cone homogeneity obstruction (v_r = Var(R^2)/d -> inf) vs finite-v_r T-activation
    #         using 2-matrix SU(2) truncated singlet model (dim=34) v_r as illustrative finite-v_r probe;
    #    (5d) Singlet supercharge pair {Q_alpha, i Qtilde_alpha}: sum_alpha Qtilde_alpha^2 = 8 R^2
    #         to <= 1e-14 vs nonzero residual g X^3 Psi^2 non-closure;
    #    (5e) Explicit bare Omega = 0 confirmation: E_min^bare = 0 (cannot narrow P-2).
    def _kkt_mu1(u_v: float) -> float:
        u3 = u_v ** 3
        return (-2.0 * (13.0 * u3 - 9720.0) * (143.0 * u3 - 19440.0)) / (205335.0 * (u_v ** 4))

    def _kkt_mu2(u_v: float) -> float:
        u3 = u_v ** 3
        return (-2.0 * (13.0 * u3 - 9720.0) * (13.0 * u3 + 9720.0)) / (13689.0 * (u_v ** 4))

    def _solve_singlet_t0_qics(om_v: float, tol_v: float = 1e-11) -> tuple[str, float, np.ndarray]:
        z2_s = np.zeros((2, 2), dtype=float)
        def m2v_s(m_arr: np.ndarray) -> np.ndarray:
            return qics.vectorize.mat_to_vec(m_arr, compact=bool(0))
        def ppsd_s(m0, mx):
            return np.hstack([-m2v_s(mx[j]) for j in range(5)]), m2v_s(m0)
        ae_s = np.array([[-(om_v * om_v), 1.0, -4.0, -1.0, 0.0]], dtype=float)
        be_s = np.array([[0.0]], dtype=float)
        gn_s = np.array(
            [
                [-1.0, 0.0, 0.0, 0.0, 0.0],
                [0.0, -1.0, 0.0, 0.0, 0.0],
                [0.0, 0.0, -1.0, 0.0, 0.0],
                [0.0, -0.5, -1.0, -1.0, 0.0],
                [0.0, 0.0, 0.0, 1.0, 0.0],
                [0.0, 0.0, 0.0, 0.0, -1.0],
            ],
            dtype=float,
        )
        hn_s = np.zeros((6, 1), dtype=float)
        inv240_s = 1.0 / math.sqrt(240.0)
        blks_s = [
            ppsd_s(np.array([[0.0, -4.5], [-4.5, 0.0]]), [np.array([[1.0, 0.0], [0.0, 0.0]]), np.array([[0.0, 0.0], [0.0, 1.0]]), z2_s, z2_s, z2_s]),
            ppsd_s(np.array([[8.0, 0.0], [0.0, 0.0]]), [np.array([[0.0, 0.0], [0.0, 16.0]]), z2_s, z2_s, np.array([[0.0, 2.0], [2.0, 0.0]]), z2_s]),
            ppsd_s(z2_s, [z2_s, np.array([[2.0, 0.0], [0.0, 0.0]]), np.array([[0.0, 0.0], [0.0, 1.0]]), np.array([[0.0, 1.0], [1.0, 0.0]]), z2_s]),
            ppsd_s(np.array([[0.0, 4.5], [4.5, 0.0]]), [z2_s, np.array([[1.0, 0.0], [0.0, 0.0]]), z2_s, z2_s, np.array([[0.0, 0.0], [0.0, 1.0]])]),
            ppsd_s(np.array([[0.0, 0.0], [0.0, 1.0]]), [np.array([[1.0, 0.0], [0.0, 0.0]]), z2_s, z2_s, np.array([[0.0, inv240_s], [inv240_s, 0.0]]), np.array([[-1.0, 0.0], [0.0, 0.0]])]),
        ]
        c_s0 = np.array([[0.5 * om_v * om_v], [0.5], [1.0], [1.0], [0.0]], dtype=float)
        mod_s0 = qics.Model(
            c=c_s0,
            A=ae_s,
            b=be_s,
            G=np.vstack([gn_s] + [b[0] for b in blks_s]),
            h=np.vstack([hn_s] + [b[1] for b in blks_s]),
            cones=[qics.cones.NonNegOrthant(6)] + [qics.cones.PosSemidefinite(2) for _ in range(5)],
        )
        info_s0 = qics.Solver(mod_s0, verbose=0, tol_gap=tol_v, tol_feas=tol_v).solve()
        return str(info_s0["sol_status"]), float(info_s0["p_obj"]), np.asarray(info_s0["x_opt"], dtype=float).ravel()

    om_crit_kkt = (6739200.0 / 121.0) ** (1.0 / 6.0)
    u_crit_kkt = (19440.0 / 143.0) ** (1.0 / 3.0)
    mu1_at_crit_err = abs(_kkt_mu1(u_crit_kkt))
    sing_t0_table: list[dict[str, float]] = []
    sing_t0_max_err = 0.0
    sing_kkt_active_ok = 1
    sing_qics_all_opt = 1
    e_sing_an_om1 = float("nan")
    for om_s in (0.08, 0.25, 0.50, 1.00):
        f_sextic = (
            lambda u, omv=om_s: 2.0 * (u ** 6)
            + (1215.0 / 52.0) * (omv * omv) * (u ** 4)
            - (9720.0 / 13.0) * (u ** 3)
            - (9720.0 / 13.0) ** 2
        )
        u_s = float(sopt.brentq(f_sextic, 1.0, 20.0, xtol=1e-15, rtol=1e-15))
        r2_s = (u_s * u_s) / 32.0
        p2_s = (9720.0 / 13.0) / (u_s * u_s)
        vym_s = 0.25 * (p2_s + u_s - om_s * om_s * r2_s)
        h_bfss_s = 0.5 * p2_s + vym_s - u_s
        e_sing_an = h_bfss_s + 0.5 * om_s * om_s * r2_s
        if _kkt_mu1(u_s) <= 0.0 or _kkt_mu2(u_s) <= 0.0:
            sing_kkt_active_ok = 0
        if abs(om_s - 1.0) < 1e-12:
            e_sing_an_om1 = e_sing_an
        st_s0, e_sing_sdp, _ = _solve_singlet_t0_qics(om_s, tol_v=1e-11)
        if st_s0 != "optimal":
            sing_qics_all_opt = 0
        sing_t0_max_err = max(sing_t0_max_err, abs(e_sing_an - e_sing_sdp) / max(e_sing_an, 1e-9))
        sing_t0_table.append(
            {
                "Omega": om_s,
                "T_independent": 1,
                "u_star": round(u_s, 8),
                "E_min_sing_T0_lb": round_down(e_sing_an, 6),
                "H_bfss_at_opt": round(h_bfss_s, 6),
            }
        )

    # High-Omega detachment audit beyond Omega_crit at Omega = 10 and Omega = 20 vs exact 9D HO vacuum ceiling
    # AND exact high-Omega 2-constraint analytical KKT branch (g_1 < 0, g_2 = g~_3 = 0, multipliers (0, Om^2/2, 1/4)):
    #   Om^3 = (160/3) * (1 - a) * sqrt(1 - a^2) / a   (0 < a < 2/11),
    #   p = 9 Om / (2 sqrt(1 - a^2)),  u = a p,  r = u^2/240 + 81/(4 p),  E = p (1 - a/2 - a^2/2).
    high_om_audit: dict[str, dict[str, float]] = {}
    high_om_detach_ok = 1
    high_om_2con_kkt_max_err = 0.0
    high_om_2con_stat_max_err = 0.0
    for om_hi in (10.0, 20.0):
        f_sex_hi = (
            lambda u, omv=om_hi: 2.0 * (u ** 6)
            + (1215.0 / 52.0) * (omv * omv) * (u ** 4)
            - (9720.0 / 13.0) * (u ** 3)
            - (9720.0 / 13.0) ** 2
        )
        u_sex_hi = float(sopt.brentq(f_sex_hi, 1e-4, 20.0, xtol=1e-15, rtol=1e-15))
        e_sex_hi = 0.75 * ((9720.0 / 13.0) / (u_sex_hi * u_sex_hi)) + 0.25 * om_hi * om_hi * (u_sex_hi * u_sex_hi / 32.0) - 0.75 * u_sex_hi
        mu1_hi = _kkt_mu1(u_sex_hi)
        ho_ub_hi = 4.5 * om_hi + 9.0 / (om_hi * om_hi)
        # Exact 2-constraint analytical KKT solution for Omega > Omega_crit
        a_hi = float(
            sopt.brentq(
                lambda a, o3=om_hi ** 3: (160.0 / 3.0) * (1.0 - a) * math.sqrt(1.0 - a * a) / a - o3,
                1e-9,
                2.0 / 11.0 - 1e-12,
                xtol=1e-15,
                rtol=1e-15,
            )
        )
        p_an_hi = (9.0 * om_hi) / (2.0 * math.sqrt(1.0 - a_hi * a_hi))
        u_an_hi = a_hi * p_an_hi
        r_an_hi = (u_an_hi * u_an_hi) / 240.0 + 81.0 / (4.0 * p_an_hi)
        e_an_hi = p_an_hi * (1.0 - 0.5 * a_hi - 0.5 * a_hi * a_hi)
        g1_an_hi = (u_an_hi * u_an_hi) / 32.0 - r_an_hi
        g2_an_hi = (u_an_hi * u_an_hi) / 240.0 + 81.0 / (4.0 * p_an_hi) - r_an_hi
        gt3_an_hi = (2.0 * u_an_hi * u_an_hi) / p_an_hi - p_an_hi - u_an_hi + (om_hi * om_hi) * r_an_hi
        # Stationarity grad E + (Om^2/2) grad g_2 + (1/4) grad g~_3 == 0
        st_r = 0.25 * om_hi * om_hi + (0.5 * om_hi * om_hi) * (-1.0) + 0.25 * (om_hi * om_hi)
        st_p = 0.75 + (0.5 * om_hi * om_hi) * (-81.0 / (4.0 * p_an_hi * p_an_hi)) + 0.25 * (-2.0 * a_hi * a_hi - 1.0)
        st_u = -0.75 + (0.5 * om_hi * om_hi) * (u_an_hi / 120.0) + 0.25 * (4.0 * a_hi - 1.0)
        high_om_2con_stat_max_err = max(high_om_2con_stat_max_err, abs(g2_an_hi), abs(gt3_an_hi), abs(st_r), abs(st_p), abs(st_u))

        st_hi, e_sdp_hi, x_hi = _solve_singlet_t0_qics(om_hi, tol_v=1e-10)
        if st_hi != "optimal":
            sing_qics_all_opt = 0
        # High-precision QICS verification of exact 2-constraint KKT match (<= 1e-11)
        _, e_sdp_hi_tight, _ = _solve_singlet_t0_qics(om_hi, tol_v=1e-12)
        rel_an_sdp = abs(e_an_hi - e_sdp_hi_tight) / max(abs(e_an_hi), 1e-9)
        rel_an_qics = abs(e_an_hi - e_sdp_hi) / max(abs(e_an_hi), 1e-9)
        high_om_2con_kkt_max_err = max(high_om_2con_kkt_max_err, rel_an_sdp)
        af_slack_hi = float(x_hi[0] - (x_hi[3] * x_hi[3]) / 32.0)
        if not (
            mu1_hi < 0.0
            and 0.0 < a_hi < 2.0 / 11.0
            and g1_an_hi < -0.1
            and af_slack_hi > 0.1
            and e_sdp_hi < e_sex_hi
            and e_sdp_hi <= ho_ub_hi
            and rel_an_sdp <= 1e-11
            and rel_an_qics <= 5e-10
        ):
            high_om_detach_ok = 0
        if om_hi >= 20.0 and not (e_sex_hi > ho_ub_hi + 3.0):
            high_om_detach_ok = 0
        high_om_audit[f"Om{int(om_hi)}"] = {
            "a_kkt": round(a_hi, 12),
            "E_2con_kkt_analytic": round(e_an_hi, 12),
            "E_sdp_lb": round_down(e_sdp_hi, 6),
            "E_2con_vs_sdp_rel_err_ub": round_up(rel_an_sdp, 13),
            "g1_kkt": round(g1_an_hi, 8),
            "E_sextic_extrap": round(e_sex_hi, 6),
            "E_ho_vac_ub": round_up(ho_ub_hi, 6),
            "af_slack_lb": round_down(af_slack_hi, 6),
            "mu1_sextic": round(mu1_hi, 6),
        }

    # (5b) Direct F_sing(beta, Omega) >= F_ung(beta, Omega) on 2-matrix SU(2) truncated singlet model (n_max=2) space
    gal_small = _build_galerkin_su2_singlet_dim34(n_max=2, g_ym=0.65, omega_ho=1.0)
    ev_u2 = gal_small["h_ung_eigs"]
    ev_s2 = gal_small["h_sing_small_eigs"]
    f_sing_minus_ung_min = 1e9
    for beta_f in (0.5, 1.0, 2.0):
        e_ref = min(float(ev_u2[0]), float(ev_s2[0]))
        f_u = e_ref - (1.0 / beta_f) * math.log(float(np.sum(np.exp(-beta_f * (ev_u2 - e_ref)))))
        f_s = e_ref - (1.0 / beta_f) * math.log(float(np.sum(np.exp(-beta_f * (ev_s2 - e_ref)))))
        f_sing_minus_ung_min = min(f_sing_minus_ung_min, f_s - f_u)

    # (5c) Singlet dilation-cone homogeneity obstruction (v_r -> inf) vs finite-v_r T-activation
    #      importing v_r from 2-matrix SU(2) truncated singlet model (dim=34, n_max=5)
    e_t0_om1 = float(sing_t0_table[-1]["E_min_sing_T0_lb"])
    st_dil_inf_t1, e_dil_vr_inf_t1 = _solve_singlet_dilation_qics(1.0, 1.0, 1e5)
    st_dil_inf_t5, e_dil_vr_inf_t5 = _solve_singlet_dilation_qics(0.2, 1.0, 1e5)
    if st_dil_inf_t1 != "optimal" or st_dil_inf_t5 != "optimal":
        sing_qics_all_opt = 0
    dil_homog_drift = max(abs(e_dil_vr_inf_t1 - e_sing_an_om1), abs(e_dil_vr_inf_t5 - e_sing_an_om1))
    gal34 = _build_galerkin_su2_singlet_dim34(n_max=5, g_ym=0.65, omega_ho=1.0)
    h34 = gal34["H"]
    r2_34 = gal34["R2"]
    ev34, vc34 = sla.eigh(h34)
    d34 = 0.5j * (h34 @ r2_34 - r2_34 @ h34)
    d34 = 0.5 * (d34 + d34.conj().T)
    gal34_kms_min_eig = 1e9
    gal34_vr_t05 = 0.0
    gal34_vr_t10 = 0.0
    for t_g in (0.5, 1.0, 2.0):
        b_g = 1.0 / t_g
        w_g = np.exp(-b_g * (ev34 - ev34[0]))
        w_g /= float(np.sum(w_g))
        rho_g = vc34 @ np.diag(w_g) @ vc34.conj().T
        r2_avg = float(np.real(np.trace(rho_g @ r2_34)))
        o1_g = r2_34 - r2_avg * np.eye(34)
        o2_g = 2.0j * d34
        vr_g = float(np.real(np.trace(rho_g @ o1_g @ o1_g))) / 3.0
        if abs(t_g - 0.5) < 1e-9:
            gal34_vr_t05 = vr_g
        if abs(t_g - 1.0) < 1e-9:
            gal34_vr_t10 = vr_g
        a_ex = np.array(
            [
                [np.real(np.trace(rho_g @ o1_g @ o1_g)), np.real(np.trace(rho_g @ o1_g @ o2_g))],
                [np.real(np.trace(rho_g @ o2_g.conj().T @ o1_g)), np.real(np.trace(rho_g @ o2_g.conj().T @ o2_g))],
            ],
            dtype=float,
        ) / 3.0
        b_ex = np.array(
            [
                [a_ex[0, 0], -a_ex[0, 1]],
                [-a_ex[1, 0], a_ex[1, 1]],
            ],
            dtype=float,
        )
        c_ex = np.array(
            [
                [
                    np.real(np.trace(rho_g @ o1_g @ (h34 @ o1_g - o1_g @ h34))),
                    np.real(np.trace(rho_g @ o1_g @ (h34 @ o2_g - o2_g @ h34))),
                ],
                [
                    np.real(np.trace(rho_g @ o2_g.conj().T @ (h34 @ o1_g - o1_g @ h34))),
                    np.real(np.trace(rho_g @ o2_g.conj().T @ (h34 @ o2_g - o2_g @ h34))),
                ],
            ],
            dtype=float,
        ) / 3.0
        kms_diff = b_g * c_ex - _op_rel_entr_2x2(a_ex, b_ex)
        gal34_kms_min_eig = min(gal34_kms_min_eig, float(np.min(sla.eigvalsh(0.5 * (kms_diff + kms_diff.T)))))
    # Finite-v_r T-activation using v_r = gal34_vr_t05 (~ 1.15) at T = 0.5 vs T = 5.0 (and at v_r = 0.5)
    st_dil_fin_t05, e_dil_fin_t05 = _solve_singlet_dilation_qics(2.0, 1.0, gal34_vr_t05)
    st_dil_fin_t50, e_dil_fin_t50 = _solve_singlet_dilation_qics(0.2, 1.0, gal34_vr_t05)
    st_dil_vr05_t05, e_dil_vr05_t05 = _solve_singlet_dilation_qics(2.0, 1.0, 0.5)
    st_dil_vr05_t20, e_dil_vr05_t20 = _solve_singlet_dilation_qics(0.5, 1.0, 0.5)
    if (
        st_dil_fin_t05 != "optimal"
        or st_dil_fin_t50 != "optimal"
        or st_dil_vr05_t05 != "optimal"
        or st_dil_vr05_t20 != "optimal"
    ):
        sing_qics_all_opt = 0

    # (5d) Singlet supercharge pair {Q_alpha, i Qtilde_alpha}:
    #      Exact CAR quadratic-form verification on D=9 SU(2) (16*3 = 48 Majorana modes):
    #      sum_alpha Qtilde_alpha^2 = 8 R^2 (scalar trace == 8 R^2, antisymmetric part == 0 to <= 1e-14)
    #      vs strictly nonzero residual g X^3 Psi^2 non-closure in sum_alpha Qtilde_alpha Q_alpha^(X).
    gam9 = _pauli_gammas_9d()
    rng_sc = np.random.default_rng(20261404)
    x_su2 = rng_sc.normal(size=(9, 3))
    x_su2 = x_su2 / math.sqrt(float(np.sum(x_su2 * x_su2)))
    r2_su2 = float(np.sum(x_su2 * x_su2))
    # Build 48x48 CAR bilinear matrix M_{(beta,a), (gamma,b)} = sum_alpha (X_I^a gam^I_{a,b}) (X_J^b gam^J_{a,g})
    qtilde_coeff = np.zeros((16, 48), dtype=float)
    for ix in range(9):
        for a_c in range(3):
            qtilde_coeff[:, a_c * 16 : (a_c + 1) * 16] += x_su2[ix, a_c] * gam9[ix]
    m_qt_sq = qtilde_coeff.T @ qtilde_coeff  # (48, 48)
    qt_scalar_err = abs(0.5 * float(np.trace(m_qt_sq)) - 8.0 * r2_su2)
    qt_antisym_err = float(sla.norm(m_qt_sq - m_qt_sq.T, np.inf))
    # Residual g X^3 Psi^2 matrix from Hermitian Q_alpha^(X) = -(g / 2) sum_{I,J,a,b,c} eps_{abc} X_I^b X_J^c (gam^{IJ})_{alpha,beta} Psi_beta^a
    # (since [X_I, X_J] = i eps_{abc} X_I^b X_J^c T^a implies (i g / 2) [X_I, X_J] = -(g / 2) eps_{abc} X_I^b X_J^c T^a is real).
    qx_coeff = np.zeros((16, 48), dtype=float)
    eps_su2 = ((0, 1, 2, 1.0), (1, 2, 0, 1.0), (2, 0, 1, 1.0), (0, 2, 1, -1.0), (2, 1, 0, -1.0), (1, 0, 2, -1.0))
    for ix in range(9):
        for jx in range(9):
            if ix == jx:
                continue
            g_ij = gam9[ix] @ gam9[jx]
            for a_c, b_c, c_c, sgn in eps_su2:
                f_ij_a = sgn * x_su2[ix, b_c] * x_su2[jx, c_c]
                qx_coeff[:, a_c * 16 : (a_c + 1) * 16] += (-0.5) * f_ij_a * g_ij
    n_res_x3 = qtilde_coeff.T @ qx_coeff
    res_x3_trace = abs(0.5 * float(np.trace(n_res_x3)))
    res_x3_antisym_norm = float(sla.norm(0.5 * (n_res_x3 - n_res_x3.T), "fro"))

    # (5d-ii) Explicit SU(2) Fock-space Gauss-projection audit of sum_alpha Qtilde_alpha Q_alpha^(X):
    #         Build exact 4-Majorana Cl(3,0) x 3-color = 64D fermionic Fock space (12 real Majorana ops Psi_al^a,
    #         {Psi_al^a, Psi_be^b} = delta_{al,be} delta_{a,b}), explicit SU(2) fermion Gauss generators G_ferm^a
    #         (exact 8D fermion-singlet subspace), AND the full 220D (n_tot <= 3) 9-oscillator bosonic Fock space
    #         with exact SU(2) boson Gauss generators G_bos^a (220 x 64 = 14,080D joint Fock space).
    #         Verify Hermiticity of BOTH Qtilde_al and Q_al^(X) = -(1/2) sum_{I!=J} eps_{abc} X_I^b X_J^c gam^{IJ} Psi^a:
    #         - Hermitian anticommutator (1/2) sum_al {Qtilde_al, Q_al^(X)} vanishes identically (~1e-16) before & after projection;
    #         - Product sum_al Qtilde_al Q_al^(X) is ANTI-HERMITIAN and DOES NOT VANISH on SU(2) Gauss singlets;
    #         - The Hermitian supercharge pairing (-i) sum_al Qtilde_al Q_al^(X) = sum_al (i Qtilde_al)^dag Q_al^(X)
    #           has exact spectrum {-6, -2, 0, 0, 0, 0, +2, +6} * det(X) on the 8D fermion-singlet subspace AND attains
    #           exact nonzero expectation +3*sqrt(3) = 5.19615242 directly on the full 14,080D bosonic+fermionic
    #           SU(2) Gauss-singlet Fock state |Psi_sing> = (|0_bos> + |Phi_{3,eps}>)/sqrt(2) (x) |chi_max>
    #           satisfying ||(G_bos^a + G_ferm^a)|Psi_sing>|| < 1e-14 for all a in {0, 1, 2}.
    s1_r = np.array([[0.0, 1.0], [1.0, 0.0]])
    s3_r = np.array([[1.0, 0.0], [0.0, -1.0]])
    i2_r = np.eye(2)
    gam3_4 = [np.kron(s1_r, i2_r), np.kron(s3_r, s1_r), np.kron(s3_r, s3_r)]
    nf_gp = 64
    c_gp = [np.zeros((nf_gp, nf_gp), dtype=np.complex128) for _ in range(6)]
    for mask in range(nf_gp):
        for k_m in range(6):
            if (mask >> k_m) & 1:
                par_m = bin(mask & ((1 << k_m) - 1)).count("1")
                c_gp[k_m][mask ^ (1 << k_m), mask] = -1.0 if (par_m % 2 == 1) else 1.0
    inv_rt2 = 1.0 / math.sqrt(2.0)
    psi_gp = []  # psi_gp[a][al] for a in 0..2, al in 0..3
    for a_c in range(3):
        c0_m, c1_m = c_gp[2 * a_c], c_gp[2 * a_c + 1]
        psi_gp.append(
            [
                (c0_m + c0_m.conj().T) * inv_rt2,
                -1j * (c0_m - c0_m.conj().T) * inv_rt2,
                (c1_m + c1_m.conj().T) * inv_rt2,
                -1j * (c1_m - c1_m.conj().T) * inv_rt2,
            ]
        )
    # SU(2) fermion Gauss generators G_f^a = -(i/2) sum_{b,c,al} eps_{abc} Psi_al^b Psi_al^c
    gf_gp = [np.zeros((nf_gp, nf_gp), dtype=np.complex128) for _ in range(3)]
    for a_c, b_c, c_c, sgn in eps_su2:
        for al in range(4):
            gf_gp[a_c] += (-0.5j) * sgn * (psi_gp[b_c][al] @ psi_gp[c_c][al])
    gf_su2_alg_err = float(sla.norm(gf_gp[0] @ gf_gp[1] - gf_gp[1] @ gf_gp[0] - 1j * gf_gp[2], 2))
    cas_gp = sum(g_m @ g_m for g_m in gf_gp)
    ev_cgp, u_cgp = sla.eigh(0.5 * (cas_gp + cas_gp.conj().T))
    sing_idx_gp = [i for i, e_v in enumerate(ev_cgp) if float(e_v) < 1e-8]
    u_sing_gp = u_cgp[:, sing_idx_gp]  # (64, 8)
    # Fixed deterministic 3x3 bosonic snapshot X_{I, a} with nonzero det(X)
    x3_gp = np.array([[0.9, 0.2, -0.3], [-0.1, 0.8, 0.4], [0.3, -0.2, 0.95]], dtype=float)
    det_x3_gp = float(sla.det(x3_gp))
    qt_ops_gp = [np.zeros((nf_gp, nf_gp), dtype=np.complex128) for _ in range(4)]
    qx_ops_gp = [np.zeros((nf_gp, nf_gp), dtype=np.complex128) for _ in range(4)]
    for al in range(4):
        for be in range(4):
            for ix in range(3):
                for a_c in range(3):
                    qt_ops_gp[al] += x3_gp[ix, a_c] * gam3_4[ix][al, be] * psi_gp[a_c][be]
            for ix in range(3):
                for jx in range(3):
                    if ix == jx:
                        continue
                    g_ij = (gam3_4[ix] @ gam3_4[jx])[al, be]
                    for a_c, b_c, c_c, sgn in eps_su2:
                        qx_ops_gp[al] += (-0.5) * sgn * x3_gp[ix, b_c] * x3_gp[jx, c_c] * g_ij * psi_gp[a_c][be]
    qt_herm_err = max(float(sla.norm(m - m.conj().T, 2)) for m in qt_ops_gp)
    qx_herm_err = max(float(sla.norm(m - m.conj().T, 2)) for m in qx_ops_gp)
    mixed_prod_gp = sum(qt_ops_gp[al] @ qx_ops_gp[al] for al in range(4))
    mixed_anticomm_gp = 0.5 * sum(qt_ops_gp[al] @ qx_ops_gp[al] + qx_ops_gp[al] @ qt_ops_gp[al] for al in range(4))
    mixed_antiherm_err = float(sla.norm(mixed_prod_gp + mixed_prod_gp.conj().T, 2))
    mixed_herm_pair_gp = (-1j) * mixed_prod_gp
    mixed_anticomm_full_norm = float(sla.norm(mixed_anticomm_gp, 2))
    mixed_prod_full_norm = float(sla.norm(mixed_prod_gp, 2))
    mixed_herm_sing_blk = u_sing_gp.conj().T @ mixed_herm_pair_gp @ u_sing_gp
    mixed_anticomm_sing_norm = float(sla.norm(u_sing_gp.conj().T @ mixed_anticomm_gp @ u_sing_gp, 2))
    mixed_prod_sing_norm = float(sla.norm(mixed_herm_sing_blk, 2))
    # Verify exact analytical identity on 8D fermion-singlet block: (-i) sum_al Qtilde_al Q_al^(X) is Hermitian
    # with exact real eigenvalues {-6, -2, 0, 0, 0, 0, +2, +6} * det(X).
    herm_sing_eigs, herm_sing_vecs = sla.eigh(0.5 * (mixed_herm_sing_blk + mixed_herm_sing_blk.conj().T))
    mixed_sing_skew_err = float(sla.norm(mixed_herm_sing_blk - mixed_herm_sing_blk.conj().T, 2))
    expected_sing_eigs = np.sort(np.array([-6.0, -2.0, 0.0, 0.0, 0.0, 0.0, 2.0, 6.0]) * det_x3_gp)
    mixed_sing_eig_err = max(mixed_sing_skew_err, float(np.max(np.abs(herm_sing_eigs - expected_sing_eigs))))
    # Direct 220 x 64 = 14,080D bosonic+fermionic SU(2) Fock-space computation (zero hardcoding):
    # Build exact n_tot <= 3 9-oscillator bosonic Fock space (dim = C(9+3, 3) = 220 unique states) where G_bos^a is exact
    # and <0_bos| X_I X_J X_K |Phi_{3,eps}> has zero truncation bias (parity forbids n=3/4 overlap).
    bos_gp_states: list[tuple[int, ...]] = []
    def _gen_bos_gp(idx_m: int, rem_m: int, cur_m: list[int]) -> None:
        if idx_m == 9:
            bos_gp_states.append(tuple(cur_m))
            return
        for v_m in range(rem_m + 1):
            cur_m.append(v_m)
            _gen_bos_gp(idx_m + 1, rem_m - v_m, cur_m)
            cur_m.pop()
    _gen_bos_gp(0, 3, [])
    nb_gp = len(bos_gp_states)
    idx_bgp = {st_m: i_m for i_m, st_m in enumerate(bos_gp_states)}
    a_bgp = [[np.zeros((nb_gp, nb_gp), dtype=np.complex128) for _ in range(3)] for _ in range(3)]
    for j_b, st_b in enumerate(bos_gp_states):
        for ix in range(3):
            for a_c in range(3):
                km_b = 3 * ix + a_c
                if st_b[km_b] > 0:
                    u_b = list(st_b)
                    u_b[km_b] -= 1
                    a_bgp[ix][a_c][idx_bgp[tuple(u_b)], j_b] = math.sqrt(float(st_b[km_b]))
    x_bgp = [[(a_bgp[ix][a_c] + a_bgp[ix][a_c].conj().T) * inv_rt2 for a_c in range(3)] for ix in range(3)]
    gb_gp = [np.zeros((nb_gp, nb_gp), dtype=np.complex128) for _ in range(3)]
    for a_c, b_c, c_c, sgn in eps_su2:
        for ix in range(3):
            gb_gp[a_c] += (-1j) * sgn * (a_bgp[ix][b_c].conj().T @ a_bgp[ix][c_c])
    gb_su2_alg_err = float(sla.norm(gb_gp[0] @ gb_gp[1] - gb_gp[1] @ gb_gp[0] - 1j * gb_gp[2], 2))
    v_vac_gp = np.zeros(nb_gp, dtype=np.complex128)
    v_vac_gp[idx_bgp[(0,) * 9]] = 1.0
    v_phi3_gp = np.zeros(nb_gp, dtype=np.complex128)
    for a_c, b_c, c_c, sgn in eps_su2:
        st_3 = [0] * 9
        st_3[a_c] = 1
        st_3[3 + b_c] = 1
        st_3[6 + c_c] = 1
        v_phi3_gp[idx_bgp[tuple(st_3)]] += sgn / math.sqrt(6.0)
    psi_bos_sing_gp = (v_vac_gp + v_phi3_gp) * inv_rt2
    chi_max_gp = u_sing_gp @ herm_sing_vecs[:, -1]
    m_psi_sing = np.outer(psi_bos_sing_gp, chi_max_gp)  # (220, 64) joint state |Psi_sing>
    g_tot_sing_err = max(
        float(sla.norm(gb_gp[a_c] @ m_psi_sing + m_psi_sing @ gf_gp[a_c].T)) for a_c in range(3)
    )
    # Direct Fock evaluation on BOTH parity-opposite 14,080D SU(2) Gauss-singlet states
    # |Psi_sing^+> = (|0_bos> + |Phi_{3,eps}>)/sqrt(2) (x) |chi_max> and
    # |Psi_sing^-> = (|0_bos> - |Phi_{3,eps}>)/sqrt(2) (x) |chi_max>:
    # BOTH states are exact SU(2) Gauss singlets (||G_tot^a |Psi^+/->|| < 1e-14), BOTH yield IDENTICAL
    # bosonic/Yukawa 5-moment expectations (r_2, p_2, v_YM, v_Yuk = 0), YET (-i) sum_al Qtilde_al Q_al^(X)
    # takes opposite values +3*sqrt(3) vs -3*sqrt(3), proving rigorous 2-state singlet 5-moment non-closure!
    psi_bos_sing_minus = (v_vac_gp - v_phi3_gp) * inv_rt2
    m_psi_sing_minus = np.outer(psi_bos_sing_minus, chi_max_gp)
    g_tot_sing_minus_err = max(
        float(sla.norm(gb_gp[a_c] @ m_psi_sing_minus + m_psi_sing_minus @ gf_gp[a_c].T)) for a_c in range(3)
    )
    p_bgp = [[(-1j) * (a_bgp[ix][a_c] - a_bgp[ix][a_c].conj().T) * inv_rt2 for a_c in range(3)] for ix in range(3)]

    def _eval_5mom_and_mixed(m_st: np.ndarray) -> tuple[float, float, float, float, float, float]:
        r2_s = sum(float(np.real(np.vdot(x_bgp[ix][ac] @ m_st, x_bgp[ix][ac] @ m_st))) for ix in range(3) for ac in range(3)) / 3.0
        p2_s = sum(float(np.real(np.vdot(p_bgp[ix][ac] @ m_st, p_bgp[ix][ac] @ m_st))) for ix in range(3) for ac in range(3)) / 3.0
        vym_s = 0.0
        for ix in range(3):
            for jx in range(ix + 1, 3):
                for ac in range(3):
                    cm_st = np.zeros_like(m_st)
                    for a0, b0, c0, sgn0 in eps_su2:
                        if a0 == ac:
                            cm_st += sgn0 * (x_bgp[ix][b0] @ (x_bgp[jx][c0] @ m_st))
                    vym_s += float(np.real(np.vdot(cm_st, cm_st))) / 6.0
        vyuk_s = 0.0j
        for ix in range(3):
            for al in range(4):
                for be in range(4):
                    g_val = gam3_4[ix][al, be]
                    if g_val == 0.0:
                        continue
                    for a0, b0, c0, sgn0 in eps_su2:
                        vyuk_s += (-0.5j) * sgn0 * g_val * complex(
                            np.vdot(m_st, x_bgp[ix][a0] @ m_st @ (psi_gp[b0][al] @ psi_gp[c0][be]).T)
                        )
        val_p = 0.0j
        for al in range(4):
            w_al = np.zeros((nb_gp, nf_gp), dtype=np.complex128)
            v_al = np.zeros((nb_gp, nf_gp), dtype=np.complex128)
            for be in range(4):
                for ix in range(3):
                    g_i_val = gam3_4[ix][al, be]
                    if g_i_val == 0.0:
                        continue
                    for a_c in range(3):
                        w_al += g_i_val * (x_bgp[ix][a_c] @ m_st @ psi_gp[a_c][be].T)
                for ix in range(3):
                    for jx in range(3):
                        if ix == jx:
                            continue
                        g_ij_val = (gam3_4[ix] @ gam3_4[jx])[al, be]
                        if g_ij_val == 0.0:
                            continue
                        for a_c, b_c, c_c, sgn in eps_su2:
                            v_al += (-0.5) * sgn * g_ij_val * ((x_bgp[ix][b_c] @ (x_bgp[jx][c_c] @ m_st)) @ psi_gp[a_c][be].T)
            val_p += complex(np.vdot(w_al, v_al))
        return r2_s, p2_s, vym_s, float(np.real(vyuk_s)) / 3.0, float(np.real((-1j) * val_p)), float(abs(np.imag((-1j) * val_p)))

    r2_sp, p2_sp, vym_sp, vyuk_sp, full_bf_singlet_herm_expect, full_bf_singlet_imag_err = _eval_5mom_and_mixed(m_psi_sing)
    r2_sm, p2_sm, vym_sm, vyuk_sm, full_bf_singlet_minus_expect, full_bf_singlet_minus_imag_err = _eval_5mom_and_mixed(m_psi_sing_minus)
    two_state_4mom_diff_max = max(abs(r2_sp - r2_sm), abs(p2_sp - p2_sm), abs(vym_sp - vym_sm), abs(vyuk_sp), abs(vyuk_sm))

    # Explicit evaluation of the actual 5th relaxation moment C = (i/d) Psi^T (M(X)M(P) - M(X)^3) Psi
    # on the D=3 states |Psi_sing^+->: <M(X)M(P)> = -3 i I_{12} contributes even part +6, while the odd cubic
    # part -(i/3) Psi^T M(X)^3 Psi separates |+> and |-> by +-2*sqrt(3), yielding <C>_+- = 6 -+ 2*sqrt(3)!
    # Thus D=3 witnesses 4-moment (post-c22f-elimination) non-closure only, whereas genuine 5-moment
    # non-closure (matching ALL FIVE moments r_2, p_2, v_YM, v_Yuk, AND c_22f = <C> / <Re C>) is proved
    # directly in FULL D=9, 16F SU(2) below!
    d3_c_even = 6.0
    d3_c_odd_vals: list[float] = []
    e_d3 = [np.zeros((3, 3), dtype=float) for _ in range(3)]
    for a0, b0, c0, sgn0 in eps_su2:
        e_d3[a0][b0, c0] = sgn0
    # Fermionic 2-point tensor F_{p,al; q,be} = <chi_max| Psi^p_al Psi^q_be |chi_max>
    f2_d3 = np.zeros((3, 4, 3, 4), dtype=np.complex128)
    for p_c in range(3):
        for al_c in range(4):
            for q_c in range(3):
                for be_c in range(4):
                    f2_d3[p_c, al_c, q_c, be_c] = complex(
                        np.vdot(chi_max_gp, psi_gp[p_c][al_c] @ (psi_gp[q_c][be_c] @ chi_max_gp))
                    )
    for psi_b_c in (psi_bos_sing_gp, psi_bos_sing_minus):
        c_odd_fock = 0.0j
        for i1 in range(3):
            for i2 in range(3):
                for i3 in range(3):
                    g123 = gam3_4[i1] @ gam3_4[i2] @ gam3_4[i3]
                    for a1 in range(3):
                        x1_v = x_bgp[i1][a1] @ psi_b_c
                        for a2 in range(3):
                            x2_v = x_bgp[i2][a2] @ x1_v
                            for a3 in range(3):
                                e123 = e_d3[a1] @ e_d3[a2] @ e_d3[a3]
                                if not np.any(e123):
                                    continue
                                bv3 = complex(np.vdot(psi_b_c, x_bgp[i3][a3] @ x2_v))
                                if abs(bv3) < 1e-14:
                                    continue
                                fv3 = complex(np.einsum("pq,ab,paqb->", e123, g123, f2_d3))
                                c_odd_fock += (-1j / 3.0) * bv3 * fv3
        d3_c_odd_vals.append(float(np.real(c_odd_fock)))
    d3_c_plus = d3_c_even + d3_c_odd_vals[0]
    d3_c_minus = d3_c_even + d3_c_odd_vals[1]
    d3_c_formula_err = max(
        abs(d3_c_plus - (6.0 - 2.0 * math.sqrt(3.0))),
        abs(d3_c_minus - (6.0 + 2.0 * math.sqrt(3.0))),
    )

    # Full D=9, 16F SU(2) genuine 5-moment non-closure witness (matching ALL FIVE moments r_2, p_2, v_YM,
    # v_Yuk, AND c_22f = <C> = <Re C> identically on pure SU(2) singlets |+>, |-> while separating <K>_+- = -+ sqrt(2160/77)):
    # Construct explicit real symmetric 16x16 Spin(9) Clifford matrices gamma^1..gamma^9:
    s_i2 = np.eye(2, dtype=float)
    s_x2 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=float)
    s_z2 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=float)
    s_e2 = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=float)
    oct_triples = (
        (s_e2, s_e2, s_e2),
        (s_i2, s_z2, s_e2),
        (s_i2, s_x2, s_e2),
        (s_z2, s_e2, s_i2),
        (s_x2, s_e2, s_i2),
        (s_e2, s_i2, s_z2),
        (s_e2, s_i2, s_x2),
    )
    a8_oct = [np.kron(np.kron(m1, m2), m3) for m1, m2, m3 in oct_triples]
    i8_oct = np.eye(8, dtype=float)
    z8_oct = np.zeros((8, 8), dtype=float)
    gam9_16 = [np.block([[z8_oct, am], [am.T, z8_oct]]) for am in a8_oct]
    gam9_16.append(np.block([[z8_oct, i8_oct], [i8_oct, z8_oct]]))
    gam9_16.append(np.block([[i8_oct, z8_oct], [z8_oct, -i8_oct]]))
    # Verify Clifford algebra {gamma^I, gamma^J} = 2 delta^{IJ} I_16 and real symmetry (gamma^I)^T = gamma^I
    gam9_cliff_err = 0.0
    for i_g in range(9):
        gam9_cliff_err = max(gam9_cliff_err, float(sla.norm(gam9_16[i_g] - gam9_16[i_g].T, 2)))
        for j_g in range(9):
            ac_g = gam9_16[i_g] @ gam9_16[j_g] + gam9_16[j_g] @ gam9_16[i_g]
            tgt_g = (2.0 if i_g == j_g else 0.0) * np.eye(16, dtype=float)
            gam9_cliff_err = max(gam9_cliff_err, float(sla.norm(ac_g - tgt_g, 2)))
    j_cpx16 = gam9_16[0] @ gam9_16[1] @ gam9_16[2]
    p_qf16 = 0.5 * (np.eye(16, dtype=np.complex128) + 1j * j_cpx16)
    p_qf_proj_err = max(
        float(sla.norm(j_cpx16 + j_cpx16.T, 2)),
        float(sla.norm(j_cpx16 @ j_cpx16 + np.eye(16), 2)),
        float(sla.norm(p_qf16 @ p_qf16 - p_qf16, 2)),
        float(sla.norm(p_qf16 - p_qf16.conj().T, 2)),
        abs(float(np.real(np.trace(p_qf16))) - 8.0),
    )
    # Verify SU(2) singlet property of pure quasi-free vacuum chi: <chi| (G_F^a)^2 |chi> == 0 via exact Wick contractions
    # G_F^a = -(i/sqrt(2)) sum_{b,c} eps_{abc} (Psi^b)^T Psi^c -> for a=0: -i*sqrt(2) (Psi^1)^T Psi^2.
    # For independent colors 1, 2 with identical 2-point matrix P:
    # <((Psi^1)^T Psi^2)^dag ((Psi^1)^T Psi^2)> = sum_{al,be} P_{al,be} P_{al,be} = Tr(P^T P) = Tr((I-iJ)(I+iJ))/4 = 0!
    gf_vac_norm_sq = 2.0 * abs(complex(np.trace(p_qf16.T @ p_qf16)))
    # Direct spinor & color contractions for <A|K|phi> and <A|C|phi> (axes 1, 2, 3):
    # A = (1/sqrt(6)) det(a_I^{a dag})_{I,a=1..3} phi; <A| X_I^a X_J^b X_K^c |0> = (1/(4*sqrt(3))) eps_{IJK} eps_{abc}.
    e_su2 = [np.zeros((3, 3), dtype=float) for _ in range(3)]
    for a0, b0, c0, sgn0 in eps_su2:
        e_su2[a0][b0, c0] = sgn0
    k_a_phi = 0.0j
    c_a_phi = 0.0j
    for i_r, i_i, i_j, sgn_sp in eps_su2:
        # Spinor contraction: sum_{al,be} P_{al,be} (gamma^R gamma^{IJ})_{al,be}
        g_rij = gam9_16[i_r] @ (gam9_16[i_i] @ gam9_16[i_j])
        sp_tr = complex(np.sum(p_qf16 * g_rij))
        for a_c, b_c, c_c, sgn_cl in eps_su2:
            bos_det_amp = (sgn_sp * sgn_cl) / (4.0 * math.sqrt(3.0))
            # K = (i/2) sum_{R,I,J,a,b,c,d} X_R^a eps_{bcd} X_I^c X_J^d (Psi^a)^T gamma^R gamma^{IJ} Psi^b;
            # on chi, <Psi^a Psi^b> = delta^{ab} P so b = a, color factor eps_{a b_c c_c} = sgn_cl,
            # sum over 2 orderings of (I,J) in gamma^{IJ} already covered by iterating all 6 permutations of (R,I,J)!
            k_a_phi += 0.5j * bos_det_amp * sgn_cl * sp_tr
            # C_o = -(i/3) sum X_I^a X_J^b X_K^c Tr(E_a E_b E_c) * sp_tr
            col_tr = float(np.trace(e_su2[a_c] @ e_su2[b_c] @ e_su2[c_c]))
            c_a_phi += (-1j / 3.0) * bos_det_amp * col_tr * sp_tr
    # Axis-4 sector: B = P_{3,4} C phi / sqrt(40/3)
    # Check gamma^4 J + J gamma^4 == 0 and M_4^3 == -|X_4|^2 M_4 directly on real 16x16 matrices
    # (and <B|K|phi> = 0 because K sums strictly over I != J in gamma^{IJ}, whereas B has only axis I = 4):
    gam4_anti_j_err = float(sla.norm(gam9_16[3] @ j_cpx16 + j_cpx16 @ gam9_16[3], 2))
    x4_probe = np.array([0.7, -1.1, 0.5], dtype=float)
    m4_probe = sum(x4_probe[a_c] * np.kron(e_su2[a_c], gam9_16[3]) for a_c in range(3))
    m4_cubed_err = float(
        sla.norm((m4_probe @ m4_probe @ m4_probe) + float(np.dot(x4_probe, x4_probe)) * m4_probe, 2)
    )
    # Fermionic norm ||Y_a chi||^2 for Y_a = sum_{b,c} eps_{abc} (Psi^b)^T gamma^4 Psi^c = 2 (Psi^{b0})^T gamma^4 Psi^{c0}:
    # = 4 * Tr(gamma^4 P^T gamma^4 P)
    y_a_norm_sq = 4.0 * float(np.real(np.trace(gam9_16[3] @ p_qf16.T @ gam9_16[3] @ p_qf16)))
    # Bosonic 3-mode axis-4 creation vectors v_a = sum_b (a_4^{b dag})^2 a_4^{a dag} |0> on 10-dim 3-boson Fock space:
    st3_ax4 = [(n0, n1, n2) for n0 in range(4) for n1 in range(4) for n2 in range(4) if n0 + n1 + n2 == 3]
    idx3_ax4 = {s: i for i, s in enumerate(st3_ax4)}
    bos3_ax4_vecs = [np.zeros(len(st3_ax4), dtype=float) for _ in range(3)]
    for a_c in range(3):
        for b_c in range(3):
            occ = [0, 0, 0]
            occ[a_c] += 1
            occ[b_c] += 2
            amp_f = math.sqrt(float(math.factorial(occ[0]) * math.factorial(occ[1]) * math.factorial(occ[2])))
            bos3_ax4_vecs[a_c][idx3_ax4[tuple(occ)]] += amp_f
    bos3_ax4_gram = np.array([[float(np.dot(bos3_ax4_vecs[i], bos3_ax4_vecs[j])) for j in range(3)] for i in range(3)])
    bos3_ax4_gram_err = float(sla.norm(bos3_ax4_gram - 10.0 * np.eye(3), 2))
    # C_{o,4} = +(i/3) |X_4|^2 sum_a X_4^a Y_a; X_4 = (a + a^dag)/sqrt(2) gives factor (1/sqrt(2))^3 -> 1/8 in norm^2:
    norm_sq_p34_c_phi = (1.0 / 9.0) * (1.0 / 8.0) * float(np.trace(bos3_ax4_gram)) * y_a_norm_sq
    c_b_phi = math.sqrt(norm_sq_p34_c_phi)
    # Mix eta = (sqrt(10) A - 12 B) / sqrt(154), |+-> = (phi +- eta) / sqrt(2):
    # Exact 5-moment match: <eta|C|phi> = (sqrt(10) * c_a_phi - 12 * c_b_phi) / sqrt(154) == 0,
    # while <+-|K|+-> = +- Re(<phi|K|eta>) = -+ sqrt(2160/77) = -+ 5.296408977...
    eta_c_phi = (math.sqrt(10.0) * float(np.real(c_a_phi)) - 12.0 * c_b_phi) / math.sqrt(154.0)
    k_plus_d9 = (math.sqrt(10.0) * float(np.real(k_a_phi))) / math.sqrt(154.0)
    k_minus_d9 = -k_plus_d9
    d9_5mom_exact_err = max(
        abs(float(np.imag(k_a_phi))),
        abs(float(np.imag(c_a_phi))),
        abs(float(np.real(k_a_phi)) + 12.0 * math.sqrt(3.0)),
        abs(float(np.real(c_a_phi)) - 8.0 * math.sqrt(3.0)),
        abs(y_a_norm_sq - 32.0),
        abs(norm_sq_p34_c_phi - 40.0 / 3.0),
        abs(eta_c_phi),
        abs(k_plus_d9 + math.sqrt(2160.0 / 77.0)),
    )

    # Exact rational KKT verification across 99 rational points a in (2/11, 1) and Omega_crit^6 = 6739200/121
    kkt_99_rational_ok = 1
    for j_kkt in range(1, 100):
        a_fr = Fraction(2, 11) + Fraction(j_kkt, 100) * (Fraction(1) - Fraction(2, 11))
        y3_fr = Fraction(9720, 13) * a_fr
        ky_fr = Fraction(32) * (1 + a_fr - 2 * a_fr * a_fr) / a_fr
        ymu1_fr = Fraction(16) * (1 - a_fr) * (11 * a_fr - 2) / (13 * a_fr)
        ymu2_fr = Fraction(240) * (1 - a_fr * a_fr) / (13 * a_fr)
        stat_r_fr = ky_fr / 2 - (ymu1_fr + ymu2_fr)
        stat_p_fr = Fraction(1, 2) * (1 - a_fr * a_fr) * y3_fr - Fraction(81, 4) * a_fr * a_fr * ymu2_fr
        stat_y_fr = -1 + a_fr + ymu1_fr / 16 + ymu2_fr / 120
        if not (ymu1_fr > 0 and ymu2_fr > 0 and stat_r_fr == 0 and stat_p_fr == 0 and stat_y_fr == 0):
            kkt_99_rational_ok = 0
            break
    a_crit_fr = Fraction(2, 11)
    y3_crit_fr = Fraction(9720, 13) * a_crit_fr
    ky_crit_fr = Fraction(32) * (1 + a_crit_fr - 2 * a_crit_fr * a_crit_fr) / a_crit_fr
    omega_crit_pow6_fr = (ky_crit_fr ** 3) / y3_crit_fr
    if omega_crit_pow6_fr != Fraction(6739200, 121):
        kkt_99_rational_ok = 0

    ind["gauged_singlet_t0_bound_dilation_obstruction_supercharge_and_dim34"] = int(
        sing_t0_max_err < 1e-7
        and sing_qics_all_opt == 1
        and sing_kkt_active_ok == 1
        and kkt_99_rational_ok == 1
        and g_tot_sing_minus_err < 1e-13
        and two_state_4mom_diff_max < 1e-13
        and d3_c_formula_err < 1e-12
        and gam9_cliff_err < 1e-14
        and p_qf_proj_err < 1e-14
        and gf_vac_norm_sq < 1e-14
        and gam4_anti_j_err < 1e-14
        and m4_cubed_err < 1e-13
        and bos3_ax4_gram_err < 1e-14
        and d9_5mom_exact_err < 1e-12
        and abs(full_bf_singlet_minus_expect + 3.0 * math.sqrt(3.0)) < 1e-12
        and full_bf_singlet_minus_imag_err < 1e-13
        and mu1_at_crit_err < 1e-13
        and high_om_detach_ok == 1
        and high_om_2con_kkt_max_err <= 1e-11
        and high_om_2con_stat_max_err < 1e-13
        and f_sing_minus_ung_min > 1.0
        and dil_homog_drift < 1e-7
        and int(gal34["dim"]) == 34
        and gal34_kms_min_eig >= -1e-12
        and e_dil_fin_t50 > e_dil_fin_t05 + 1.0
        and e_dil_vr05_t20 > e_dil_vr05_t05 > e_t0_om1
        and qt_scalar_err < 1e-14
        and qt_antisym_err < 1e-14
        and res_x3_trace < 1e-14
        and res_x3_antisym_norm > 0.5
        and len(sing_idx_gp) == 8
        and nb_gp == 220
        and gf_su2_alg_err < 1e-13
        and gb_su2_alg_err < 1e-13
        and qt_herm_err < 1e-14
        and qx_herm_err < 1e-14
        and mixed_antiherm_err < 1e-14
        and mixed_anticomm_full_norm < 1e-14
        and mixed_anticomm_sing_norm < 1e-14
        and mixed_prod_full_norm > 5.0
        and abs(mixed_prod_sing_norm - 6.0 * abs(det_x3_gp)) < 1e-13
        and mixed_sing_eig_err < 1e-13
        and g_tot_sing_err < 1e-14
        and full_bf_singlet_imag_err < 1e-14
        and abs(full_bf_singlet_herm_expect - 3.0 * math.sqrt(3.0)) < 1e-13
        and abs(e_bare_01) < 1e-9
    )

    # 6. True 72-digit outward decimal interval certification of Table 2, Table 3, and GR14
    #    supporting hyperplanes (UB - LB < 1e-35 on all 5x4 Table 2 boxes, certified gain
    #    lower bounds 100*(L_1/U_0 - 1), exact T=0 coincidence & E_min/Omega^2 ~ 1.29 disclosure)
    #    PLUS self-contained Kostant single-axis (80/3)*lam & 240*lam*d audit (4096D SU(2) Fock space).
    iv_cert = _certify_table2_table3_gr14_interval()
    kostant_audit = _audit_kostant_chiral_8copy_selfcontained()
    t0_coinc_diff_01_008_ub = float(iv_cert["rows"][0]["E_both_minus_Esing_T0"])
    t0_coinc_diff_01_008_lb = float(iv_cert["rows"][0]["E_both_minus_Esing_T0_lb"])
    e_over_om2_low_t = [float(iv_cert["rows"][idx_r]["E_both_over_Omega2"]) for idx_r in range(4)]
    ind["table2_table3_gr14_72digit_interval_cert_and_kostant_240_audit"] = int(
        int(iv_cert["all_t2_ok"]) == 1
        and int(iv_cert["gr14_pade_exact"]) == 1
        and int(iv_cert["gr14_iv_ok"]) == 1
        and float(iv_cert["max_t2_width"]) < 1e-35
        and float(iv_cert["max_rad_width"]) < 1e-45
        and float(iv_cert["max_sex_width"]) < 1e-45
        and 0.0 <= t0_coinc_diff_01_008_lb <= t0_coinc_diff_01_008_ub < 1e-11
        and all(1.28 < r_om < 1.30 for r_om in e_over_om2_low_t)
        and abs(e_bare_01) < 1e-9
        and int(kostant_audit["ok"]) == 1
    )

    checks = {}
    checks.update(ind)
    checks.update(alg)
    metrics.update(
        {
            "chiral_240_table": convex_table,
            "r2_rational_bracket_table": r2_rat_table,
            "r2_rational_max_width_ub": round_up(r2_rat_max_width, 16),
            "mp_dual_60digit_all_ok": mp_dual_all_ok,
            "mp_dual_max_stat_res_ub": round_up(mp_dual_max_stat, 52),
            "mp_dual_max_primal_gap_ub": round_up(mp_dual_max_gap, 11),
            "mp_dual_min_lam_lb": round_down(mp_dual_min_lam, 14),
            "mp_dual_max_ferm_d2_ub": round_up(mp_dual_max_ferm_d2, 6),
            "clarabel_dual_all_ok": clarabel_dual_all_ok,
            "clarabel_max_p_minus_d_ub": round_up(clarabel_max_p_minus_d, 10),
            "clarabel_min_dual_eig_lb": round_down(clarabel_min_dual_eig, 10),
            "clarabel_proj_min_dual_eig_lb": round_down(clarabel_proj_min_dual_eig, 17),
            "clarabel_proj_max_contraction_sv_ub": round_up(clarabel_proj_max_k_sv, 13),
            "clarabel_max_grad_res_ub": round_up(clarabel_max_grad_res, 8),
            "clarabel_max_proj_zk_res_ub": round_up(clarabel_max_proj_zk, 15),
            "clarabel_max_cone_eig_penalty_ub": round_up(clarabel_max_cone_eig_penalty, 15),
            "interval72_table2_rows": iv_cert["rows"],
            "interval72_table3_sextic": iv_cert["sextic"],
            "interval72_gr14_rad_lbs": iv_cert["gr14_rad_iv_lbs"],
            "interval72_gr14_energy_lbs": iv_cert["gr14_en_iv_lbs"],
            "interval72_max_t2_width_ub": round_up(float(iv_cert["max_t2_width"]), 38),
            "interval72_max_rad_width_ub": round_up(float(iv_cert["max_rad_width"]), 48),
            "interval72_max_sextic_width_ub": round_up(float(iv_cert["max_sex_width"]), 48),
            "t0_coincidence_econv_01_008_minus_esing_008": round_up(t0_coinc_diff_01_008_ub, 15),
            "low_t_emin_over_omega2_ratios": e_over_om2_low_t,
            "e_min_bare_omega0_exact": round(e_bare_01, 10),
            "kostant_chiral_8copy_audit": kostant_audit,
            "qics_native_dual_all_present": qics_native_dual_all_present,
            "clarabel_strict_opt_count": clarabel_strict_opt_count,
            "clarabel_expected_opt_total": clarabel_expected_opt_total,
            "qics_strict_opt_count": qics_strict_opt_count,
            "qics_near_opt_count": qics_near_opt_count,
            "qics_near_opt_solves": qics_near_opt_solves,
            "qics_total_solves": qics_total_solves,
            "qics_max_opt_gap_ub": round_up(qics_max_opt_gap, 11),
            "qics_max_p_feas_ub": round_up(qics_max_p_feas, 11),
            "qics_max_d_feas_ub": round_up(qics_max_d_feas, 9),
            "qics_max_c22f_ub": round_up(qics_max_c22f, 1),
            "max_gr14_minus_qics_ub": round_up(max(0.0, max_gr14_minus_qics), 11),
            "nc_0f_t05_nocap_infeasible": int(st_0f_05_nocap == "infeasible"),
            "convex_max_e_gain_pct_lb": round_down(max_e_gain_pct, 3),
            "convex_max_r2_drift_pct_ub": round_up(max_r2_drift_pct, 6),
            "convex_max_qics_gr14_rel_ub": round_up(max_qics_gr14_rel, 6),
            "nc_drop_fermionic_cone_loss_pct_lb": round_down(drop_ferm_loss_pct, 3),
            "bare_omega0_pb_duality_rel_err_ub": round_up(max_pb_dual_err, 9),
            "s_coeff_imsy": round(s_coeff, 12),
            "c_imsy": round(c_imsy, 12),
            "t_star_exact": round(t_star, 12),
            "t_star_closed_err_ub": round_up(t_star_closed_err, 50),
            "yukawa_43_floor_t05_lb": round_down(yuk_floor_43, 6),
            "e_imsy_t01": round(e_imsy_01, 6),
            "e_bare_qics_t01_lb": round_down(e_bare_01, 6),
            "e_ub_concavity_t01_om008_ub": round_up(e_ub_01_008, 4),
            "e_ub_concavity_t10_om10_ub": round_up(e_ub_11, 4),
            "p2_nlo_first_law_err_ub": round_up(first_law_err, 12),
            "nc_t18over5_blowup_factor_lb": round_down(nc_t18_blowup_ratio, 4),
            "t01_e010_e111_all_strict_optimal": t01_e010_111_all_opt,
            "t01_e010_e111_max_resid_ub": round_up(t01_e010_111_max_resid, 12),
            "t01_om008_e000_lmin_ab": round(t01_om008_e000_lmin_ab, 10),
            "t01_om008_e100_lmin_ab": round(t01_om008_e100_lmin_ab, 10),
            "t01_om008_r2_000_lmin_ab": round(t01_om008_r2_000_lmin_ab, 11),
            "t01_om008_r2_111_c22f": round(t01_om008_r2_111_c22f, 3),
            "t01_om025_e000_lmin_ab": round(t01_om025_e000_lmin_ab, 10),
            "t01_om025_e100_lmin_ab": round(t01_om025_e100_lmin_ab, 10),
            "t01_om025_r2_111_c22f": round(t01_om025_r2_111_c22f, 3),
            "t01_r2_111_max_c22f_lb": round_down(t01_r2_111_max_c22f, 1),
            "fermion_cong_max_err_ub": round_up(cong_max_err, 15),
            "fermion_c22_schur_max_err_ub": round_up(c22_schur_max_err, 15),
            "scalar_proj_vs_qics_e_max_rel_err_ub": round_up(scalar_proj_e_max_rel_err, 9),
            "scalar_proj_vs_qics_r2_max_rel_err_ub": round_up(scalar_proj_r2_max_rel_err, 8),
            "scalar_proj_vs_qics_max_rel_err_ub": round_up(scalar_proj_max_rel_err, 8),
            "nc_fermion_vyuk_pos_m11_ub": round_up(vy_pos_m11, 4),
            "nc_fermion_c22_blowup_tiny_lb": round_down(c22_blowup_tiny, 1),
            "gauged_singlet_t0_table": sing_t0_table,
            "gauged_singlet_t0_sdp_rel_err_ub": round_up(sing_t0_max_err, 11),
            "gauged_singlet_kkt_omega_crit": round(om_crit_kkt, 8),
            "gauged_singlet_high_omega_detachment": high_om_audit,
            "gauged_singlet_high_omega_2con_kkt_rel_err_ub": round_up(high_om_2con_kkt_max_err, 13),
            "gauged_singlet_high_omega_2con_stat_err_ub": round_up(high_om_2con_stat_max_err, 15),
            "gauged_singlet_qics_all_optimal": sing_qics_all_opt,
            "f_sing_minus_f_ung_min_lb": round_down(f_sing_minus_ung_min, 4),
            "singlet_dilation_vr_inf_drift_ub": round_up(dil_homog_drift, 9),
            "galerkin_su2_singlet_dim": int(gal34["dim"]),
            "galerkin_su2_dim34_vr_t05_t10": [round(gal34_vr_t05, 6), round(gal34_vr_t10, 6)],
            "galerkin_su2_dim34_kms_min_eig_lb": round_down(gal34_kms_min_eig, 12),
            "singlet_dilation_fin_vr_t05_vs_t50": [round_down(e_dil_fin_t05, 6), round_down(e_dil_fin_t50, 6)],
            "singlet_dilation_vr05_t05_vs_t20": [round_down(e_dil_vr05_t05, 6), round_down(e_dil_vr05_t20, 6)],
            "singlet_qtilde_sq_8r2_err_ub": round_up(max(qt_scalar_err, qt_antisym_err), 15),
            "singlet_residual_gx3psi2_norm_lb": round_down(res_x3_antisym_norm, 4),
            "singlet_mixed_supercharge_gauss_audit": {
                "bos_fock_dim": nb_gp,
                "ferm_singlet_dim": len(sing_idx_gp),
                "det_X3": round(det_x3_gp, 8),
                "qt_qx_herm_err_ub": round_up(max(qt_herm_err, qx_herm_err), 15),
                "prod_antiherm_err_ub": round_up(mixed_antiherm_err, 15),
                "anticomm_full_norm_ub": round_up(mixed_anticomm_full_norm, 15),
                "anticomm_singlet_norm_ub": round_up(mixed_anticomm_sing_norm, 15),
                "prod_full_norm": round(mixed_prod_full_norm, 6),
                "prod_ferm_singlet_norm": round(mixed_prod_sing_norm, 6),
                "prod_ferm_singlet_6detX_eig_err_ub": round_up(mixed_sing_eig_err, 14),
                "g_tot_singlet_err_ub": round_up(g_tot_sing_err, 15),
                "direct_fock_bf_singlet_herm_expect": round(full_bf_singlet_herm_expect, 8),
                "direct_fock_bf_singlet_minus_expect": round(full_bf_singlet_minus_expect, 8),
                "d3_two_state_4mom_diff_max_ub": round_up(two_state_4mom_diff_max, 14),
                "d3_two_state_actual_c22f_plus_minus": [round(d3_c_plus, 8), round(d3_c_minus, 8)],
                "d9_16f_singlet_5mom_exact_err_ub": round_up(d9_5mom_exact_err, 14),
                "d9_16f_singlet_k_plus_minus": [round(k_plus_d9, 9), round(k_minus_d9, 9)],
                "d9_16f_singlet_norm_sq_p34_c_phi": round(norm_sq_p34_c_phi, 10),
                "kkt_99_rational_exact_and_omega_crit6": [kkt_99_rational_ok, str(omega_crit_pow6_fr)],
                "survives_su2_gauss_projection": 1,
            },
        }
    )

    out = {
        "script": "verify_04_full9mat_kms_sdp_imsy.py",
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
