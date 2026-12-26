"""Exact arithmetic certificate. Requires only Python 3.10+ and NumPy."""
from fractions import Fraction as F
from math import comb as C, lcm
import numpy as np


N = 20
M = 8
R = F(2)
EPS = F(1, 500)
DW, DV, DB = N, N, 3*N + 2*M + 4


def require(cond):
    if not cond:
        raise ArithmeticError("certificate failed")


def poly(*coefs):
    return np.array(coefs, dtype=object)


def product(*polys):
    p = poly(1)
    for q in polys:
        p = np.convolve(p, q)
    return p


def add(p, q):
    out = np.zeros(max(len(p), len(q)), dtype=object)
    out[:len(p)] += p
    out[:len(q)] += q
    return out


def cheb(first):
    result = [poly(1), poly(0, first)]
    for _ in range(2, 2*N+1):
        result.append(add(product(poly(0, 2), result[-1]), -result[-2]))
    return result


T, U = cheb(1), cheb(2)


def projected(j, ell):
    """Cosine coefficient of angular frequency 2*ell, in powers of w."""
    out = np.zeros(DW+1, dtype=object)
    for h in range(ell, j+1):
        p = F((-1)**(j-h)*C(2*j, j-h)*C(2*j+2*h, 2*j), 4**j)
        for i in range(ell, h+1):
            moment = sum(F((-1)**k*C(i, k), 2*(h-i+k)+1) for k in range(i+1))
            weight = p*C(2*h, 2*i)*moment*F(2*C(2*i, i-ell), 4**i)
            for k in range(h-i+1):
                out[i+k] += weight*(-1)**k*C(h-i, k)
    return out


def angular():
    """Return P_l and H_l for L_l=s(P_l-H_l)+G H_l."""
    P = np.zeros((N, DB+1, DV+1), dtype=object)
    H = np.zeros_like(P)
    for ell in range(1, N+1):
        p, h = P[ell-1], H[ell-1]
        def term(target, factor, b, v):
            target[:len(b), :len(v)] += np.outer(b, v)*factor
        a = U[2*ell-1]
        require(a[0] == 0)
        term(h, 1, a[1:], poly(0, 1))
        term(h, -1, a, poly(1))
        term(p, F(1, ell), product(U[ell-1], add(poly(1), U[2*ell-2])), T[ell])
        term(p, F(-1, ell), product(U[ell-1], a), T[ell-1])
        for k in range(1, ell):
            m = product(a, U[k-1])
            term(p, F(-2, k), m, product(poly(0, 1), T[k]))
            term(p, F(2, k), product(poly(0, 1), m), T[k])
    return P, H


def bernstein(n, left, right):
    """Map power coefficients to degree-n Bernstein on [left,right]."""
    return np.array([[sum(F(C(k, i)*C(j, i), C(n, i))*left**(j-i)*(right-left)**i
                          for i in range(min(j, k)+1)) for j in range(n+1)]
                     for k in range(n+1)], dtype=object)


def integers(a):
    d = lcm(*(x.denominator for x in a.flat))
    return d, np.array([x.numerator*(d//x.denominator) for x in a.flat],
                       dtype=object).reshape(a.shape)


def angular_bounds(P, H):
    # d[k] is minus the coefficient of b^(2k) in sqrt(1-b^2).
    d = [F(C(2*k, k), 4**k*(2*k-1)) for k in range(1, M+1)]
    s, G = np.zeros(DB+1, dtype=object), np.zeros(DB+1, dtype=object)
    s[0], G[0] = 1, 1
    for k in range(1, M+1):
        s[2*k], G[2*k] = -d[k-1], d[k-1]/(2*k-1)
    den, (p, h) = integers(np.stack([P, H]))
    du, (sv, gv, serror, gerror) = integers(np.stack([
        s, G, np.eye(1, DB+1, 2*M+2, dtype=object)[0]*(-sum(s)),
        np.eye(1, DB+1, 2*M+2, dtype=object)[0]*(F(11, 7)-sum(G))]))
    def times(a, f):
        out = np.zeros_like(a)
        for k, c in enumerate(f):
            if c:
                require(not np.any(a[:, DB+1-k:]))
                out[:, k:] += a[:, :DB+1-k]*c
        return out
    base = times(p-h, sv) + times(h, gv)
    return den*du, (base, times(p-h, serror), times(h, gerror))


def multiplier(j):
    return F((4*j+1)**2, 1)*R**(-2*j)/(2*j+1+2*j*R**(-4*j-1))


def prefixes(P, H):
    # The six extra rows encode the reference, three correction terms and the gap.
    B = bernstein(DW, 0, 1)
    A = np.zeros((N, DW+1), dtype=object)
    rows = []
    for j in range(1, N+1):
        for ell in range(1, j+1):
            A[ell-1] += projected(j, ell)*multiplier(j)/multiplier(1)
        top = np.sum(A, axis=1)
        ref = sum(top*np.sum(P[:, 0], axis=1))
        slope = -sum(top*np.sum(P[:, 1], axis=1))
        kappa = F(22, 7)*sum(top*range(1, N+1))-F(2, 5)*ref-slope
        require(ref > 0)
        g = F(2, 5) if j >= 3 else F(0)
        extra = np.array([ref*B[:, 0], -(slope+kappa)*B[:, 1],
                          (1+g)*kappa*B[:, 2], -g*kappa*B[:, 3],
                          -EPS*B[:, 0], EPS*B[:, 1]], dtype=object)
        rows.append(np.vstack([-A@B.T, extra]).T)
    return integers(np.vstack(rows))


def certify(L, D, rows, left, right):
    _, B = integers(bernstein(DB, left, right))
    _, V = integers(bernstein(DV, -1, 1))
    def trans(a):
        return (B @ a @ V.T).reshape(len(a), -1)
    l, se, ge = map(trans, L)
    b0, b1, b2, b3, b4 = B[:, :5].T
    v0, v1 = V[:, :2].T
    one = np.outer(b0, v0)
    bvb = np.outer(b1, v1)-np.outer(b2, v0)
    cubic = np.outer(b3, v1)-np.outer(b4, v0)
    quintic = np.outer(B[:, 5], v1)-np.outer(B[:, 6], v0)
    extra = np.stack([one, bvb, bvb-cubic, bvb-2*cubic+quintic,
                      2*one-np.outer(b0, v1)+np.outer(b2, v0), one])
    base = rows @ np.vstack([l, extra.reshape(6, -1)*D])
    es = rows[:, :N] @ se
    eg = rows[:, :N] @ ge
    lower = base + np.minimum(0, es) + np.minimum(0, eg)
    negative = np.argwhere(lower < 0)
    print("b interval", left, right, "tested", lower.size, "negative", len(negative), flush=True)
    if len(negative):
        for i, k in negative[:4]:
            print("failed j,w,b,v", i//(DW+1)+1, i%(DW+1), k//(DV+1), k%(DV+1))
    require(len(negative) == 0)


def main():
    P, H = angular()
    require(projected(1, 1)[1] == F(1, 2))
    require(P[0, 0, 1] == H[0, 0, 1] == 2)
    print("N, M, R0, epsilon", N, M, R, EPS, flush=True)
    _, rows = prefixes(P, H)
    D, L = angular_bounds(P, H)
    for left, right in [(-1, 0), (0, 1)]:
        certify(L, D, rows, left, right)
    j = N+1
    ratio = R**(-2)*F(j+1, j)**4*F(4*j+5, 4*j+1)**2
    first = 220*j**4*F((4*j+1)**2, 2*j+1)*R**(-2*j)/multiplier(1)
    require(ratio < 1 and first/(1-ratio) < EPS)
    print("tail upper bound", first/(1-ratio), "<", EPS)
    print("PASS")


if __name__ == "__main__":
    main()
