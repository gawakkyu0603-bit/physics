"""Optional numerical search. Only check.py is needed for the proof."""
import numpy as np
import scipy.sparse as sp
from scipy.interpolate import BSpline
from scipy.sparse.linalg import spsolve
import json
from pathlib import Path
from scipy.optimize import minimize
PREC = 10 ** 8
COEFF = 3 * 10 ** 14

def axis(edges):
    T = np.r_[np.repeat(edges[0], 3), edges, np.repeat(edges[-1], 3)]
    n = len(T) - 4
    a, w = np.polynomial.legendre.leggauss(4)
    dx = np.diff(edges)
    x = (edges[:-1, None] + dx[:, None] * (a + 1) / 2).ravel()
    w = (dx[:, None] * w / 2).ravel()
    f = BSpline(T, np.eye(n), 3)
    mats = []
    for k in range(3):
        v = sp.csr_matrix(f(x, k))
        mats.append(v.T @ sp.diags(w) @ v)
    return (np.array([T[1:-3], T[2:-2], T[3:-1]]).mean(0), mats)

def upper(A=0.125, s=0.536, q=2.9, N=40, K=15):
    t = np.arange(N + 1) / N
    x = np.sin(t * np.pi / 2)
    y = np.cos(t * np.pi / 2)
    x[0] = 0
    y[-1] = 0
    f = np.sum(np.diff(x) * y[1:])
    b = np.sqrt(A / (4 * q * f))
    a = b * q
    X = np.r_[x * a, a + np.geomspace(1 / N ** 1.4, 2.8, K)]
    Y = np.r_[np.linspace(-1, s - b, 2)[:1], s - b - (s - b + 1) * np.geomspace(1 / N ** 1.5, 1, max(2, K - 1), endpoint=False)[::-1], s - b * y, s + b * y[-2::-1], s + b + (1 - s - b) * np.geomspace(1 / N ** 1.5, 1, K)]
    Xi, Yi = (np.rint(X * PREC).astype(int), np.rint(Y * PREC).astype(int))
    X, Y = (Xi / PREC, Yi / PREC)
    XS, M = axis(X)
    YS, U = axis(Y)
    mat = sum(((1 if i != 1 else 2) * sp.kron(M[i], U[2 - i]) for i in range(3)))
    nx, ny = (len(XS), len(YS))
    sym = sp.eye(nx, format='lil')
    sym[1, 1] = 0
    sym[1, 0] = 1
    reduce = sp.kron(sym.tocsr(), sp.eye(ny)).tocsc()
    mask = np.zeros((nx, ny), bool)
    for i in range(N - 1):
        lo, hi = [np.argmin(np.abs(Y - j)) for j in [s - b * y[i + 1], s + b * y[i + 1]]]
        mask[i:i + 4, lo:hi + 3] = True
    free = ~mask
    free[-2:, :] = False
    free[:, :2] = False
    free[:, -2:] = False
    free[1, :] = False
    F = sp.hstack([sp.eye(nx * ny, format='csr')[:, free.ravel()], sp.csr_matrix(mask.ravel()[:, None])])
    G = reduce @ F
    rhs = (mask * (YS - s)).ravel()
    B = G.T @ mat @ G
    u = rhs + G @ spsolve(B, -G.T @ (mat @ rhs))
    line = u[:ny]
    ker = np.array([u @ sp.kron(M[i], U[2 - i]) @ u * 2 for i in range(3)]) * np.array([1, 2, 1])
    slope = line @ U[2] @ line / (2 * b * y[1])
    print(np.round([a, b, u @ mat @ u * 2, *ker, slope], 5))
    coeff = np.rint(u * COEFF).astype(np.int64).reshape((nx, ny))
    off = coeff[0, ny // 2] - int(np.round(YS[ny // 2] * COEFF))
    for i, j in zip(*np.where(mask)):
        coeff[i, j] = off + int(np.round(YS[j] * COEFF))
    return dict(X=Xi.tolist(), Y=Yi.tolist(), N=N, J=int(np.argmin(np.abs(Y - s))), offset=int(off), C=coeff.tolist())

def coeff(L, N):
    k = np.pi * np.arange(1, N + 1)
    a = k * L / 2
    b = 1.4142
    d = (0.5 + 0.25 * a) / (1.5 + b)
    R = 0.75 * a - d / 2 + a * a / 6 + d / (2 * a) - d * b / 2
    return (k, np.diag(k * k * (1 + R)) - 6 * np.outer(np.cos(k), np.cos(k)))

def mat(h, k):
    cv = np.cos(h * k)
    sv = np.sinc(h * k / np.pi)
    b = np.array([cv, sv - cv, h * sv + (1 - h) * cv / 2])
    m = np.array([2 / (1 - h), 6 / h, 24 / (1 - h) ** 3])
    v = np.cos(k)
    v[0] = 0
    b[0] -= (3 * h * h - 1) / 2 * v
    b[1] += h * h * v
    b[2] -= ((h * h * h - h) / 2 + (1 - h) * (3 * h * h - 1) / 4) * v
    return (b, m)

def bound(L, lam=45, N=8):
    k, W = coeff(L, N)
    h = np.r_[1e-07, np.linspace(0.002, 0.6, 300)]
    b, m = mat(h[:, None], np.r_[0, k])
    m = m[:, :, 0]
    P = np.linalg.inv(np.linalg.cholesky(W).T)
    b[:, :, 1:] = b[:, :, 1:] @ P
    W = np.eye(N)

    def val(t):
        y = b @ np.r_[1, t]
        z = ((m * y * y).sum(axis=0) - t @ W @ t - 2 * lam * h) * L
        return (z, 2 * L * (((m * y)[:, :, None] * b[:, :, 1:]).sum(axis=0) - W @ t))

    def fun(u):
        return -u[-1]

    def jac(u):
        return np.r_[np.zeros(N), -1]

    def constraints(u):
        return val(u[:-1])[0] - u[-1]

    def deriv(u):
        return np.c_[val(u[:-1])[1], -np.ones(len(h))]
    res = minimize(fun, np.zeros(N + 1), method='SLSQP', jac=jac, constraints={'type': 'ineq', 'fun': constraints, 'jac': deriv}, options={'ftol': 1e-09, 'maxiter': 80})
    return (P @ res.x[:-1], min(val(res.x[:-1])[0]), h[np.argmin(val(res.x[:-1])[0])])

def rows(N=5):
    left = 125
    rows = []
    h = np.r_[1e-07, np.linspace(0.0005, 0.95, 1900)]
    b, m = mat(h[:, None], np.r_[0, np.pi * np.arange(1, N + 1)])
    m = m[:, :, 0]
    while left < 7000:

        def test(right):
            L = (left + right) / 2000
            best = -100
            for lam in [45] if L >= 0.75 else [45, 46, 48, 50, 52, 54, 56, 58, 60, 63, 66, 69, 72, 76, 80, 85, 90, 100, 110, 120] if L < 0.62 else [45, 46, 47, 48, 50]:
                t, val, _ = bound(L, lam, N)
                ti = np.rint(t * 10 ** 6).astype(int)
                t = ti / 1000000.0
                v = min((m * (b @ np.r_[1, t]) ** 2).sum(axis=0) - 2 * lam * h)
                cost = min((L1 * (v - t @ coeff(L1, N)[1] @ t) for L1 in [left / 1000, right / 1000])) + 0.125 * lam
                if cost > best:
                    best = cost
                    row = [left, right, lam, *ti.tolist()]
            return (best, row)
        a = left
        b1 = left + max(100, left)
        while b1 - a > 1:
            mid = (a + b1) // 2
            score, row = test(mid)
            if score >= 12.535:
                a = mid
            else:
                b1 = mid
        score, row = test(a)
        assert a > left and score > 12.53, (left, a, score)
        print(row, round(score, 4))
        rows.append(row)
        left = a
    return rows
if __name__ == '__main__':
    output = Path(__file__).with_name('candidate.json')
    data = dict(upper=upper(), lower=rows())
    output.write_text(json.dumps(data, separators=(',', ':')) + '\n', encoding='utf-8')
    print('Optional search output', output)
