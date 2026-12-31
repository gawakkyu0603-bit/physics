"""PC-91630. Verify a two-sided bound using Gradina's public integer data.

Python 3.11+, NumPy, SciPy. No external programs or network access.
Pass the certificate path if it is outside the current directory.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import factorial
from pathlib import Path
import gzip
import hashlib
import os
import sys

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(key, "2")
import numpy as np
import scipy.linalg as la

DIGEST = "15d0e34e0cb90b5d5e18d494ee19b5db23cf20f23e6734aa66eb4c2b46a96598"
S = 4096
GAMMA = 390000
N = 3139


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def read_data(path):
    data = Path(path).read_bytes()
    require(hashlib.sha256(data).hexdigest() == DIGEST, "Gradina certificate SHA-256")
    values, terms = [], []
    for line in gzip.decompress(data).decode("ascii").splitlines():
        if not line.startswith("["):
            continue
        row = list(map(int, line[1:-1].split(",")))
        if row[0] == 1:
            values.extend(row[1:])
        elif row[0] == 2:
            terms.append(row[1:])
        else:
            require(row == [27, 3, 12, 21, 5, 274636, 14075], "header")
    require((len(values), len(terms)) == (274636, 14075), "lengths")
    require(max(map(abs, values)) < 2**25, "Gram range")
    require(max(abs(t[-1]) for t in terms) < 2**29, "multiplier range")
    require(max(abs(x) for t in terms for x in t[:-1]) < 32, "indices")
    return values, np.asarray(terms, dtype=np.int64)


def key(x):
    require(np.max(np.abs(x)) < 32, "exponent range")
    return x @ (64**np.arange(8, -1, -1, dtype=np.int64))


C = np.zeros((27, 9), dtype=np.int64)
C[0, 0], C[9, 0] = 2, -1
C[1:9, 1:] = np.eye(8, dtype=np.int64)
for j in range(1, 5):
    C[9+j] = -C[j]-C[9-j]
C[14:] = C[13:0:-1]
T = C[::2][:9].copy()
T[0, 0] = 1
group = np.stack([s*np.linalg.matrix_power(T, k) for k in range(9) for s in (1, -1)])
b1 = np.concatenate((C[:14]-C[0], C[0]-C[1:14]))
triples = list(combinations_with_replacement(range(27), 3))
b3 = np.unique(b1[np.array(triples)].sum(axis=1), axis=0)
require(len(b3) == N and np.max(np.abs(b3)) <= 9, "B3")
b = key(b3)
f = key(b1)
labels, first, index, count = np.unique(
    (f[:, None]+b[None, :]).ravel(), return_index=True, return_inverse=True, return_counts=True)
index = index.ravel()


def gram(values):
    # Integer ordered-pair label, minimized over the action and transposition.
    perms = np.searchsorted(b, key(b3 @ group))
    require(np.array_equal(b3[perms], b3 @ group), "orbit permutations")
    tag = np.full((N, N), N*N, dtype=np.int32)
    for p in perms.astype(np.int32):
        np.minimum(tag, p[:, None]*N+p[None, :], out=tag)
    np.minimum(tag, tag.T, out=tag)
    roots = tag.ravel() == np.arange(N*N, dtype=np.int32)
    require(roots.sum() == len(values) and roots[tag].all(), "orbit representatives")
    lut = np.empty(N*N, dtype=np.int64)
    lut[roots] = values
    return lut[tag]


def multipliers(terms):
    shift = np.repeat(2**np.arange(9), 2)
    ell = np.abs((terms[:, 0, None]*shift[None, :]+13) % 27-13)
    freq = terms[:, 1:10] @ group
    require(ell.min() >= 1 and np.max(np.abs(freq)) <= 20, "multiplier exponents")
    terms_key = key(freq).T
    pos = np.searchsorted(labels, terms_key)
    require(np.array_equal(labels[pos], terms_key), "split support")
    g = np.zeros((13, len(labels)), dtype=np.int64)
    np.add.at(g, (ell-1, pos), terms[:, -1, None])
    return g


def check_residual(q, g):
    # Aggregate the Gram form first. All products lie in B3-B3.
    diff = (b[None, :]-b[:, None]).ravel()
    order, inv = np.unique(diff, return_inverse=True)
    r = np.zeros(len(order), dtype=np.int64)
    np.add.at(r, inv.ravel(), q.ravel())
    r[np.searchsorted(order, 0)] += 21
    for ell, a in enumerate(g, 1):
        use = a != 0
        dif = key(np.roll(C, -ell, axis=0)-C)
        target = labels[use, None]+dif[None, :]
        ix = np.searchsorted(order, target)
        require(np.array_equal(order[ix], target), "product support")
        np.add.at(r, ix, a[use, None])
    norm = int(np.abs(r).sum())
    require(norm < 150*S, "residual")
    print("Residual l1 times 4096 =", norm, flush=True)


def split(g, q):
    # Heuristic search only. Each multiplier is a sum over f+b.
    a = (g[:, index]/count[index]/S).reshape(-1, N)
    h = la.cho_factor(q/S-8.5*np.eye(N))
    for j in range(28):
        u = la.cho_solve(h, a.T).T
        s = a @ u.T
        largest = la.eigvalsh(s)[-1]
        grad = np.linalg.matrix_power(s/largest, 6 if j < 12 else 16) @ u
        for row in grad.reshape(13, -1):
            mean = np.bincount(index, weights=row)/count
            row -= mean[index]
        step = 4 if j == 0 else 8 if j < 5 else 4 if j < 12 else 1.1
        a -= step*grad
    require(np.isfinite(a).all() and np.abs(a).max() < 2**16, "floating proposal")
    # Repair one coefficient in each fibre and verify all 13 identities.
    z = np.rint(S*a).astype(np.int64)
    for k, row in enumerate(z.reshape(13, -1)):
        residual = g[k].copy()
        np.add.at(residual, index, -row)
        row[first] += residual
        check = np.zeros_like(residual)
        np.add.at(check, index, row)
        require(np.array_equal(check, g[k]), "exact splitting identity")
    require(np.max(np.abs(z)) < 2**28, "split coefficients")
    print("All 13 multiplier splittings verified.", flush=True)
    return z


def positive(q, z):
    size = N+351
    # 2^20 times the block form. Integer arithmetic after rounding L.
    w = np.zeros((size, size), dtype=np.int64)
    w[:N, :N] = 256*q
    w[np.arange(N), np.arange(N)] -= 17*2**19
    w[N:, :N] = z
    w[:N, N:] = z.T
    w[N:, N:] = np.eye(351, dtype=np.int64)*(16*GAMMA)
    require(np.array_equal(w, w.T) and np.max(np.abs(w)) < 2**31, "block form")
    w.flat[::size+1] -= 2**16
    require(np.max(np.abs(w)) < 2**31, "shifted block range")
    l = la.cholesky(w/2**20, lower=True)
    require(np.isfinite(l).all() and np.abs(l).max() < 40, "factor proposal")
    a = np.ascontiguousarray(np.rint(l*2**22), dtype=np.int64)
    require(np.abs(a).max() < 2**28 and not np.triu(a, 1).any(), "factor range")
    sq = np.sum((a >> 10)**2, axis=1)
    require(sq.max() < 2**36, "coarse row bound")
    require(np.sum(a*a, axis=1).max() < 2**57, "row norm")
    sums = np.zeros(size, dtype=np.int64)
    for start in range(0, size, 96):
        stop = min(size, start+96)
        # Products use only the overlapping nonzero columns.
        dot = np.einsum("ik,jk->ij", a[start:stop, :stop], a[:stop, :stop])
        e = np.abs((w[start:stop, :stop] << 24)-dot)
        require(e.max() < 2**44, "entry error")
        sums[start:stop] += e.sum(axis=1)
        sums[:start] += e[:, :start].sum(axis=0)
    require(sums.max() < 2**40, "row error")
    print("Block size =", size, "max row error < 1/16", flush=True)
    r2_bound = 4*(F(17, 2)*N-150)/(len(f)*GAMMA)
    square = 2*r2_bound/(27**3*26)
    require(square == 8*(F(17, 2)*N-150)/(27**4*26*GAMMA), "normalization")
    require(square > F(19846, 10**8)**2, "lower bound")
    print("Lower square >", square)


def upper():
    # Reciprocal arctangent series and rational complex exponential.
    def atan(n):
        return sum(F((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(18))
    pi = F(3141592653589793, 10**15)
    require(abs(pi-16*atan(5)+4*atan(239))+F(20, 37*5**37) < F(1, 10**15), "pi")
    turns = [-8326591257, 7345582579, 5388667410, 9020702384, 7366741638,
             5956398479, 2242383277, 4230580409, 408724503]
    den = 10**10
    phase = [F(int(v) % den, den) for v in C @ np.array(turns, dtype=np.int64)]
    err = F(1, 10**15)+F(4**33, factorial(33))
    worst = 0
    for j in range(14):
        re, im = 0, 0
        for k in range(27):
            x = 2*pi*((phase[k]+F(j*k, 27)+F(1, 2)) % 1-F(1, 2))
            a, b = F(1), F(0)
            for r in range(32, 0, -1):
                a, b = 1-x*b/r, x*a/r
            re += a
            im += b
        worst = max(worst, abs((re*re+im*im)/729-F(1, 27)))
    require(worst+3*err < F(1261652, 10**9), "upper bound")
    print("Upper < 0.001261652")


if __name__ == "__main__":
    upper()
    values, terms = read_data(sys.argv[1] if len(sys.argv) > 1 else "b27_psatz_cert.gp.gz")
    q = gram(values)
    g = multipliers(terms)
    check_residual(q, g)
    positive(q, split(g, q))
    print("0.00019846 < infimum < 0.001261652")
