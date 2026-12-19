"""Independent rational audit of the PC-273 closed radius 1/75.
SPDX-License-Identifier: Apache-2.0

Python 3.9+, standard library. No external files are required. The physical
sites in order are those of PC-273 #943. The partition is from #2632.
Coordinates here are direct differentials, using the real and imaginary
parts of sqrt(w_s) times each entry as independent rational coordinates.
We eliminate one row per group instead of building the weighted adjoint.
"""

from fractions import Fraction as Q
from itertools import combinations
from math import ceil

# x, y, u, v for A=x+iy and B=u+iv, then the three entries of 100 d.
TABLE = [
    (-1, -1,  0, -2, 512, 100, 117),
    ( 3,  1, -1,  0, 130, 167, 125),
    (-2,  3,  3,  3, 460, 482, 334),
    (-3, -2,  1, -2, 300, 350, 116),
    (-3,  1,  0,  2, 123, 188, 193),
    ( 3,  3, -2, -3, 408, 531, 319),
    ( 1, -1,  0,  1, 141, 132, 100),
    (-2,  3,  1,  1, 128, 100, 231),
    ( 0, -1,  2,  1, 100, 100, 100),
    (-3,  1, -3, -3, 570, 550, 324),
    ( 0, -3, -1,  2, 100, 153, 329),
]
GROUP = list(map(int, "01221220110"))
P_COST = [[Q(x, 1000) for x in row] for row in ((145, 162, 53), (302, 285, 53))]
SITES, COLS, AXES = range(11), range(3), range(4)
PAIRS = list(combinations(COLS, 2))
R0, P0, T0, B0 = map(Q, (".862", "7.05", "13.76", "9.87"))
C, OMEGA, K, RADIUS = map(Q, ("1.26", "1.02", "2.43", ".197"))
DELTA, EPS = Q(1, 75), Q(17, 150)
ALPHA, BETA = Q(".817"), Q("1.009")


def dot(a, b):
    return sum((x*y for x, y in zip(a, b) if x and y), Q(0))


def transpose(a):
    return list(zip(*a))


def matmul(a, b):
    bt = transpose(b)
    return [[dot(x, y) for y in bt] for x in a]


def sandwich(a, m):
    return matmul(matmul(a, m), transpose(a))


def identity(n):
    return [[Q(int(i == j)) for j in range(n)] for i in range(n)]


def inverse(a):
    n = len(a)
    m = [[Q(t) for t in row] + unit for row, unit in zip(a, identity(n))]
    for i in range(n):
        j = next(j for j in range(i, n) if m[j][i])
        m[i], m[j] = m[j], m[i]
        m[i] = [x/m[i][i] for x in m[i]]
        for j in range(n):
            if i != j and m[j][i]:
                m[j] = [x-m[j][i]*y for x, y in zip(m[j], m[i])]
    inv = [row[n:] for row in m]
    assert matmul(a, inv) == identity(n)
    return inv


def check_spd(name, scale, a, b):
    m = [[scale*x-y for x, y in zip(r, s)] for r, s in zip(a, b)]
    assert m == [list(row) for row in transpose(m)]
    n = len(m)
    for k in range(n):
        assert m[k][k] > 0, (name, k)
        for i in range(k+1, n):
            if m[i][k]:
                f = m[i][k]/m[k][k]
                for j in range(k+1, n):
                    m[i][j] -= f*m[k][j]
    print(f"{name}: {n} positive rational pivots")


def data():
    h = [[x*x+y*y, u*u+v*v, x*u+y*v, x*v-y*u] for x, y, u, v, *_ in TABLE]
    d = [[Q(t, 100) for t in row[4:]] for row in TABLE]
    assert min(map(min, d)) >= 1
    assert all(max(a, b) <= 18 for a, b, *_ in h)
    # Solve for all 11 weights and the four common means at once.
    eq = []
    for j in COLS:
        eq.append([int(i == j) for i in GROUP] + [0]*4)
    for j in COLS:
        for a in AXES:
            eq.append([h[s][a] if GROUP[s] == j else 0 for s in SITES]
                      + [-int(a == b) for b in AXES])
    sol = [sum(row[:3]) for row in inverse(eq)]
    w, lam = sol[:11], sol[11:]
    assert min(w) > 0
    assert [dot(row, sol) for row in eq] == [1]*3 + [0]*12
    b = [[t-m for t, m in zip(row, lam)] for row in h]
    print(f"15 moment equations: minimum positive site weight {min(w)}")
    return h, d, w, b


def basis():
    # Sparse Gaussian integers (real, imaginary) give an unnormalized
    # trace-free Hermitian basis. Include the metric in all norm tests.
    f = [{(j, j): (1, 0), (j+1, j+1): (-1, 0)} for j in (0, 1)]
    for j, k in PAIRS:
        f.append({(j, k): (1, 0), (k, j): (1, 0)})
        f.append({(j, k): (0, 1), (k, j): (0, -1)})
    return f


def entry(f, j, k):
    return f.get((j, k), (0, 0))


def metric(fs):
    flat = [[t for j in COLS for k in COLS for t in entry(f, j, k)] for f in fs]
    e = matmul(flat, transpose(flat))
    return [[e[i % 8][j % 8] if i//8 == j//8 else 0 for j in range(32)]
            for i in range(32)]


def horizontal(fs, d, w, b):
    # Coordinates place 1 or i at site s and its negative at the final
    # site of the same group. Thus X*Z vanishes identically.
    differential, trace, vars_ = [], [], []
    for j in COLS:
        *free, last = [s for s in SITES if GROUP[s] == j]
        for k in COLS:
            for plane in (0, 1):
                for s in free:
                    vec = [2*(b[s][a]-b[last][a]) for a in AXES]
                    differential.append([x*entry(f, j, k)[plane] for x in vec for f in fs])
                    trace.append(vec if j == k and not plane else [0]*4)
                    vars_.append((s, last, k, plane))
    assert len(vars_) == 48
    cost = [[((d[s][k]/w[s] if s == t else 0) + d[l][k]/w[l])
             if (l, k, p) == (m, q, u) else 0 for t, m, q, u in vars_]
            for s, l, k, p in vars_]
    inv = inverse(cost)
    return sandwich(transpose(differential), inv), sandwich(transpose(trace), inv)


def physical(fs, w):
    # Evaluate P on 132 independent real directions by the product rule.
    # J=S* BX + (AX)* T. For Hermitian Y, its contractions with the two
    # Hermitian parts of J are Re tr(Y J) and Im tr(Y J).
    columns, invcost = [], []
    for s, (x, y, u, v, *_d) in enumerate(TABLE):
        j = GROUP[s]
        for k in COLS:
            for channel in (0, 1):
                for a, b in ((1, 0), (0, 1)):
                    col = [0]*32
                    for i, f in enumerate(fs):
                        c, h = entry(f, j, k)
                        if channel == 0:
                            # 2 Re[conj(Y_jk) conj(A_s) (a+ib)]
                            col[i] = 2*(c*(x*a+y*b)+h*(x*b-y*a))
                            # J_kj = (a-ib) B_s
                            re, im = a*u+b*v, a*v-b*u
                        else:
                            col[8+i] = 2*(c*(u*a+v*b)+h*(u*b-v*a))
                            # J_jk = conj(A_s) (a+ib), contracted with Y_kj
                            re, im = x*a+y*b, x*b-y*a
                            h = -h
                        col[16+i] = c*re-h*im
                        col[24+i] = c*im+h*re
                    columns.append(col)
                    invcost.append(w[s]/P_COST[channel][k])
    assert len(columns) == 132
    return matmul(transpose(columns),
                  [[value*x for x in col] for value, col in zip(invcost, columns)])


def row_tests(fs, inv, h, d, b):
    # For an arbitrary Hermitian input use nine coordinates: its three
    # diagonal entries, then the real and imaginary parts above the diagonal.
    coords = [{(j, j): (1, 0)} for j in COLS] + fs[2:]
    tests = []
    for s in SITES:
        rows = []
        for z in coords:
            pairings = [sum(dot(entry(z, j, k), entry(f, j, k))
                            for j in COLS for k in COLS) for f in fs]
            rows.append([x*y for x in b[s] for y in pairings])
        q = sandwich(rows, inv)
        # Exclude ALL mixed terms involving off-diagonal coordinates.
        assert all(q[i][j] == 0 for i in range(3, 9) for j in range(9) if i != j)
        n = [row[:3] for row in q[:3]]
        for p, (j, k) in enumerate(PAIRS):
            a = 3+2*p
            assert q[a][a] == q[a+1][a+1]
            # For rank one, |z_jk|^2 = z_jj z_kk. The coefficient in
            # p^T N p is split across two symmetric entries.
            n[j][k] += q[a][a]/2
            n[k][j] += q[a][a]/2
        penalty = R0*(ALPHA*C+DELTA*OMEGA*(h[s][0]+h[s][1])/(2*RADIUS))
        budget = [K*t-penalty for t in d[s]]
        assert min(budget) > 0
        for j in COLS:
            for k in range(j, 3):
                residual = budget[j]*budget[k]-n[j][k]
                assert residual > Q(1, 40), (s, j, k)
                tests.append((residual, s+1, j, k))
    gap, s, j, k = min(tests)
    lower = Q(ceil(10**7*gap)-1, 10**7)
    print(f"{len(tests)} strict coefficient tests: smallest absolute gap "
          f"at site {s}, zero-based columns {j},{k} exceeds {lower}")


def scalar_tests(h, b, d):
    r = RADIUS
    assert (EPS/DELTA-DELTA) > 0 and (EPS/DELTA-DELTA)**2 > 4*18
    assert 1+r*r < OMEGA**2
    assert sum(map(sum, P_COST)) == 1 and min(map(min, P_COST)) > 0
    assert 1+max(map(sum, transpose(P_COST)))*r*r < BETA**2
    assert ALPHA**2 > Q(2, 3)
    assert all(dot(b[s], b[s]) < (B0*min(d[s]))**2 for s in SITES)
    assert (T0*r+B0*r*r)/3+2*EPS < C
    bound = P0*BETA*DELTA+K*r*r+3*R0*DELTA*OMEGA*(r+DELTA*OMEGA)
    assert bound < r
    print(f"Ball bound {bound} < {r}, margin {r-bound}")
    sub = [[1]+h[s] for s in (2, 5, 6, 8, 9)]
    mu = max(sum(map(abs, row)) for row in inverse(sub))
    assert 4*EPS*mu < 1
    print(f"Five independent columns on rows 3,6,7,9,10: inverse infinity norm {mu}")


def run():
    if not __debug__:
        raise RuntimeError("Run without -O or -OO to enable every assertion.")
    h, d, w, b = data()
    fs = basis()
    g, t = horizontal(fs, d, w, b)
    p = physical(fs, w)
    check_spd("Right inverse", R0**2, g, metric(fs))
    check_spd("Physical derivative", P0**2, g, p)
    check_spd("Linear trace", T0**2, identity(4), t)
    row_tests(fs, inverse(g), h, d, b)
    scalar_tests(h, b, d)


if __name__ == "__main__":
    run()
