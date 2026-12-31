"""Exact finite checks for PC-91596. Run with Python 3.9+, no packages.

These tests check algebra and conditioning conventions. They do not
decide the asymptotic statement from finitely many examples.
"""
from fractions import Fraction as R
from itertools import combinations

if not __debug__:
    raise RuntimeError("run without -O")


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def trans(A):
    return list(zip(*A))


def mv(A, x):
    return [dot(row, x) for row in A]


def solve(A, b):
    """Gauss-Jordan elimination over the rationals."""
    C = [[R(t) for t in row] + [R(v)] for row, v in zip(A, b)]
    n = len(C)
    for i in range(n):
        k = next(j for j in range(i, n) if C[j][i])
        C[i], C[k] = C[k], C[i]
        C[i] = [v / C[i][i] for v in C[i]]
        for j in range(n):
            if i != j:
                C[j] = [a - C[j][i] * b for a, b in zip(C[j], C[i])]
    return [row[-1] for row in C]


def moments(A, b):
    """A is minus the transient generator, b the target exit rates."""
    p = solve(A, b)
    m = solve(A, p)
    return p, m, solve(A, [2 * t for t in m])


def energy(A, alpha):
    """Use the uniformized snapshots g=(I-A/d)^n b.

    They are Poisson expansion coefficients of the continuous densities.
    At each snapshot the same energy identity, reversed mass and path
    inequality hold with Qg used for the instantaneous derivative.
    """
    J = range(len(A))
    tau = solve(trans(A), alpha)
    if min(tau) == 0:
        live = [i for i in J if tau[i] > 0]
        return energy([[A[i][j] for j in live] for i in live],
                      [alpha[i] for i in live])
    b = [sum(row) for row in A]
    assert min(tau) > 0 and dot(tau, b) == 1
    rev = [[A[j][i] * tau[j] / tau[i] for j in J] for i in J]
    init = [b[i] * tau[i] for i in J]
    assert solve(trans(rev), init) == tau
    d = 1 + max(A[i][i] for i in J)
    g, mu = b, init
    for _ in range(15):
        assert mu == [tau[i] * g[i] for i in J]
        assert min(mu) >= 0 and sum(mu) <= 1
        E = dot(g, mu)
        high = sum(2 * t > E for t in g)
        loss = 2 * dot(mu, mv(A, g))
        path = sum(tau[i] * (b[i] * g[i] ** 2 -
                   sum(A[i][j] * (g[i] - g[j]) ** 2 for j in J)) for i in J)
        assert E > 0 and high and loss == path + dot(alpha, [v*v for v in g])
        assert 4 * high * path >= E * E
        g = [u - v / d for u, v in zip(g, mv(A, g))]
        mu = [u - v / d for u, v in zip(mu, mv(trans(rev), mu))]


def check(edges):
    n = 1 + max(max(i, j) for i, j, a, b in edges)
    J, I = range(n), range(2, n)
    Q = [[R(0) for j in J] for i in J]
    for i, j, a, b in edges:
        Q[i][j], Q[j][i] = R(a), R(b)
    for i in J:
        Q[i][i] = -sum(Q[i])
    pi = solve(trans(Q)[1:] + [[1] * n], [0] * (n-1) + [1])
    r = lambda i, j: int((i, j) == (1, 0)) - int((i, j) == (0, 1))
    drift = [sum(Q[i][j]*r(i, j) for j in J) for i in J]
    cur = dot(pi, drift)
    assert cur > 0
    u = solve(Q[1:] + [[1] * n], [cur - v for v in drift[1:]] + [0])
    var = sum(pi[i]*Q[i][j]*(r(i,j)+u[j]-u[i])**2 for i in J for j in J)

    def killed(S):
        return [[-Q[i][j] for j in S] for i in S]

    def trial(e, target, stop):
        # Off-endpoint time until the specified target, before any
        # other stop. Ignore the direct visible edge to the other endpoint.
        S = [i for i in I if i not in stop]
        out = moments(killed(S), [Q[i][target] for i in S])
        weights = [Q[e][i] for i in S]
        direct = Q[e][target] if target >= 2 else 0
        return tuple((dot(weights, v) + (direct if j == 0 else 0))
                     / -Q[e][e] for j, v in enumerate(out))

    def passage(e):
        t = 1 - e
        S = [i for i in J if i != t]
        A = killed(S)
        energy(A, [R(i == e) for i in S])
        def law(visible):
            B = [Q[i][t] if (i == e) == visible else 0 for i in S]
            p, m, v = (col[S.index(e)] for col in moments(A, B))
            return p, m / p, v / p
        p, w, w2 = law(True)
        h, z, z2 = law(False)
        prob, m, v = trial(e, t, set())
        success = prob + Q[e][t] / -Q[e][e]
        x, x2 = m / prob, v / prob
        assert p + h == 1 and h == prob / success
        assert z == w + x and z2 == w2 + 2*w*x + x2
        assert w2 >= 2*w*w and (n-2)*(x2-x*x) >= x*x
        return h, w, w2, x, x2, success

    h, a, a2, x, x2, pa = passage(0)
    k, b, b2, y, y2, pb = passage(1)
    w, w2 = a+b, a2+b2+2*a*b
    assert 3*w*w <= 2*w2
    assert cur * (w+h*x+k*y) == h-k
    err = ((1-h)*(1-k)*cur**2*w2 +
           h*(1-k)*(1-2*cur*(w+x)+cur**2*(w2+2*w*x+x2)) +
           (1-h)*k*(1+2*cur*(w+y)+cur**2*(w2+2*w*y+y2)) +
           h*k*cur**2*(w2+2*w*(x+y)+x2+2*x*y+y2))
    assert var / cur == err / (h-k)
    C = killed(J)
    C[0][1] = C[1][0] = 0
    plus = solve(C, [Q[1][0] if i == 1 else 0 for i in J])[0]
    minus = solve(C, [Q[0][1] if i == 0 else 0 for i in J])[1]
    assert plus == h*(1-k)/(1-h*k) and minus == k*(1-h)/(1-h*k)
    q = minus / plus
    assert (1-q)*var/cur >= R(1,n+1)+q

    # Single-state splicing, then first hit of every nonempty subset.
    beta, time, second = moments(killed(I), [Q[i][1] for i in I])
    for j, i in enumerate(I):
        first, m, v = trial(0, i, {i})
        assert a2*pa >= (1-beta[j])*v
        assert first*beta[j] == h*pa - trial(0, 1, {i})[0]
    for size in range(1, n-1):
        for G in combinations(I, size):
            hit = [(i-2, trial(1, i, G)[0]) for i in G]
            assert k*pb - trial(1, 0, G)[0] == sum(
                p*(1-beta[j]) for j, p in hit)
            assert pb*b2 >= sum(p*second[j] for j, p in hit)
    print("N", n, "j", cur, "F", var/cur, "q", q, "sets", 2**(n-2)-1)


triangle = [(0,1,1,8), (0,2,7,1), (2,1,6,1)]
diamond = triangle + [(0,3,1,5), (3,1,1,4), (2,3,2,6)]
check(triangle)
check(diamond)
check(triangle + [(0,3,3,4), (1,4,7,3)])  # endpoints with dead ends
check(diamond + [(0,4,3,1), (4,2,4,1), (3,5,6,4), (5,1,6,4)])
check([(i,(i+1)%8,1,7) for i in range(8)])
print("All rational checks passed.")

