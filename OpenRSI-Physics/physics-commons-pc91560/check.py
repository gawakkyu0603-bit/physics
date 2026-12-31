"""Standalone arithmetic checks for PC-91560. Python 3.10+, standard library."""
from fractions import Fraction as F
from math import comb, isqrt

if not __debug__:
    raise RuntimeError("Enable assertions.")


def matrix(n, fun):
    return [[F(fun(i, j)) for j in range(n)] for i in range(n)]


def identity(n):
    return matrix(n, lambda i, j: i == j)


def adj(a):
    return [list(r) for r in zip(*a)]


def add(a, b, s=1):
    return [[x+s*y for x, y in zip(r, t)] for r, t in zip(a, b)]


def scale(a, c):
    return [[c*x for x in r] for r in a]


def prod(a, *others):
    for b in others:
        cols = adj(b)
        a = [[sum(x*y for x, y in zip(r, c) if x and y) for c in cols] for r in a]
    return a


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def inv_pos(a):
    """Symmetry and positive elimination pivots give positive definiteness."""
    n = len(a)
    assert a == adj(a)
    m = [r+t for r, t in zip(a, identity(n))]
    for i in range(n):
        p = m[i][i]
        assert p > 0
        m[i] = [v/p for v in m[i]]
        for j in range(n):
            if i != j and m[j][i]:
                m[j] = [v-m[j][i]*w for v, w in zip(m[j], m[i])]
    b = [r[n:] for r in m]
    assert prod(a, b) == identity(n)
    return b


def complex_block(n, fun):
    """Real block representation of a complex matrix. Adjoint is transpose."""
    def entry(i, j):
        x, y = fun(i % n, j % n)
        if i//n == j//n:
            return x
        return y if i >= n else -y
    return matrix(2*n, entry)


def phi(z, a):
    return add(a, prod(z, a, adj(z)))


def midpoint(n, h):
    z = complex_block(n, lambda i, j: (
        F((i+2*j+h) % 5-2, 18) if i > j else 0,
        F((2*i-j+h) % 3-1, 17) if i > j else 0))
    t = complex_block(n, lambda i, j: (
        F((3*i+2*j+h) % 7-3, 21), F((i+j+h) % 5-2, 24)))
    m = add(identity(2*n), prod(t, adj(t)))
    a = add(identity(2*n), prod(adj(t), t))
    p = phi(z, a)
    q = prod(m, p, m)

    # Solve Phi*(B)=Q exactly using nilpotence.
    b = q
    term = q
    for i in range(1, n):
        term = prod(adj(z), term, z)
        b = add(b, term, (-1)**i)
    assert phi(adj(z), b) == q
    inv_pos(b)

    u = phi(adj(z), m)
    v = inv_pos(phi(z, inv_pos(m)))
    s = phi(z, inv_pos(u))
    assert add(prod(m, s, m), phi(adj(z), v)) == scale(m, 2)
    assert tr(prod(p, m)) == tr(prod(q, inv_pos(m)))
    left = tr(prod(a, u)) + tr(prod(phi(adj(z), q), inv_pos(u)))
    right = tr(prod(phi(z, p), v)) + tr(prod(b, inv_pos(v)))
    assert left+right == 4*tr(prod(p, m))


def hankel(n, m):
    # n is the dimension, so the last photon number is n-1.
    z = complex_block(n, lambda i, j: (int(i == j+1), 0))
    def coeff(i, j):
        k = i+j
        return (F((-1)**k, k+1), F(k+2, m+3)) if k < n else (0, 0)
    h = complex_block(n, coeff)
    assert prod(adj(z), h) == prod(h, z)
    d = lambda j: complex_block(n, lambda a, b: (
        F(comb(j, a), m**a) if a == b else 0, 0))
    a = d(0)
    b = prod(h, a, adj(h))
    for j in range(m+1):
        assert a == d(j)
        assert b == prod(h, d(j), adj(h))
        a = add(a, prod(z, a, adj(z)), F(1, m))
        b = add(b, prod(adj(z), b, z), F(1, m))


def fock(n, m):
    """Enclose S(j/m) for a fixed number state by integer square roots."""
    precision = 10**30
    def lower(j):
        return sum(isqrt((precision**2 * comb(n, k)*j**k*(m-j)**(n-k))//m**n)
                   for k in range(n+1))
    y = [lower(j) for j in range(m+1)]
    assert y == y[::-1]
    assert y[0] == precision
    # Each scaled sum is between y and y+(n+1).
    for j in range(1, m):
        assert 2*y[j] > y[j-1]+y[j+1]+2*(n+1)


if __name__ == "__main__":
    for n in range(2, 6):
        for h in range(5):
            midpoint(n, h)
    print("20 complex rational midpoint tests passed, dimensions 2 to 5")
    for n in range(1, 9):
        for m in (2, 5, 11):
            hankel(n, m)
    print("24 complex Hankel tests passed, 168 grid indices")
    for n in range(1, 51):
        fock(n, 100)
    print("4950 strict second-difference checks for number states passed")
    print("PASS")
