"""Integer checks for the periodic product estimate and its allocation of terms."""

from fractions import Fraction as Q
from itertools import product
from random import Random


def lag(x, h):
    return tuple(a*b for a, b in zip(x, x[h:]))


def corr(x, y, l):
    if l < 0:
        return corr(y, x, -l)
    return sum(a*b for a, b in zip(x[l:], y))


def check(x, y):
    """No unit normalization needed. Squared masses remain in every term."""
    n = len(x)
    assert n == len(y)
    p = lag(x, 0)
    q = lag(y, 0)
    hx = [lag(x, h) for h in range(n)]
    hy = [lag(y, h) for h in range(n)]
    X = [sum(z*z for z in v) for v in hx]
    Y = [sum(z*z for z in v) for v in hy]
    shifts = [l for l in range(1-n, n) if l]
    D = {l: corr(p, q, l) for l in shifts}
    C = {(h, l): corr(hx[h], hy[h], l) for h in range(1, n) for l in shifts}
    var = sum(corr(x, y, l)**2 for l in shifts)
    assert var == sum(D.values()) + 2*sum(C.values())
    for (h, l), v in C.items():
        assert v <= D[l] and v*v <= X[h]*Y[h]
    for l in (-2, 2):
        assert 2*C[2, l] <= D[l]+2*sum(C[h, l] for h in range(4, n, 4))
    Ax, Ay = X[1]+2*sum(X[2::2]), Y[1]+2*sum(Y[2::2])
    assert (C[1, 1]+C[1, -1])**2 <= Ax*Ay
    cost = sum(l*l*D[l] for l in shifts)
    vx = sum(h*h*a for h, a in enumerate(X))
    vy = sum(h*h*a for h, a in enumerate(Y))
    assert max(0, var-cost)**2 <= 4*vx*vy
    return var


def product_check(x, y, var, nu, k):
    ix = [i-len(x)//2+nu for i in range(len(x))]
    p, q = lag(x, 0), lag(y, 0)
    sx, sy = sum(p), sum(q)
    E = sum(a*i*i for i, a in zip(ix, p))
    F = sum(a*i*i for i, a in zip(ix, q))
    assert max(0, var-E*sy-F*sx)**2 <= 4*E*F*sx*sy
    gap = (E+k*sx)*(F+k*sy)-k*var
    assert gap >= 0
    I, J = [i for i, a in enumerate(p) if a], [j for j, b in enumerate(q) if b]
    contact = (len(I) == len(J) == 1 and abs(I[0]-J[0]) == 1
               and ix[I[0]]*ix[J[0]] == -k)
    assert (gap == 0) == contact
    return int(gap == 0)


def main():
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled.")
    for h in range(1, 4097):
        count = 0 if h == 1 else 2 if h == 2 else 2*h
        total = count + 2*(h % 4 == 0) + 2*(h % 2 == 0) + (h == 1)
        assert total <= h*h and (total == h*h) == (h <= 2)
        assert 2*(h-1)+(h-1)**2 == h*h-1
    print("Index coefficients for 1 through 4096 passed")
    pool = [v for v in product(range(3), repeat=5) if any(v)]
    for x in pool:
        for y in pool:
            check(x, y)
    print("Five frequencies, all ordered nonzero pairs over {0,1,2}:", len(pool)**2)
    gen = Random(91002)
    for _ in range(400):
        size = gen.randrange(6, 24)
        x, y = [tuple(gen.randrange(10) for _ in range(size)) for i in range(2)]
        assert sum(x)*sum(y) > 0
        nu = Q(gen.randrange(51), 100)
        k = Q(gen.randrange(1, 250), 1000)
        product_check(x, y, check(x, y), nu, k)
    print("Larger integer tests with rational shifts and costs: 400")
    modes = [tuple(int(i == j) for i in range(7)) for j in range(7)]
    count = 0
    for nu in (Q(1, 17), Q(1, 5), Q(1, 3), Q(49, 100)):
        k = nu*(1-nu)
        for x in modes:
            for y in modes:
                count += product_check(x, y, check(x, y), nu, k)
    assert count == 8
    print("Pure-mode equalities at four Bloch shifts:", count)
    print("All auxiliary checks passed.")


if __name__ == "__main__":
    main()
