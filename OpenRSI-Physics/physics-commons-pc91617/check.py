"""Finite, exact consistency checks for PC-91617. Python 3 standard library."""
from fractions import Fraction as F
from itertools import product
from random import Random

if not __debug__:
    raise SystemExit("Run without -O to retain checks.")


# Gaussian integer arithmetic. A phase is encoded by a numerator of norm 25.
O, U, I = (0, 0), (1, 0), (0, 1)
R, J, G = (5, 0), (0, 5), (3, 4)
V = ((1, 1, 1, 1), (1, 1, -1, -1), (1, -1, 1, -1), (-1, 1, 1, -1))


def add(*zs):
    return sum(z[0] for z in zs), sum(z[1] for z in zs)


def neg(z):
    return -z[0], -z[1]


def sub(z, w):
    return add(z, neg(w))


def adjmul(z, w):
    """Conjugate(z) times w."""
    a, b = z
    c, d = w
    return a*c+b*d, a*d-b*c


def sq(z):
    return z[0]**2 + z[1]**2


def original(x, phases):
    """Direct multiplication by the adjoints of the four given matrices."""
    a, b, c, d, e = phases
    y = tuple(add(*(s if sign == 1 else neg(s) for sign, s in zip(row, x)))
              for row in V)
    N = sum(map(sq, x))
    h = neg(R)
    columns = (
        ((R,R,R,R), (R,R,h,h), (R,h,a,neg(a)), (R,h,neg(a),a)),
        ((R,b,h,b), (R,neg(b),h,neg(b)), (R,c,R,neg(c)), (R,neg(c),R,c)),
        ((R,d,d,h), (R,neg(d),neg(d),h), (R,e,neg(e),R), (R,neg(e),e,R)),
    )
    yield tuple(F(sq(t), 4*N) for t in y)
    for mat in columns:
        yield tuple(F(sq(add(*(adjmul(f, s) for f, s in zip(col, y)))), 400*N)
                    for col in mat)


def rotated(x):
    i, j, k, l = x
    return sub(i, j), add(k, l), add(i, j), sub(k, l)


def matching(x, phases):
    a, b, c, d, e = phases
    i, j, k, l = x
    A, B, C, D = rotated(x)
    N = sum(map(sq, x))

    def pair(f, s, t, W=False):
        m = adjmul(R, t if W else add(s, t))
        n = adjmul(f, s if W else sub(s, t))
        return F(sq(add(m, n)), 100*N), F(sq(sub(m, n)), 100*N)

    yield pair(R, C, B, True) + pair(R, A, D, True)
    yield pair(R, C, D, True) + pair(a, A, B, True)
    yield pair(b, j, l) + pair(c, i, k)
    yield pair(d, i, l) + pair(e, j, k)


def core(x):
    """Equation (2), including empty pairs."""
    N = 2*sum(map(sq, x))
    A, B, C, D = rotated(x)
    P, Q, H, S = [F(sq(s), N) for s in (A, B, C, D)]
    E = sum(F(adjmul(s, t)[1]**2, N*N) for s, t in ((A,C), (B,D)))
    M = sum(F(adjmul(s, t)[0]**2, N*N) for s in (A,C) for t in (B,D))
    assert M == sum(F(adjmul(s, t)[0]**2 * 4, N*N) for s in x[:2] for t in x[2:])
    U0 = P*Q/(P+Q) if P+Q else 0
    for s, t in ((C,D), (C,B), (A,D)):
        if sq(s)+sq(t):
            U0 += F(adjmul(s, t)[0]**2, N*(sq(s)+sq(t)))
    assert U0-M <= (P+H)*(Q+S)+2*E


def classified(x, phases):
    a, b, c, d, e = phases
    jj, kk = {(1,3): b, (0,2): c}, {(0,3): d, (1,2): e}
    support = tuple(i for i in range(4) if x[i] != O)
    if len(support) == 1:
        return all(f[1] == 0 for edge, f in {**jj, **kk}.items() if support[0] in edge)
    if len(support) == 2:
        s, t = (x[i] for i in support)
        if t not in (s, neg(s)):
            return False
        if support in jj:
            return a[1] == d[1] == e[1] == 0
        if support in kk:
            return a[1] == b[1] == c[1] == 0
        return b[1] == c[1] == d[1] == e[1] == 0
    return (all(f[0] == 0 for f in phases) and x[0] == neg(x[1]) and
            x[2] == x[3] and x[2] in (adjmul(I, x[0]), adjmul(neg(I), x[0])))


def phase_locus(phases):
    a, b, c, d, e = (f[1] == 0 for f in phases)
    return (((b or c) and (d or e)) or (a and ((b and c) or (d and e)))
            or all(f[0] == 0 for f in phases))


def binary(s, t):
    return 4*s*t/(s+t) if s+t else 0


def check(x, phases):
    total = 0
    tight = True
    distributions = tuple(original(x, phases))
    for p, q in zip(distributions, matching(x, phases)):
        assert sum(p) == 1
        assert sorted(p[:2]) == sorted(q[:2]) and sorted(p[2:]) == sorted(q[2:])
        for s, t in ((sum(p[:2]),sum(p[2:])), p[:2], p[2:]):
            total += binary(s, t)
            tight &= s == t or not s*t
    assert total >= 4
    shannon_four = tight and total == 4
    assert shannon_four == classified(x, phases)
    return distributions if shannon_four else None


def main():
    # One representative up to a common fourth root of unity.
    rays = [x for x in product((O,U,neg(U),I,neg(I)), repeat=4)
            if next((s for s in x if s != O), O) == U]
    for x in rays:
        core(x)
    angles = list(product((R,J,G), repeat=5))
    hits = loci = 0
    for phases in angles:
        seen = set()
        for x in rays:
            dist = check(x, phases)
            if dist:
                assert dist not in seen
                seen.add(dist)
        assert bool(seen) == phase_locus(phases)
        hits += len(seen)
        loci += bool(seen)
    print("Ray representatives:", len(rays))
    print("Phase tuples:", len(angles))
    print("Grid tests:", len(rays)*len(angles))
    print("Phase tuples attaining four bits:", loci)
    print("Shannon equality pairs, all distributions distinct per tuple:", hits)
    rng = Random(617)
    phases_grid = [(n,m) for n in range(-5,6) for m in range(-5,6) if n*n+m*m == 25]
    for _ in range(3000):
        x = tuple((rng.randint(-12,12),rng.randint(-12,12)) for _ in range(4))
        core(x)
        phases = tuple(rng.choice(phases_grid) for _ in range(5))
        check(x, phases)
        # Orthogonal companion by conjugating and rotating each row.
        i, j, k, l = x
        y = tuple(adjmul(t,U) for t in (neg(j),i,neg(l),k))
        assert add(*(adjmul(s,t) for s,t in zip(x,y))) == O
        mix_collision = sum(((p+q)/2)**2
                            for px, py in zip(original(x, phases), original(y, phases))
                            for p, q in zip(px, py))
        assert mix_collision <= F(3,2)
    print("Additional Gaussian integer tests: 3000")
    print("Additional orthogonal equal-mixture collision tests: 3000")
    print("All exact checks passed.")


if __name__ == "__main__":
    main()
