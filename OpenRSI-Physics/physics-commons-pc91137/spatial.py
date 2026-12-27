"""Independent finite identity checks for extension.md. Run python -B check.py."""
from fractions import Fraction as Q
from math import cos, expm1, fsum, pi, sin

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def solve(A, b):
    a = [[Q(t) for t in row]+[Q(z)] for row, z in zip(A, b)]
    for i in range(len(a)):
        k = next(k for k in range(i, len(a)) if a[k][i])
        a[i], a[k] = a[k], a[i]
        a[i] = [v/a[i][i] for v in a[i]]
        for j in range(len(a)):
            if i != j:
                a[j] = [x-a[j][i]*y for x, y in zip(a[j], a[i])]
    return [row[-1] for row in a]


def difference(u, v):
    return [a-b for a, b in zip(u, v)]


def apply(A, v):
    return [sum(x*y for x, y in zip(row, v)) for row in A]


def compensation(n, radius):
    # Finite transitive chain. Innovations are tested before sphere limits.
    I = range(n)
    pi0 = Q(1, n)
    m = Q(2*radius+1, n)
    cap = [min(i, n-i) <= radius for i in I]
    walk = [[Q(1, 2) if i == j else Q(1, 4) if (i-j) % n in (1, n-1)
             else Q(0) for j in I] for i in I]
    t = Q(5, 4)
    z = solve([[t*(i == j)-walk[i][j]*(not cap[j]) for j in I]
               for i in I], [1]*n)
    alive = sum(z[j] for j in I if not cap[j])/n
    q = alive/(1+alive)
    rho = t*q
    P = [[q*x+(1-q)*pi0 for x in row] for row in walk]
    a = [v*n/sum(z) for v in z]
    K = [[a[(i-j) % n]*cap[(i-j) % n]/(n*m) for j in I] for i in I]
    assert apply(P, [v*(not c) for v, c in zip(a, cap)]) == [rho*v for v in a]

    def R(r):
        # Columns of (r I - P + Pi)^(-1) (P - Pi)
        mat = [[r*(i == j)-P[i][j]+pi0 for j in I] for i in I]
        cols = [solve(mat, [P[i][k]-pi0 for i in I]) for k in I]
        return list(zip(*cols))

    rr, r0 = R(rho), R(1)
    rk = [[sum(rr[i][k]*K[k][j] for k in I) for j in I] for i in I]

    def response(f):
        return [(x+y)/rho for x, y in zip(apply(rk, f), apply(K, f))]

    count = 0
    for g in ([1]*n, [i*i-2*i-2 for i in I]):
        Jg = difference([x+y for x, y in zip(g, apply(r0, g))], response(g))
        PJg = apply(P, Jg)
        extra = difference(apply(rk, g), apply(r0, g))
        for mask in range(1 << n):
            old = [Q(g[j] if mask & (1 << j) else 0) for j in I]
            prev = difference(old, g)
            Rp = apply(rk, prev)
            inc = response(prev)
            pinc = apply(P, inc)
            for y in I:
                new = [old[j]*(not cap[(y-j) % n])/rho for j in I]
                Ry = apply(rk, difference(new, g))[y]
                lhs = (sum(new)-sum(old))/(n*m)+g[y]-Q(sum(g), n)
                for x in I:
                    rhs = pinc[x]-inc[y]+Jg[y]-PJg[x]+extra[y]-extra[x]+Ry-Rp[x]
                    assert lhs == rhs
                    count += 1
    print("Equation (24) exact one-step identities", n, radius, count)


def abel(n):
    # Integrate the Legendre coefficients of (35) exactly.
    # Choose exp(-2hR)=1/4, so the subtracted kernel has shift 3/2.
    def coefficients(b):
        y = 1+b*b/2
        u = b if b else Q(0)
        v = Q(5, 2) if b else Q(2)
        prev, cur = [], [Q(1)]
        result = []
        for ell in range(n):
            # cur[k] multiplies z^(2k) in P_ell(1+b^2/2-z^2/2).
            result.append(sum(t*(v**(2*k+1)-u**(2*k+1))/(2*k+1)
                              for k, t in enumerate(cur)))
            out = [Q(0)]*(ell+2)
            for k, t in enumerate(cur):
                out[k] += (2*ell+1)*t*y
                out[k+1] -= (2*ell+1)*t/2
            for k, t in enumerate(prev):
                out[k] -= ell*t
            prev, cur = cur, [t/(ell+1) for t in out]
        return result

    for ell, x in enumerate(difference(coefficients(Q(0)), coefficients(Q(3, 2)))):
        assert x == 2*(1-Q(1, 2)**(2*ell+1))/(2*ell+1)
    print("Equation (35) exact coefficients", n)


def energy(t, n):
    step = pi/(2*n)
    angles = [(i+0.5)*step for i in range(n)]
    def moment(r):
        return fsum(4*sin(u)*expm1(t*(2*u-sin(2*u))/pi)
                    *(1-2*cos(u)/(r*r+4*cos(u)**2)**0.5)
                    for u in angles)*step
    vals = [moment(r) for r in (1, 8, 64, float("inf"))]
    assert all(0 < x < y for x, y in zip(vals, vals[1:]))
    return vals


if __name__ == "__main__":
    compensation(5, 0)
    compensation(7, 1)
    abel(48)
    for t in (0.5, 1.0, 2.0):
        coarse, fine = energy(t, 50000), energy(t, 100000)
        assert max(map(abs, difference(coarse, fine))) < 2e-8
        print("Midpoint J_1, J_8, J_64, J_infinity at", t, *(f"{v:.8f}" for v in fine))
