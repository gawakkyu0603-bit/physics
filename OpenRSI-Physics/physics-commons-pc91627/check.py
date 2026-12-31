"""Finite checks for the critical diamond. Standard library Python 3.9+."""
from math import exp, sqrt, fsum, isclose

p = (sqrt(5)-1)/2
r = 1-p
zeta = 4*r


def require(ok):
    if not ok:
        raise ArithmeticError("failed check")


def gate(x):
    return int((x & 3) == 3 or (x & 12) == 12)


def active(x, h):
    if h == 1:
        return gate(x)
    return gate(sum(gate(x >> (4*i)) << i for i in range(4)))


def tilted_pivotal():
    # For the sixteen gate inputs test every upper-set tilt. Numbers in
    # Z[p] are integer pairs a,b for a + b*p, where p*p = 1-p.
    weights = []
    for x in range(16):
        a, b = 1, 0
        for _ in range(8-bin(x).count("1")):
            a, b = b, a-b
        # contribution of this atom to E[1_open (zeta - pivotals)].
        m = sum(not gate(x ^ (1 << i)) for i in range(4))
        weights.append(((4-m)*a-4*b, (8-m)*b-4*a))
    def nonnegative(a, b):
        u = 2*a-b
        if b >= 0:
            return u >= 0 or 5*b*b >= u*u
        return u >= 0 and u*u >= 5*b*b
    n = 0
    for mask in range(1 << 16):
        if any((mask >> i) & 1 and not (mask >> (i | (1 << j))) & 1
               for i in range(16) for j in range(4)):
            continue
        n += 1
        a, b = 0, 0
        for x, (u, v) in enumerate(weights):
            if (mask >> x) & 1 and gate(x):
                a, b = a+u, b+v
        require(nonnegative(a, b))
        if mask == (1 << 16)-1:
            require(a == b == 0)
    require(n == 168)
    print("Increasing indicator tilts, exact in Z[p]:", n)


def transform(h, m, T):
    w = exp(-T/(m*zeta**h))
    v = [1.]
    for j in range(1, 1 << (m+1)):
        times = [i for i in range(m+1) if j & (1 << i)]
        val = p
        for a, b in zip(times, times[1:]):
            val *= p+r*w**(b-a)
        v.append(val)
    for _ in range(2*h):
        v = [(-1)**bin(j).count("1")*u*u for j, u in enumerate(v)]
        for i in range(m+1):
            for j in range(len(v)):
                if j & (1 << i):
                    v[j] += v[j ^ (1 << i)]
    return v[-1]


def direct(h, m, T):
    # Multiply the projected full-configuration transition matrix into
    # its stationary start. Use a tensor product over refreshed bits.
    d = 4**h
    M = 1 << d
    w = exp(-T/(m*zeta**h))
    opened = [active(i, h) for i in range(M)]
    z = [opened[i]*p**(2*d-bin(i).count("1")) for i in range(M)]
    require(isclose(fsum(z), p, rel_tol=1e-13))
    for _ in range(m):
        for i in range(d):
            step = 1 << i
            for j in range(M):
                if not j & step:
                    k = j+step
                    u = (1-w)*(p*z[j]-r*z[k])
                    z[j] -= u
                    z[k] += u
        for j in range(M):
            if not opened[j]:
                z[j] = 0.
    return fsum(z)


def killed(T):
    # At depth one, uniformize the killed chain by the total ring rate.
    mu = 4*T/zeta
    z = [gate(i)*p**(8-bin(i).count("1")) for i in range(16)]
    term = exp(-mu)
    q = 0.
    for n in range(100):
        q += term*fsum(z)
        term *= mu/(n+1)
        y = [0.]*16
        for i in range(4):
            for j in range(16):
                k = j | (1 << i)
                l = j & ~(1 << i)
                y[k] += gate(k)*p*z[j]/4
                y[l] += gate(l)*r*z[j]/4
        z = y
    return q


if __name__ == "__main__":
    tilted_pivotal()
    for h, m, T in [(1, 4, .5), (1, 10, 1.), (2, 4, 1.5)]:
        a = transform(h, m, T)
        b = direct(h, m, T)
        require(isclose(a, b, rel_tol=1e-12))
        print(f"Depth {h}, {m} mesh intervals, T={T}: grid {a:.10f}")
        if h == 1:
            c = killed(T)
            require(max(p*exp(-r*T), a*(1-5*T*T/m)) <= c <= a)
            print(f"  continuous {c:.10f}, conditional miss {1-c/a:.10f}")
    print("Finite checks passed.")
