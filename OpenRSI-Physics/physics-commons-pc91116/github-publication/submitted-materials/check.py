"""Auxiliary exact arithmetic and optional numerical diagnostics for PC-91116.

Run python -B check.py with Python 3. No external libraries are required.
The polynomial is constructed as a 4 by 4 multiplication determinant.
"""
from fractions import Fraction as F
from itertools import permutations
from math import comb, floor


def add(*polys):
    out = {}
    for p in polys:
        for k, v in p.items():
            out[k] = out.get(k, 0) + v
    return {k: v for k, v in out.items() if v}


def mul(*polys):
    p = {(0, 0): 1}
    for q in polys:
        tmp = {}
        for (i, j), a in p.items():
            for (k, l), b in q.items():
                key = (i+k, j+l)
                tmp[key] = tmp.get(key, 0) + a*b
        p = tmp
    return {k: v for k, v in p.items() if v}


def const(a):
    return {(0, 0): a}


def evaluate(p, x, y):
    return sum(v*x**i*y**j for (i, j), v in p.items())


def determinant():
    r = {(2, 0): 1, (0, 2): 1}
    s = add(r, const(1), {(1, 0): -2})
    R, S = mul(r, r, r), mul(s, s, s)
    # The reduced multiplier is (1+R-S) -4T +6T^2 -4T^3.
    coeffs = [add(const(1), R, mul(const(-1), S)), const(-4), const(6), const(-4)]
    columns = []
    for j in range(4):
        col = [{} for _ in range(4)]
        for i, p in enumerate(coeffs):
            col[(i+j) % 4] = p if i+j < 4 else mul(p, R)
        columns.append(col)
    terms = []
    for perm in permutations(range(4)):
        inv = sum(perm[i] > perm[j] for i in range(4) for j in range(i+1, 4))
        terms.append(mul(const((-1)**inv), *(columns[j][perm[j]] for j in range(4))))
    f = add(*terms)
    d = max(i+j for i, j in f)
    leading = {(i, j): a for (i, j), a in f.items() if i+j == d}
    assert d == 20 and leading == {(4+2*k, 16-2*k): 6**4*comb(8, k) for k in range(9)}
    assert all(j % 2 == 0 for i, j in f)
    # The reflection x -> 1-x is exactly symmetric. Check all coefficients.
    reflected = {}
    for (i, j), v in f.items():
        for a in range(i+1):
            reflected[a, j] = reflected.get((a, j), 0)+(-1)**a*comb(i, a)*v
    assert add(reflected) == f
    assert evaluate(f, 0, 0) == evaluate(f, 1, 0) == 0
    # A sign change across a rational bracket in the physical arc.
    assert evaluate(f, F(1, 2), F(38, 100))*evaluate(f, F(1, 2), F(39, 100)) < 0
    degree = 3*d-2
    rows = [(i,j,degree-i-j) for i in range(degree+1) for j in range(degree-i+1)]
    choice = [next(i for i,a in enumerate(row) if a >= d) for row in rows]
    assert len(rows) == comb(3*d, 2) and choice.count(2) == d*d
    power = sum(d for i in choice if i == 2)
    assert power == 8000 and d*(d-1) == 380
    print("integer resultant: degree", d, "terms", len(f), "top and symmetries PASS")
    print("homogeneous rows", len(rows), "height power", power, "intersection cap", d*(d-1))


def recursion():
    M = 6**8
    assert F(216, M) < 1
    assert (36*M)**7 == (M//6)**10
    assert F(2, 3)*F(10, 7)-1 == -F(1, 21)
    print("recursion: ratio", F(216, M), "error exponent", -F(1, 21), "PASS")


def height(x, t=0.):
    lo, hi = 0., 1.
    for _ in range(55):
        y = (lo+hi)/2
        if (x*x+y*y)**.75 + ((1-x)**2+y*y)**.75 < 1+t:
            lo = y
        else:
            hi = y
    return (lo+hi)/2


def profiles():
    def profile(x):
        y = height(x)
        a, b = (x*x+y*y)**(-.25), ((1-x)**2+y*y)**(-.25)
        q = 1/(1.5*y*(a+b))
        return q, ((1-x)*b-x*a)/(y*(a+b))
    n = 4096
    # For decreasing s=h', integrate |s(x)-s(x')| over ordered abscissas.
    vals = [profile(.25+(j+.5)*.5/n) for j in range(n)]
    lam = .5*sum(q for q, s in vals)/n
    mass = (.5/n)**2*sum((n-1-2*j)*s for j, (q, s) in enumerate(vals))
    assert .35760510 < lam < .35760512 and .04010522 < mass < .04010525
    print(f"floating midpoint: lambda={lam:.11f}  mark intensity={mass:.11f}")


def circular_void(n=16, w=3, samples=1024):
    # An independent gap sweep after splitting wrapped intervals into pieces.
    total = 0.
    for i in range(samples):
        U = (i+.5)/samples
        intervals = []
        for j in range(n//4, 3*n//4):
            x = (j+U)/n
            t = w/(2*n*n)
            a, b = n*height(x, -t), n*height(x, t)
            if floor(a) == floor(b):
                intervals.append((a % 1, b % 1))
            else:
                intervals.extend([(a % 1, 1), (0, b % 1)])
        end = 0.
        for a, b in sorted(intervals):
            total += max(0., a-end)
            end = max(end, b)
        total += 1-end
    p = total/samples
    print(f"floating circular gaps: N={n} w={w} void={p:.10f}")
    assert .2865 < p < .2876


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    recursion()
    determinant()
    profiles()
    circular_void()

