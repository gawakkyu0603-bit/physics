"""Integer and rational certificates for the radius note. Python 3.9+, no packages.
SPDX-License-Identifier: Apache-2.0
"""
import csv
import hashlib
import sys
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions must be enabled. Run without -O.")

D = 121824811
L = [1167188382, 567241904, -148355270, -239266598]
SCALE = D**3
I = range(4)


def rows():
    with Path(__file__).with_name("sites.csv").open(encoding="ascii", newline="") as f:
        table = csv.reader(f)
        next(table)
        return [tuple(map(int, line)) for line in table]


def data():
    sites = rows()
    assert [s[0] for s in sites] == [1]*3+[2]*4+[3]*4
    b, cov = [], []
    for group in (1, 2, 3):
        part = []
        for g, x, y, u, v, n in sites:
            if group != g:
                continue
            h = [x*x+y*y, u*u+v*v, x*u+y*v, x*v-y*u]
            assert n > 0 and max(h[:2]) <= 18
            z = [D*h[a]-L[a] for a in I]  # D times the centered label
            assert max(map(abs, z)) < 14*D
            assert sum(t*t for t in z) < 441*D**2
            part.append((n, z))
            b.append(z)
        assert sum(n for n, z in part) == D
        assert all(sum(n*z[a] for n, z in part) == 0 for a in I)
        cov.append([[sum(n*z[a]*z[j] for n, z in part) for j in I] for a in I])
    assert 4*sum(c[a][a] for c in cov for a in I) < 1089*SCALE
    return b, cov


def system_dimension():
    # First five diagonal rows of the identity and four products.
    mat = []
    for _, x, y, u, v, _ in rows()[:5]:
        mat.append([1, x*x+y*y, u*u+v*v, x*u+y*v, x*v-y*u])
    m = [[Q(z) for z in row]+[Q(i == j) for j in range(5)]
         for i, row in enumerate(mat)]
    determinant = 1
    for i in range(5):
        p = next(j for j in range(i,5) if m[j][i])
        if i != p:
            m[i], m[p] = m[p], m[i]
            determinant *= -1
        pivot = m[i][i]
        determinant *= pivot
        m[i] = [z/pivot for z in m[i]]
        for j in range(5):
            if i != j:
                m[j] = [x-m[j][i]*y for x,y in zip(m[j],m[i])]
    k = max(sum(abs(x) for x in row[5:]) for row in m)
    assert abs(determinant) == 8656 and k == Q(1225,541)
    assert k*4*Q(9,400) < 1
    print(f"PASS: dimension five, |det| = {abs(determinant)}, inverse infinity norm = {k}")


def minors(m):
    """Unpivoted Bareiss elimination. Each pivot is a leading determinant."""
    n = len(m)
    a = [row[:] for row in m]
    assert all(isinstance(a[i][j], int) and a[i][j] == a[j][i]
               for i in range(n) for j in range(n))
    old = 1
    out = []
    for k in range(n):
        p = a[k][k]
        assert p > 0, (k, p)
        out.append(p)
        for i in range(k+1, n):
            for j in range(k+1, n):
                a[i][j], rem = divmod(p*a[i][j]-a[i][k]*a[k][j], old)
                assert rem == 0
        old = p
    return out


def blocks(c, alpha, m):
    """Test D^3 (alpha G - M tensor Id) as forms. Input m = D^3 M."""
    for i, j in combinations(range(3), 2):
        yield f"off{i+1}{j+1}", [
            [2*alpha*(c[i][a][b]+c[j][a][b])-m[a][b] for b in I] for a in I]
    # The trace-free diagonal entries are u, v, -u-v.
    yield "diagonal", [
        [4*alpha*(c[2][a][b]+(i == j)*c[i][a][b])-(1+(i == j))*m[a][b]
         for j in range(2) for b in I] for i in range(2) for a in I]


def tests(b):
    eye = [[int(i == j)*SCALE for j in I] for i in I]
    yield "basic", 1, eye
    yield "inverse", 25, [[36*v for v in line] for line in eye]
    a, f, u, v = L
    h = [[4*a, 0, 2*u, 2*v], [0, 4*f, 2*u, 2*v],
         [2*u, 2*u, a+f, 0], [2*v, 2*v, 0, a+f]]
    yield "physical", 289, [[24*D**2*t for t in line] for line in h]
    for s, z in enumerate(b, 1):
        yield f"site{s:02}", 129, [[D*x*y for y in z] for x in z]


def certificate():
    b, c = data()
    result = ["test,block,order,leading_minor"]
    basic = []
    for name, alpha, m in tests(b):
        for block, mat in blocks(c, alpha, m):
            dets = minors(mat)
            if name == "basic":
                basic.append([len(str(x)) for x in dets])
            for order, value in enumerate(dets, 1):
                result.append(f"{name},{block},{order},{value}")
    assert basic == [[27,53,79,105], [26,53,78,105], [27,53,79,105],
                     [27,53,79,106,132,157,183,209]]
    assert len(result) == 281
    return ("\n".join(result)+"\n").encode("ascii")


def check_rates():
    # All square-root relaxations are compared by squaring positive quantities.
    assert Q(7,2)**2 > 12 and 49**2 > 28**2*3
    assert (9-Q(1,400))**2 > 72
    r, e = Q(1,60), Q(9,4000)
    c = e+17*r+5*r*r
    j = (49+28*r+e*(Q(7,2)+4*r)+2*c*r)/3
    m = Q(7,2)*e+28*r*r+2*e*(2*r+r*r)+2*c*r*r
    q = 56*r+4*e*(1+r)+2*(2*c*r+17*r*r)
    assert c == Q(10331,36000) and j == Q(26721499,1620000) < 17
    assert m == Q(16163,1012500) < r and q == Q(131093,135000) < 1
    print(f"Basic 1/4000: scalar cap {c}, Lipschitz bound {j}, map {m} < {r}, q = {q}")
    r, d, e = Q(1,24), Q(1,400), Q(9,400)
    C, J, K, R = Q(3,5), 12, Q(93,10), Q(5,6)
    assert R**2*36 == 25 and K**2 > 129*Q(2,3) and Q(17,2)**2 == Q(289,24)*6
    c = (33*r+21*r*r)/3+2*e
    j = (33+42*r+2*e*(Q(7,2)+2*r)+2*C*r)/3
    assert c == Q(7423,14400) < C and j == Q(9323,800) < J
    m = Q(17,2)*d+K*r*r+R*(Q(7,2)*d*d+2*e*(2*r+r*r)+C*r*r)
    q = 2*K*r+R*(4*e*(1+r)+2*C*r+J*r*r)
    assert m == Q(1493,36000) < r and q == Q(2627,2880) < 1
    assert d*80000 == 200
    print(f"Strong 1/400: vector cap {c}, Lipschitz bound {j}, map {m} < {r}, q = {q}")
    print(f"Margins: r - map = {r-m}, 1 - q = {1-q}")


if __name__ == "__main__":
    report = certificate()
    if sys.argv[1:] == ["--minors"]:
        sys.stdout.buffer.write(report)
    elif not sys.argv[1:]:
        print("PASS: centers, weights, product bounds, 20 basic and 260 strong positive leading minors")
        print("SHA256 of --minors (ASCII with LF):", hashlib.sha256(report).hexdigest())
        system_dimension()
        check_rates()
    else:
        raise SystemExit("Usage: python certify.py [--minors]")
