"""Modified 27 Dec 2026 from Yohtaro Soga, PC-273 lifted-radius lower27.py.
Verify the row-space exclusion certificate with integer arithmetic.
Run without optimization, Python 3.10 or later. SPDX-License-Identifier: Apache-2.0
"""
import json
from fractions import Fraction as F
from itertools import combinations
from math import lcm
from pathlib import Path

SITES = (
    (-1, -1,  0, -2), (3, 1, -1, 0), (-2,  3,  3, 3),
    (-3, -2,  1, -2), (-3, 1, 0, 2), (3, 3, -2, -3),
    (1, -1, 0, 1), (-2, 3, 1, 1), (0, -1, 2, 1),
    (-3, 1, -3, -3), (0, -3, -1, 2),
)

# The five normals (with one updated multiplier pair) from Section 6 of the radius-0.07892 paper.
PLANES = (
    (-470540, -47569, 66131, 25234, 5044856, 589924),
    (93865, 39601, -675249, -17023, 3229732, 4058633),
    (127034, 115715, 233675, 242929, 1984419, 2146758),
    (173135, -13971, 368632, -315851, 2645129, 2888328),
    (76506, -93776, 6811, 64711, 953858, 867443),
)


def solve(rows):
    m = [list(map(F, r)) for r in rows]
    for i in range(4):
        j = next(j for j in range(i, 4) if m[j][i])
        m[i], m[j] = m[j], m[i]
        m[i] = [x/m[i][i] for x in m[i]]
        for j in range(4):
            if i != j:
                m[j] = [x-m[j][i]*y for x, y in zip(m[j], m[i])]
    return tuple(row[-1] for row in m)


def vertices(radius):
    rows = []
    for a, b, c, d, s, t in PLANES:
        p, q = s-a, t-b
        det = 4*p*q-c*c-d*d
        assert min(s, t, p, det) > 0
        scores = []
        for x, y, u, v in SITES:
            m, n = x*x+y*y, u*u+v*v
            e = c*(x*u+y*v)+d*(x*v-y*u)
            scores.append(F(4*(q*s*s*m+p*t*t*n+s*t*e), det)-s*m-t*n)
        rows.append([a, b, c, d, sorted(scores)[7]+(s+t)*radius**2])
    assert all(sum(col) == 0 for col in list(zip(*rows))[:4])
    assert sum(row[-1] for row in rows) > 0
    return [solve(t) for t in combinations(rows, 4)]


def positive(m, last_negative=False):
    """Fraction-free Hermitian elimination over the Gaussian integers."""
    assert m == adj(m)
    m = [row.copy() for row in m]
    prev = 1
    for k in range(len(m)):
        z, im = m[k][k]
        assert im == 0
        if last_negative and k == len(m)-1:
            assert z < 0
            return
        assert z > 0
        for i in range(k+1, len(m)):
            a, b = m[k][i]
            for j in range(i, len(m)):
                c, d = m[k][j]
                x, y = m[i][j]
                # z*m_ij - conj(m_ki)*m_kj, divided by the previous pivot.
                u, rem1 = divmod(z*x-a*c-b*d, prev)
                v, rem2 = divmod(z*y+b*c-a*d, prev)
                assert rem1 == rem2 == 0
                m[i][j] = u, v
        prev = z


def times(a, m):
    return [[(a*x, a*y) for x, y in row] for row in m]


def itimes(m):
    return [[(-y, x) for x, y in row] for row in m]


def add(*args):
    return [[(sum(x), sum(y)) for pairs in zip(*rows)
             for x, y in [zip(*pairs)]] for rows in zip(*args)]


def adj(m):
    return [[(x, -y) for x, y in row] for row in zip(*m)]


def decode(v):
    assert len(v) == 96 and all(type(x) is int for x in v)
    for t in range(0, 96, 16):
        yield [[(v[t+4*min(i, j)+max(i, j)],
                 ((i > j)-(i < j))*v[t+4*max(i, j)+min(i, j)])
                for j in range(4)] for i in range(4)]


def restrict(m, basis):
    # D^* m for D equal to the matrix of basis columns.
    dr, di = basis
    out = []
    for xr, xi in zip(zip(*dr), zip(*di)):
        row = []
        for col in zip(*m):
            a = sum(x*u+y*v for x, y, (u, v) in zip(xr, xi, col))
            b = sum(x*v-y*u for x, y, (u, v) in zip(xr, xi, col))
            row.append((a, b))
        out.append(row)
    return out


def restricted_blocks(radius, vertices, bases, coeffs):
    assert len(bases) == 11
    total = 0
    for dr, di in bases:
        d = len(dr[0])
        assert 1 <= d <= 4 and len(dr) == len(di) == 4
        assert all(len(row) == d and all(type(x) is int for x in row)
                   for row in dr+di)
        total += d
    assert total > 28
    s, t, h1, h2, h3, h4 = decode(coeffs)
    positive(s)
    positive(t)
    for lam in vertices:
        den = lcm((radius**2).denominator, *(x.denominator for x in lam))
        r = int(den*radius**2)
        q = [int(den*x) for x in lam]
        g = add(*(times(a, h) for a, h in zip(q, (h1, h2, h3, h4))))
        u = times(2*den, add(s, times(-1, h1)))
        v = times(2*den, add(t, times(-1, h2)))
        w = times(den, add(times(-1, h3), itimes(h4)))
        for j, (a, b, c, d) in enumerate(SITES, 1):
            basis = bases[j-1]
            block = add(g, times(den*(a*a+b*b)-r, s), times(den*(c*c+d*d)-r, t))
            x = times(2, restrict(adj(restrict(block, basis)), basis))
            y = times(2*den, restrict(add(times(-a, s), times(b, itimes(s))), basis))
            z = times(2*den, restrict(add(times(-c, t), times(d, itimes(t))), basis))
            matrix = [x1+y1+z1 for xx, yy, zz in
                      ((x, y, z), (adj(y), u, w), (adj(z), adj(w), v))
                      for x1, y1, z1 in zip(xx, yy, zz)]
            yield matrix


def check_leaf(radius, vertices, bases, coeffs):
    count=0
    for block in restricted_blocks(radius,vertices,bases,coeffs):
        positive(block)
        count+=1
    return count


def verify(radius,path):
    """Check a chain of five-vertex simplexes, each with an edge-bisection tree."""
    if not __debug__:
        raise RuntimeError("Do not suppress assertions")
    cert = json.loads(path.read_text(encoding="ascii"))
    counts = [0,0]
    def visit(vv, node):
        if len(node) == 2:
            coeffs, bases = node
            counts[0] += 1
            counts[1] += check_leaf(radius, vv, bases, coeffs)
            return
        split, left, right = node
        i, j = split
        assert type(i) is type(j) is int and 0 <= i < 5 and 0 <= j < 5 and i != j
        va, vb = vv.copy(), vv.copy()
        va[i] = vb[j] = tuple((x+y)/2 for x,y in zip(vv[i],vv[j]))
        visit(va, left)
        visit(vb, right)
    assert cert and radius>0
    vv = vertices(radius)
    for index, (split, node) in enumerate(cert):
        leaf = vv.copy()
        if index+1 < len(cert):
            i, j, a, b = split
            assert all(type(t) is int for t in split)
            assert 0 <= i < 5 and 0 <= j < 5 and i != j and 0 < a < b
            point = tuple(((b-a)*x+a*y)/b for x, y in zip(vv[i], vv[j]))
            leaf[i] = vv[j] = point
        else:
            assert split is None
        visit(leaf, node)
    print("Rank four excluded through", radius, "using", counts[0], "leaves and",
          counts[1], "restricted positive definite matrices.")


def endpoint(r, path):
    # Chain index 9 (zero based), then right, left, left, right, right.
    # The tested block is vertex zero, site eleven.
    chain=json.loads(path.read_text(encoding="ascii"))
    vv=vertices(r)
    for index,(split,node) in enumerate(chain):
        i,j,a,b=split
        sub=vv.copy()
        sub[i]=vv[j]=tuple(((b-a)*x+a*y)/b for x,y in zip(vv[i],vv[j]))
        if index==9:
            break
    for bit in (1,0,0,1,1):
        ij, left, right=node
        i,j=ij
        sub[ij[bit]]=tuple((x+y)/2 for x,y in zip(sub[i],sub[j]))
        node=right if bit else left
    coeffs,bases=node
    matrix=list(restricted_blocks(r,sub[:1],bases,coeffs))[-1]
    positive(matrix,last_negative=True)
    print("Negative determinant at",r,"for this fixed certificate.")

if __name__ == '__main__':
    data=Path(__file__).with_name("branches.json")
    verify(F("0.2740396030"), data)
    endpoint(F("0.2740396031"), data)
