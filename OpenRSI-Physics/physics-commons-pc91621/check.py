"""Exact spot checks of crossing identities (PC-91621). Python 3, standard library.
Coordinates are pairings, not a steering feasibility test."""
from itertools import product
from fractions import Fraction as Q


def add(*rows):
    return tuple(map(sum, zip(*rows)))


def mul(s, x):
    return tuple(s * a for a in x)


def grid():
    # Pairings M_ij = x_i(a_j) with both sum relations and zero diagonal.
    # M01 = A, M10 = B, M02 = C, M12 = D. Then
    # Use M20 freely. M33 = 0 forces M20+M21 = M23 = A+B-C-D.
    for a, b, c, d, p in product(range(1, 7), repeat=5):
        if c >= a or d >= b or p >= b or not 0 < a + b - c - d - p < a:
            continue
        x0, x1 = (0,a,c,a-c), (b,0,d,b-d)
        x2 = (p,a+b-c-d-p,0,a+b-c-d)
        x3 = add(x0,x1,mul(-1,x2))
        yield x0,x1,x2,x3


count = signs = 0
for x in grid():
    assert all(sum(r[:2]) == sum(r[2:]) and r[i] == 0 and min(r) == 0
               for i, r in enumerate(x))
    assert add(*x[:2]) == add(*x[2:])
    D = x[2][1] - x[0][3]
    signs += D != 0
    # T(1), T(e), T(f)  with masses m,t,g and cross terms a,b
    # representing y2(e), y0(f). Check coefficients independently.
    for m,t,g,a,b in [(int(i == j) for i in range(5)) for j in range(5)]:
        for j in (0,1):
            # Exchange the two pairs in BOTH lists, hence also in columns.
            x0,x1,x2,x3 = x if j == 0 else tuple(r[2:]+r[:2] for r in x[2:]+x[:2])
            full = add(mul(g,x0),mul(t-g,x2),mul(m-t,x1))
            row = add(mul(a,x0),mul(t-a,x2))
            col = add(mul(b,x0),mul(g-b,x3))
            pair = full[1]+row[2]-row[1]+col[3]-col[1]
            assert pair == (-1)**j * D * (a-b)
            assert x0[2]-x0[1] == -x0[3]
            count += 1

print("Pairing grids with nonzero D",signs)
print("Signed coefficient checks",count)
# Independent test of the scale comparison at dyadic penalties.
cases = 0
for j in range(1,17):
    L = 2**j
    for k in range(2,18):
        points = [(Q(1,3)+Q(1,i+2), Q(i,2**k)) for i in range(17)]
        g, m = min((a+L*b,b) for a,b in points)
        low = min(a+(L//2)*b for a,b in points)
        assert (L//2)*m <= g-low
        cases += 1
print("Dyadic penalty comparisons", cases)
