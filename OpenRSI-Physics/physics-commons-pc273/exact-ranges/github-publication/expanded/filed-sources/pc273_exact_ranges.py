# SPDX-License-Identifier: Apache-2.0
"""Exact upper witnesses. The universal lower bound is external (Abylkairov)."""
from fractions import Fraction as F

def features(tp):
    # (x, Re y, Im y) for the unnormalized labels
    labels = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0), (1, 0, 1)]
    rows = []
    for x, u, v in labels[1:] if tp else labels:
        norm2 = x*x + u*u + v*v if tp else 1
        r = [F(z, norm2) for z in (x*x, u*u + v*v, x*u, x*v)]
        if tp:
            assert r[0] + r[1] == 1
        rows.append(r if tp else [F(1), *r])
    return rows

def invert(a):
    m = len(a)
    b = [row[:] + [F(i == j) for j in range(m)] for i, row in enumerate(a)]
    for i in range(m):
        pivot = next(j for j in range(i, m) if b[j][i])
        b[i], b[pivot] = b[pivot], b[i]
        p = b[i][i]
        b[i] = [x/p for x in b[i]]
        for j in range(m):
            if j != i:
                p = b[j][i]
                b[j] = [x-p*y for x, y in zip(b[j], b[i])]
    return [row[m:] for row in b]


if not __debug__:
    raise RuntimeError("Checks require assertions. Run without -O.")


def main():
    for tp, dims in [(False, range(13, 16)), (True, range(10, 13))]:
        a = features(tp)
        m = len(a)
        inverse = invert(a)
        # At every label s, each recovered projector has value 0 or 1.
        for s in range(m):
            for j in range(m):
                assert sum(a[s][l]*inverse[l][j] for l in range(m)) == (s == j)
        for n in dims:
            q, r = divmod(n, m)
            sizes = [q + (j < r) for j in range(m)]
            assert sum(sizes) == n and min(sizes) > 0
            assert n >= 3*m-2 and max(sizes) == 3
            print(f"TP={tp}, n={n}, blocks={sizes}, guaranteed_dimension=3")


if __name__ == "__main__":
    main()
