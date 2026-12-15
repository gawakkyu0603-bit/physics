# SPDX-License-Identifier: Apache-2.0
"""JSON certificates for finite witnesses. Use --write only to regenerate."""
import json
import sys
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path

from pc273_exact_ranges import features, invert


def det(rows):
    value = F(0)
    for perm in permutations(range(len(rows))):
        term = F(1)
        for i, j in enumerate(perm):
            term *= rows[i][j] * (-1)**sum(k > j for k in perm[:i])
        value += term
    return value


def blocks(n, d):
    q, r = divmod(n, d)
    return [q + (i < r) for i in range(d)]


def recover(rows):
    inverse = invert(rows)
    for i, row in enumerate(rows):
        for j, col in enumerate(zip(*inverse)):
            assert sum(x*y for x, y in zip(row, col)) == int(i == j)
    return dict(rows=rows, determinant=det(rows), projector_coefficients=list(zip(*inverse)))


def perturb(t):
    """Five labels with nonzero first label and unit length on the last four."""
    assert t > 0
    h = (1+t)**2
    rows = [[F(1), h, F(0), F(0), F(0)]] + [[F(1), *r] for r in features(True)]
    assert det(rows) == (1-h)/4
    normalized = [[x/(u+v) for x in (u,v,c,d)] for _,u,v,c,d in rows]
    assert normalized[0] == normalized[1]
    assert normalized[1:] == features(True)
    for group in [rows, [[F(1), *r] for r in normalized]]:
        for _, u, v, c, d in group:
            assert c*c+d*d == u*v
            # Squared moduli after the unitary mixing in the paper.
            p, q = (u+4*v+4*c)/5, (4*u+v-4*c)/5
            assert p+q == u+v and min(p,q) >= F(1,10)
    before = [2]*len(rows)
    merged = {}
    for row, size in zip(normalized, before):
        key = tuple(row)
        merged[key] = merged.get(key, 0)+size
    return dict(t=t, before=recover(rows), after_distinct=recover(normalized[1:]),
                before_sizes=before, after_sizes=list(merged.values()))


def certificate():
    result = {}
    for tp, d in [(False,5),(True,4)]:
        rows = features(tp)
        assert det(rows) == (F(1,4) if tp else 1)
        entry = recover(rows)
        entry["sizes_by_n"] = {str(n): blocks(n,d) for n in range(3*d-2,3*d+1)}
        result["TP" if tp else "arbitrary"] = entry
    result["sharpness_n10"] = [perturb(t) for t in (F(1),F(1,10**6))]
    return result


if __name__ == "__main__":
    path = Path(__file__).with_name("certificates.json")
    data = (json.dumps(certificate(), indent=2, default=str, sort_keys=True)+"\n").encode()
    if sys.argv[1:] == ["--write"]:
        path.write_bytes(data)
    elif sys.argv[1:] or path.read_bytes() != data:
        raise SystemExit("Expected no arguments and matching certificates.json")
    print("Verified six block lists, projector coefficients and two normalization examples.")
