# SPDX-License-Identifier: Apache-2.0
"""All-m threshold plus exact certificates for the two small boundaries."""
from fractions import Fraction as F
from itertools import product
import json
from math import factorial
from pathlib import Path
import sys

from pc99_horodecki_exact import CORR, PAIRS, extension, marginal, ratio, target


def lower(m):
    if type(m) is not int or m < 1:
        raise ValueError("m must be a positive integer")
    q, r = divmod(m-1,3)
    return F(2,3)*(3*F(q,q+1), 1+F(q,q+1)+F(q,q+2), 3*F(q+1,q+2))[r]


def triples(n):
    return [(i,j,n-i-j) for i in range(n+1) for j in range(n-i+1)]


def balanced(m):
    q, r = divmod(m-1,3)
    t = tuple(q+(j<r) for j in range(3))
    return sorted({t[i:]+t[:i] for i in range(3)})


def witness(m, alpha):
    """Explicit expansion is exponential. Use lower(m) for a decision only."""
    alpha = F(alpha)
    if not lower(m) <= alpha <= 5-lower(m):
        raise ValueError("Outside the sharing interval")
    ts = balanced(m)
    multiplicity = factorial(m-1)
    for x in ts[0]:
        multiplicity //= factorial(x)
    return extension(ts, CORR/(len(ts)*multiplicity), alpha)


def inspect(m, alpha):
    terms = witness(m,alpha)
    trace = sum(c*len(s) for c,s in terms)
    assert trace == 1 and all(c >= 0 for c,s in terms)
    mismatch = []
    for slot in range(m):
        mat = marginal(terms,slot)
        mismatch.append(sum(mat[p,q]!=target(alpha,p,q) for p,q in product(PAIRS,repeat=2)))
    assert not any(mismatch)
    return dict(m=m,alpha=alpha,trace=trace,entries_checked=m*81,
                mismatches_by_slot=mismatch,balanced_t=balanced(m),
                weights_and_support_sizes=[(c,len(s)) for c,s in terms])


def certificate():
    costs = [{"t":t, "minus":ratio(t,-1), "plus":ratio(t,1)} for t in triples(4)]
    need = CORR*min(x["minus"] for x in costs)
    have = F(3,21)
    assert need-have == F(2,63)
    return dict(witnesses=[inspect(m,v) for m in [4,5] for v in [lower(m),5-lower(m)]],
                excluded_m5_alpha4=dict(required=need, available=have, gap=need-have,
                                        ratios=costs),
                lower_by_m={str(m):lower(m) for m in range(1,16)})


if __name__ == "__main__":
    path = Path(__file__).with_name("certificates.json")
    data = (json.dumps(certificate(), indent=2, default=str, sort_keys=True)+"\n").encode()
    if sys.argv[1:] == ["--write"]:
        path.write_bytes(data)
    elif sys.argv[1:] or path.read_bytes() != data:
        raise SystemExit("Expected no arguments and matching certificates.json")
    print("Verified four endpoint extensions, all 15 count triples and the m=5 gap.")
