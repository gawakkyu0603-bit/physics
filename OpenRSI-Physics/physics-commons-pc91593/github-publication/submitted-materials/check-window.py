# SPDX-License-Identifier: Apache-2.0
"""Posterior lists and Jensen tail certificates. Python 3, standard library."""
from fractions import Fraction as F
from itertools import product
from math import comb


def require(ok):
    if not ok:
        raise ArithmeticError("window check failed")


def tables():
    tests = 0
    for a in product(range(3), repeat=6):
        if sum(a) == 0:
            continue
        marg = [sum(a[b::2]) for b in range(2)]
        for m in range(3):
            M = 1 << m
            for b, total in enumerate(marg):
                if not total:
                    continue
                # Posterior threshold and an injective index for included x.
                labels = [x for x in range(3) if M*a[2*x+b] >= total]
                require(len(labels) <= M)
                for j, x in enumerate(labels):
                    require(labels.index(x) == j)
            for gamma in (1, 2, 3):
                # Maximize the averaged squared tail term over all
                # deterministic row channels, the extreme points.
                K = M * (1 << gamma)
                def tail(b,x):
                    z = a[2*x+b]
                    return z if z*K < marg[b] else 0
                worst = max(tail(0,i)+tail(1,j) for i,j in product(range(3), repeat=2))
                require(F(M*worst, sum(a)) <= F(1, 1 << gamma))
                tests += 1
    return tests


def additive():
    tests = 0
    for n in range(1, 65):
        # P(0)=3/4 and P(1)=1/4. Work in units of 4**(-n).
        classes = [(comb(n,k), 3**(n-k)) for k in range(n+1)]
        require(sum(c*p for c,p in classes) == 4**n)
        for m in range(n+1):
            M = 1 << m
            left, S, q = M, 0, 0
            for c,p in classes:
                take = min(left,c)
                S += take*p
                left -= take
                if c > take:
                    q = p
                    break
            require(left == 0 and M*q <= S <= 4**n)
            W2 = sum(c*p for c,p in classes if p*M >= 4**n)
            require(W2 <= S)
            tests += 1
    return tests


if __name__ == '__main__':
    print('posterior thresholds and worst tail channels:', tables())
    print('binary noise block and budget pairs:', additive())
