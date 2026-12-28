"""PC-91119. Offline checks of the constants and block identities in supplement.md.

SPDX-License-Identifier: Apache-2.0
Python >= 3.10. No inputs beyond the standard library.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb


def constants():
    # 2 < e < 3, pi in (3,22/7). Bound log(4/3) by the alternating series.
    pi_lo, pi_hi = 3, F(22, 7)
    log_hi = sum(F((-1)**(i+1), i*3**i) for i in range(1, 6))
    log_lo = log_hi - F(1, 6*3**6)
    assert F(28, 100) < log_lo < log_hi < F(29, 100)
    q = 64**2
    eps = F(1, 2**(q//8))
    assert (8*eps + 4*(1+eps))/(1-eps)**2 <= 16
    assert F(46, q) + 256*pi_hi*eps < F(2, 100)
    # For x>=2, x/(x-1)<=2 and (x+1)/x<=3/2.
    assert F(92, q)*16/2 <= 1 and 128*8*eps <= 1
    assert F(3, 2)**3*eps < 1
    assert F(204, 100)/pi_lo < 1 and 3+4*(24+16) <= 256
    low, high = F(98, 100), F(102, 100)
    b2 = low*log_lo/pi_hi
    b4 = low/16/pi_hi
    d_high = high*(log_hi+F(1, 6))/pi_lo
    assert b2/2 >= F(1, 32) and b2 > F(8, 100) and d_high < F(16, 100)
    assert min(2*b2-d_high, b4) > F(1, 100)
    print("curvature, weighted differences and classical margins: PASS")

    # Suppress w and r after reserving w,r <= tau. At p>=3 sum the tail
    # and include the factor two for the marked part.
    tau, initial = F(1, 10**100), 10**15
    assert F(1, 2**(2*q)) < tau
    assert F(3, 2)**3 * 3**6 / 2**q < F(1, 2)
    assert max(72*2**3*3**12, 4*72*3**3*3**18) <= initial
    M = 10**6
    assert 4*1024 <= M and (3*256*2+256*2) <= M
    assert 1024+256+256 <= 4096 and 32*4096*F(1, 10**9) < F(1, 2)
    assert 2*32*2 == 128

    # b <= B delta/sigma, theta <= T delta/sigma^2, sigma <= 1.
    B, T, Z = 10**3, 10**10, 10**21
    assert 4*128 <= B and 2*3*M*B <= T
    assert 1+2*M*B <= 10**10
    assert 2*(T+T**2+M*B*T) <= Z
    assert 8*(10**10 + Z*F(1, 10**20)) <= 10**12
    assert 10**10 + Z*F(1, 10**20) <= 10**11
    assert 16*Z*initial*tau <= F(1, 64)
    assert 4*initial*tau <= F(1, 10**20)
    assert 8/(1-F(1, 8)) <= 10
    marked = 10**29
    assert initial + 10**12*10*initial <= marked
    assert (initial+marked)*tau <= F(1, 10**9)
    print("lift tail, overlap, inverse, commutators and induction: PASS")

    assert 2/(1-F(1, 32)) <= 3 and 16/(1-F(1, 256)) <= 17
    centered = M**2*marked*B*3*initial + M*Z*17*initial**2
    assert centered <= 10**60
    eta, radius, gamma = F(1, 10**4), F(4, 1000), F(1, 100)
    assert 32*M*(initial+marked)*tau <= eta
    assert (d_high+gamma)*eta < min(radius, gamma-radius)
    resolvent = (d_high+gamma)/(gamma-radius)
    assert resolvent <= 30 and 30/(1-30*eta) <= 100
    assert 10**60 + 100*64*M**2*marked**2 <= 10**75
    print("centering, disk separation, Schur bound and C=10^75: PASS")


def ring(L):
    N = L//2
    mask = (1 << L)-1
    vacuum = sum(1 << i for i in range(0, L, 2))
    vacua = (vacuum, mask ^ vacuum)
    dipoles = {v ^ (1 << i) ^ (1 << ((i+1) % L))
               for v in vacua for i in range(L)}
    assert len(dipoles) == 2*L

    def rotate(x, k):
        return ((x << k) & mask) | (x >> (L-k))

    # Integer pair kernel unrelated to the analytic curvature bound. Its
    # antipodal first step is nonzero, making the half weight observable.
    W = [min(k, L-k)**2 for k in range(L)]
    weights = [W[j-1]+W[j+1]-2*W[j] for j in range(2, N+1)]
    assert weights[-1] % 2 == 0 and weights[-1] != 0
    weights[-1] //= 2

    def twice_pair(x):
        return sum(W[k]*(x & rotate(x, k)).bit_count() for k in range(1, L))

    base = twice_pair(vacuum)
    total = other = 0
    for sites in combinations(range(L), N):
        x = sum(1 << j for j in sites)
        Bx = L - (x ^ rotate(x, 1)).bit_count()
        counts = [0]*L
        costs = []
        for j in range(1, N+1):
            row = rotate(x, L-j+1)
            for i in range(L):
                counts[i] += (row >> i) & 1
            if j >= 2:
                twice_cost = sum((t-j//2)*(t-(j+1)//2) for t in counts)
                assert twice_cost % 2 == 0
                costs.append(twice_cost//2)
        assert all(f >= 0 for f in costs)
        assert 2*costs[0] == Bx
        assert 2*sum(b*f for b, f in zip(weights, costs)) == twice_pair(x)-base
        if x in vacua:
            assert all(f == 0 for f in costs)
        elif x in dipoles:
            assert Bx == 2
            assert costs == [int(j % 2 == 0) for j in range(2, N+1)]
        elif Bx == 2:
            assert min(costs[::2]) >= 1 and costs[2] == 2
            other += 1
        else:
            assert Bx >= 4
        total += 1
    assert total == comb(L, N)
    print(f"L={L}: {total} words, {len(dipoles)} dipoles, {other} other B=2, PASS")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    constants()
    for length in (12, 14, 16, 18):
        ring(length)
    print("Finite checks only. The uniform estimate is analytic.")
