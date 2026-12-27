"""Exact finite checks for PC-91100. Run with Python 3.10+ and assertions on."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, isqrt
from random import Random


def pattern(p):
    assert p % 4 == 3 and all(p % d for d in range(2, isqrt(p) + 1))
    occupied = {i * i % p for i in range(1, p)}
    c = [int(i in occupied) for i in range(p)]
    s = [c[i] - c[i - 1] for i in range(p)]
    pairs = [(j, (1 - j) % p) for j in range(2, p)
             if s[j] and j < (1 - j) % p]
    assert all(s[i] == s[j] for i, j in pairs)
    assert len(pairs) == (p - 3) // 4
    R = (p + 1) // 4
    bits = sum(a << i for i, a in enumerate(c))
    for m in range(p):
        assert (bits & ((bits | bits << p) >> m)).bit_count() == R - 1 + R * (m == 0)
    assert sum(map(abs, s)) == 2 * R
    return c, s, pairs


def energy(p, S):
    r = Counter((j - i) % p for i in S for j in S)
    return sum(v * v for v in r.values())


def check_expectations(p):
    """Compare sampling by pairs with the exact quadruple inclusion formula."""
    _, _, pairs = pattern(p)
    M = len(pairs)
    group = {j: a for a, pair in enumerate(pairs) for j in pair}
    count = Counter()
    for i, j, u in product(group, repeat=3):
        v = (j - i + u) % p
        if v in group:
            count[len({group[i], group[j], group[u], group[v]})] += 1
    for k in range(1, M + 1):
        total = sum(energy(p, sum(sample, ())) for sample in combinations(pairs, k))
        assert total == sum(n * comb(M - d, k - d)
                            for d, n in count.items() if k >= d)
        assert Q(total, comb(M, k)) <= 16 * (k * k + Q(k**4, p))
    return 2**M - 1


def sweep(p, s, S, k):
    """Integrate the centered overlap using all directed endpoint differences."""
    w, N = 4 * k, 4 * k * p
    ends = sorted(((w * j - sj * (j in S)) % N, sj)
                  for j, sj in enumerate(s) if sj)
    assert all((x - ends[i - 1][0]) % N >= w - 2 and sj == -ends[i - 1][1]
               for i, (x, sj) in enumerate(ends))
    assert sum((x - ends[i - 1][0]) % N for i, (x, sj) in enumerate(ends)
               if sj == -1) == N // 2
    jumps = Counter()
    for x, sx in ends:
        for y, sy in ends:
            jumps[(y - x) % N] -= sx * sy
    t, z, slope, integral = 0, N // 4, -len(ends) // 2, 0
    for step in sorted(set(jumps) - {0}) + [N]:
        next_z = z + slope * (step - t)
        integral += (step - t) * (z * z + z * next_z + next_z * next_z)
        z, t = next_z, step
        slope += jumps[step % N]
    assert z == N // 4 and slope == -len(ends) // 2
    return Q(integral, 3 * N**3)


def direct(c, s, S, k):
    """Independent cyclic bit counts on every fine cell, with no Fourier cutoff."""
    p, w = len(c), 4 * k
    N, R = p * w, (p + 1) // 4
    q = (1 << w) - 1
    base = sum(q << (w * j) for j, cj in enumerate(c) if cj)
    added = sum(1 << ((w * j - (s[j] == 1)) % N) for j in S)
    reflected = sum(1 << ((w - 1 - i) % N) for i in range(N) if (added >> i) & 1)
    assert not (added & base or reflected & added)
    new = base | added
    assert new.bit_count() == N // 2
    A = [sum(s[j] * s[j - m] for j in S) for m in range(p)]
    v = [s[j] * (j in S) for j in range(p)]
    assert sum(x * x for x in A) == R * sum((v[i] - v[i - 1])**2 for i in range(p))

    def corr(a, b):
        double = b | (b << N)
        return [(a & (double >> t)).bit_count() for t in range(N)]

    # Every centered overlap below is scaled by 4 N^2.
    scale = 4 * N**2
    F = [4 * N * n - N**2 for n in corr(new, new)]
    F0 = [4 * N * n - 4 * base.bit_count()**2 for n in corr(base, base)]
    D = [8 * k * w - 2 * N * n for n in corr(q, added | reflected)]
    V = [2 * N * (a - b) for a, b in zip(corr(base, added), corr(base, reflected))]
    T = [V[t] + V[-t] for t in range(N)]
    U = [4 * N * n - 4 * (2 * k)**2 for n in corr(added, added)]
    for t in range(N):
        assert V[t] == (-2 * N * A[t // w] if t % w == 0 else 0)
        assert F[t] - F0[t] == D[t] + T[t] + U[t]
        if t <= w - 2:
            assert F[t] == N**2 - 4 * N * R * t
    assert sum(D) == sum(T) == sum(U) == 0

    def norm2(values):
        # Piecewise linear interpolation is exact for fine-grid cell indicators.
        num = sum(2 * x * x + x * values[t - 1] for t, x in enumerate(values))
        return Q(num, 3 * N * scale**2)

    h = Q(1, N)
    assert norm2(D) <= 4 * k * h**2 / p
    assert norm2(T) <= 4 * norm2(V) <= 16 * R * k * h**3 / 3
    assert norm2(U) <= 4 * h**3 * energy(p, S)
    return norm2(F)


def bracket(R):
    """Rational bounds on L_R via monotonicity in a on [0,1/2]."""
    scale = 10**40
    r = isqrt((R - 1) * scale**2 // R)

    def L(x):
        a = Q(scale - x, 2 * scale)
        return R**2 * (2 * a**3 / 3 - a**4)

    return L(r + 1), L(r)


def run():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    tests = sum(check_expectations(p) for p in (7, 11, 19, 23, 31, 43, 47))
    print("Pair subsets checked in exact expectation tests:", tests)
    for p in (7, 11, 19, 23, 31):
        c, s, pairs = pattern(p)
        for k in range(1, len(pairs) + 1):
            S = set(sum(pairs[:k], ()))
            assert sweep(p, s, S, k) == direct(c, s, S, k)
    print("Small direct comparisons passed for all prefix sizes at p=7,11,19,23,31")
    print("    p     k     energy    p^(10/3) gap     p^(13/4) gap    direct")
    for p in (79, 127, 251, 503, 1019, 2039, 4091):
        c, s, pairs = pattern(p)
        k = max(i for i in range(p) if i**3 <= p**2)
        rng = Random(p)
        samples = (set(sum(rng.sample(pairs, k), ())) for _ in range(4))
        S = min(samples, key=lambda a: energy(p, a))
        A = energy(p, S)
        assert A <= 16 * (k * k + Q(k**4, p))
        I = sweep(p, s, S, k)
        if p <= 127:
            assert I == direct(c, s, S, k)
        lo, hi = bracket((p + 1) // 4)
        assert 0 < I - hi <= I - lo and hi - lo < Q(1, 10**35)
        gap = float(I - hi)  # Only the displayed scales use floating point.
        print(f"{p:5} {k:5} {A:10} {gap * p**(10/3):15.9f} {gap * p**3.25:16.9f}"
              f"    {'yes' if p <= 127 else '-'}")
    print("All checks passed.")


if __name__ == "__main__":
    run()
