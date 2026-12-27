"""Exact 4 by 4 certificate for the lower bound in PC-91111.

Run python -B check.py with Python 3 and NumPy.  Generation uses signed
64-bit integers.  Replay starts from the generated table as ordinary Python
integers and computes every inequality anew by counting bad edges.
"""

import hashlib
from itertools import product

import numpy as np


K = 10_000
B = 209 * K
CENTER = tuple(product(range(2), repeat=2))
SITES = CENTER + tuple(sorted(set(product(range(-1, 3), repeat=2)) - set(CENTER)))
CONTRARIANS = {(0, 0), (1, 1)}
N = 1 << 16
SHA = "049f1230366a5d0b2da2b6e606a26e6340d3366043beb75ffd3801ce12d080f1"


def generate():
    masks = np.arange(N, dtype=np.int64)
    spin = [1 - 2 * ((masks >> i) & 1) for i in range(16)]
    flat = ((masks >> 4) == 0) | ((masks >> 4) == 4095)
    a = (spin[0] != spin[4]).astype(np.int64) + (spin[3] != spin[4])
    b = (spin[1] != spin[4]).astype(np.int64) + (spin[2] != spin[4])
    table = np.array([[0, -370, -396], [-1182, -1319, -1140],
                      [-2292, -2148, -1716]], dtype=np.int64)
    base = K * table[a, b]
    value = np.where(flat, base, base - B)

    rows = []
    for i, (x, y) in enumerate(SITES):
        nbr = [j for j, (u, v) in enumerate(SITES) if abs(u-x) + abs(v-y) == 1]
        h = sum(spin[j] for j in nbr)
        c = (x, y) in CONTRARIANS
        m = 4 - len(nbr)
        options = []
        for outside_sum in range(-m, m + 1, 2):
            g = (1 if c else -1) * spin[i] * (h + outside_sum)
            options.append((1 + np.sign(g), B * (3 if c else 1) * np.maximum(g, 0)))
        rows.append((masks ^ (1 << i), options))

    for _ in range(256):
        # With this check all products and sums below have magnitude < 2**39.
        if value.min() < -10**9 or value.max() > 10**9:
            raise ArithmeticError("unexpected size in generation")
        gap = np.full_like(value, -288 * K)
        for dest, options in rows:
            delta = value[dest] - value
            gap += np.minimum.reduce([rate * delta + gain for rate, gain in options])
        value = np.where(flat, base, value + (gap - 4*K) // 32)
    return value.tolist()


def replay(value):
    if len(value) != N or not all(type(t) is int for t in value):
        raise ValueError("wrong table format")
    neighbors = []
    for x, y in SITES:
        nn = {(x+1,y), (x-1,y), (x,y+1), (x,y-1)}
        bits = sum(1 << j for j, site in enumerate(SITES) if site in nn)
        neighbors.append((bits, 4 - bits.bit_count()))

    mixed = []
    flat = []
    for z in range(N):
        gap = -288*K
        for i, (bits, outside) in enumerate(neighbors):
            different = ((~z if z & (1 << i) else z) & bits).bit_count()
            anti = i in (0, 3)
            bad = bits.bit_count() - different if anti else different
            delta = value[z ^ (1 << i)] - value[z]
            # j counts bad exterior edges. At b=2 the rate doubled is 1.
            choices = []
            for j in range(outside + 1):
                b = bad + j
                if b < 2:
                    choices.append(0)
                elif b == 2:
                    choices.append(delta)
                else:
                    choices.append(2 * delta + B * (3 if anti else 1) * (2*b - 4))
            gap += min(choices)
        if (z >> 4).bit_count() in (0, 12):
            flat.append(gap)
        else:
            mixed.append(gap)

    if len(flat) != 32 or set(flat) != {0}:
        raise ArithmeticError("uniform ring check failed")
    if len(mixed) != 65_504 or 80 * min(mixed) < 2 * B:
        raise ArithmeticError("mixed ring check failed")
    digest = hashlib.sha256(b"".join(v.to_bytes(8, "little", signed=True)
                                     for v in value)).hexdigest()
    print("uniform ring", len(flat), min(flat), max(flat))
    print("mixed ring", len(mixed), min(mixed), max(mixed))
    print("table min, max, sum", min(value), max(value), sum(value))
    print("sha256", digest)
    if digest != SHA or max(map(abs, value)) > 11*B:
        raise ArithmeticError("unexpected table")


def overlap_count():
    block = set(SITES)
    outside_pairs = []
    for u, v in product(range(-3, 4), repeat=2):
        for d in (0, 1):
            pair = {(u, v+d), (u+1, v+1-d)}
            if not block.intersection(pair):
                outside_pairs.append(pair)
    if len(outside_pairs) != 52:
        raise ArithmeticError("overlap count failed")
    print("candidate shifts with both extra sites outside", len(outside_pairs))


def center():
    # Verify (6) and the uniform-ring identity in (8) without fractions.
    v = [[0, -370, -396], [-1182, -1319, -1140], [-2292, -2148, -1716]]
    # 4*209*W = 4*209*(V/B) + 209*sum of edge products.
    # The ring is fixed plus, up to the common change of sign.
    def w(a, b):
        products = (2-2*a)*(2-2*b) + 2*(4-2*a-2*b)
        return 4*v[a][b] + 209*products

    for a, b in product(range(3), repeat=2):
        steps = [(1, 0, (2-a)*(2-int(b == 2))),
                 (-1, 0, a*int(b == 2)),
                 (0, 1, (2-b)*int(a == 2)),
                 (0, -1, b*(2-int(a == 2)))]
        anti = (2-a)*(4-2*b)
        align = b*(4-2*a)
        lhs = 209*(3*anti+align)
        other = 8*209*2*anti
        for da, db, rate2 in steps:
            if rate2:
                lhs += rate2 * (v[a+da][b+db] - v[a][b])
                other += rate2 * (w(a+da, b+db) - w(a, b))
        if lhs != 2*144 or other != 8*144:
            raise ArithmeticError("uniform-ring center identity failed")
    print("both center identities verified in all 9 rows")


def stripe():
    # Evaluate the generator on each reflected pair of configurations.
    # For L=6 the spins at -3 and 3 coincide. All larger tori use at most
    # seven independent spins in these tests.
    for length in (6, 7):
        for row in product((-1, 1), repeat=length):
            def spin(i):
                return row[i % length]

            def gain(i):
                sign = 1 if i == 0 else -1
                return sign * spin(i) * (spin(i-1) + spin(i+1))

            def corr(i, j):
                return spin(i)*spin(j) + spin(-i)*spin(-j)

            def drift(i, j):
                # Twice the generator of the reflection sum of products.
                result = 0
                for a, b in ((i, j), (-i, -j)):
                    for site in (a, b):
                        g = gain(site)
                        rate2 = 2 if g > 0 else int(g == 0)
                        result -= 2 * spin(a)*spin(b) * rate2
                return result

            x, z, u = corr(0, 1), corr(-1, 1), corr(0, 2)
            v, w, k = corr(-1, 2), corr(0, 3), corr(1, 2)
            a, b, c = drift(0, 1), drift(-1, 1), drift(0, 2)
            if (a, b, c) != (u-z-4*x, 2*(v+x)-4*z, w-v+x-k-4*u):
                raise ArithmeticError("stripe generator identity failed")
            if 4*max(0, gain(0)) != 2 + 2*x + z:
                raise ArithmeticError("stripe reward failed")
            if 34*(2*x+z) != 5*w + 2*v - 5*k - 20*a - (7*b)//2 - 5*c:
                raise ArithmeticError("stripe elimination failed")
    print("stripe identities verified at lengths 6 and 7")


if __name__ == "__main__":
    replay(generate())
    overlap_count()
    center()
    stripe()
