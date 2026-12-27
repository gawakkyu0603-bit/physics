"""PC-91111 cross-check using a physical 4 x 4 array and spin payoffs.
No source data or code from check.py are imported. Run python -B audit.py.
"""

import hashlib
from itertools import product

import numpy as np


K = 10000
B = 209 * K
V = ((0, -370, -396), (-1182, -1319, -1140), (-2292, -2148, -1716))
ANTI = (5, 10)
PRO = (6, 9)
RIM = tuple(i for i in range(16) if i not in ANTI + PRO)
RANK = [5, 9, 6, 10] + sorted(RIM, key=lambda i: (i % 4, i // 4))
VECTORS = ((1, 0), (0, 1), (-1, 0), (0, -1))


def generate():
    """Bit 1 means plus. Bits increase from left to right, then bottom to top."""
    bits = np.arange(65536, dtype=np.uint16)
    val = [(bits >> r) & 1 for r in range(16)]
    same = sum(val[i] for i in RIM)
    mixed = (same > 0) & (same < 12)
    x, y = (sum(val[i] ^ val[0] for i in pair) for pair in (ANTI, PRO))
    u = np.array(V, dtype=np.int64)[x, y] * K - B * mixed

    # Build neighbor information by endpoint increments across horizontal
    # and vertical edges. Count same spins on internal edges only.
    deg = [0] * 16
    agree = np.zeros((16, 65536), dtype=np.int64)
    for i in range(16):
        for j in (i + 1, i + 4):
            if j >= 16 or (j == i + 1 and j % 4 == 0):
                continue
            for a, b in ((i, j), (j, i)):
                deg[a] += 1
                agree[a] += val[a] == val[b]

    # For each of five possible gains, intersect with the attainable range.
    options = []
    for i in range(16):
        pref = -1 if i in ANTI else 1
        wt = 2 - pref
        end = pref * (4 - 2 * agree[i])
        other = end - 2 * pref * (4 - deg[i])
        low, high = np.minimum(end, other), np.maximum(end, other)
        options.append([(np.flatnonzero((low <= g) & (g <= high)), g, wt)
                        for g in (-4, -2, 0, 2, 4)])
    for _ in range(256):
        if np.max(np.abs(u)) >= 10**9:
            raise ArithmeticError("range")
        total = np.full(65536, -292 * K, dtype=np.int64)
        for i in range(16):
            half = u.reshape(-1, 2, 1 << i)
            diff = (half[:, ::-1] - half).reshape(-1)
            best = np.full_like(total, 10**13)
            for idx, g, wt in options[i]:
                if not len(idx):
                    continue
                candidate = (0 if g < 0 else diff[idx] if g == 0
                             else 2 * diff[idx] + B * wt * g)
                best[idx] = np.minimum(best[idx], candidate)
            total += best
        u[mixed] += np.right_shift(total[mixed], 5)

    # Remap only here to compare the digest.
    idx = sum((1 - val[r]) << i for i, r in enumerate(RANK))
    packed = np.empty_like(u, dtype="<i8")
    packed[idx] = u
    digest = hashlib.sha256(packed.tobytes()).hexdigest()
    if digest != "049f1230366a5d0b2da2b6e606a26e6340d3366043beb75ffd3801ce12d080f1":
        raise ValueError(digest)
    print("SHA-256", digest)
    return u.tolist()


def upper(bits):
    # Independent upper bound. Use three corners to choose the rim sign.
    sign = sum((bits >> i) & 1 for i in (0, 3, 12)) >= 2
    a, b = (sum(((bits >> i) & 1) != sign for i in group) for group in (ANTI, PRO))
    edges = a*b + (2-a)*(2-b) + 2*(4-a-b)
    return K*V[a][b] + B*edges//2


def replay(u):
    """All mathematical checks below use unbounded Python integers."""
    h = [upper(bits) for bits in range(65536)]
    neigh = []
    for i in range(16):
        x, y = i % 4, i // 4
        neigh.append([a + 4*b for dx, dy in VECTORS
                      if 0 <= (a := x+dx) < 4 and 0 <= (b := y+dy) < 4])
    low = ([], [])
    high = ([], [])
    reverse = ([], [])
    for z in range(65536):
        spins = [1 if z & (1 << i) else -1 for i in range(16)]
        is_mixed = len({spins[i] for i in RIM}) > 1
        lower = higher = other = -288*K
        for i in range(16):
            tau = -1 if i in ANTI else 1
            flip = z ^ (1 << i)
            internal = [spins[j] for j in neigh[i]]
            lowers, uppers = [], []
            for outside in product((-1, 1), repeat=4-len(internal)):
                adj = tuple(internal) + outside
                gain = tau*(adj.count(-spins[i]) - adj.count(spins[i]))
                rate2 = 2 if gain > 0 else int(gain == 0)
                lowers.append(rate2*(u[flip] - u[z]) + B*(2-tau)*max(gain, 0))
                uppers.append(rate2*(h[flip] - h[z]) + 4*B*int(i in ANTI)*max(gain, 0))
            lower += min(lowers)
            higher += max(uppers)
            other += min(uppers)
        low[is_mixed].append(lower)
        high[is_mixed].append(higher)
        reverse[is_mixed].append(other)
    for name, arr in (("lower", low), ("upper-max", high), ("upper-min", reverse)):
        print(name, [(len(v), min(v), max(v), v.count(min(v))) for v in arr])
        if len(arr[0]) != 32 or set(arr[0]) != {0}:
            raise ValueError(name)
    if min(low[1]) != 55914 or 80*min(low[1]) < 2*B:
        raise ValueError("loss of margin")
    if min(h) < -9*B or max(h) > 6*B or max(max(high[1]), -min(reverse[1])) > 2*B*121:
        raise ValueError("upper bound")
    print("U range and sum", min(u), max(u), sum(u))
    print("H range", min(h), max(h))


def packing():
    for L in range(6, 19):
        def wrap(x, y):
            return x % L, y % L

        def tile(x, y, d):
            block = {wrap(x+i, y+j) for i, j in product(range(-1, 3), repeat=2)}
            pair = {wrap(x, y+d), wrap(x+1, y+1-d)}
            return block, pair

        b0, p0 = tile(0, 0, 0)
        touching = compatible = 0
        for x, y, d in product(range(L), range(L), range(2)):
            b, p = tile(x, y, d)
            if b0.isdisjoint(b) or (x, y, d) == (0, 0, 0):
                continue
            if p.isdisjoint(b0-p0) and p0.isdisjoint(b-p):
                if p.intersection(p0):
                    raise ValueError("shared contrarian")
                compatible += 1
            if p.isdisjoint(b0):
                touching += 1
        if touching > 52 or compatible > touching:
            raise ValueError("packing")
        print("torus", L, "outside candidates", touching, "compatible", compatible)


def isolated_row():
    """Check a pointwise identity for the alternative initial condition."""
    def observables(spin):
        x = spin[0] * (spin[1] + spin[-1])
        z = 2 * spin[1] * spin[-1]
        u = spin[0] * (spin[2] + spin[-2])
        v = spin[-1] * spin[2] + spin[1] * spin[-2]
        w = spin[0] * (spin[3] + spin[-3])
        k = spin[1] * spin[2] + spin[-1] * spin[-2]
        return 40*x + 7*z + 10*u, 10*w - 10*k + 4*v

    for L in range(6, 12):
        for spin in product((-1, 1), repeat=L):
            base, rest = observables(spin)
            lhs = 0
            for i in range(L):
                g = (1 if i == 0 else -1) * spin[i] * (spin[i-1] + spin[(i+1) % L])
                rate2 = int(g == 0) + 2*int(g > 0)
                flipped = spin[:i] + (-spin[i],) + spin[i+1:]
                lhs += rate2 * (observables(flipped)[0] - base)
                if i == 0:
                    lhs += 272 * max(g, 0)
            if lhs != 136 + rest or lhs < 88:
                raise ValueError("row")
        print("row", L, "states", 1 << L)


if __name__ == "__main__":
    packing()
    isolated_row()
    replay(generate())
