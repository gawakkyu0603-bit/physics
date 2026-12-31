"""PC-91580. Standalone integer verifier. Run python check.py (Python 3.10+)."""
from collections import Counter
from functools import cache
from itertools import combinations, permutations
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

SCALE = 10**6
FULL = (1 << 16)-1
FOUR = range(4)
PERMS = list(permutations(FOUR))


def odd(p):
    return sum(a > b for i, a in enumerate(p) for b in p[i+1:]) % 2


def tables():
    """The 60 rows of twice the stabilizer expectations of A_i tensor A_j."""
    for r in combinations(FOUR, 2):
        for c in combinations(FOUR, 2):
            yield tuple(2*int(i in r and j in c) for i in FOUR for j in FOUR)
    for p in PERMS:
        yield tuple(2*int(p[i] == j) if odd(p) else 1-2*int(p[i] == j)
                    for i in FOUR for j in FOUR)


def all_sums():
    # Index each row by an arbitrary subset of the 16 sites.
    for row in tables():
        sums = [0]
        for t in row:
            sums.extend([s+t for s in sums])
        yield sums


GROUP = [tuple((4*j+i if swap else 4*i+j) for i in a for j in b)
         for a in PERMS for b in PERMS if odd(a) == odd(b) for swap in (False, True)]


def bits(q):
    return [i for i in range(16) if (q >> i) & 1]


def image(indices, g):
    return sum(1 << g[i] for i in indices)


def submasks(q):
    z = q
    while True:
        yield z
        if not z:
            return
        z = (z-1) & q


def cases():
    # Least first mask, then least second mask under the first one's stabilizer.
    seen = set()
    for x in range(FULL+1):
        if x.bit_count() != 6 or x in seen:
            continue
        indices = bits(x)
        images = [image(indices, g) for g in GROUP]
        seen.update(images)
        subgroup = [g for g, u in zip(GROUP, images) if u == x]
        for y in sorted(x | z for z in submasks(FULL ^ x) if z.bit_count() == 4):
            indices = bits(y)
            if min(image(indices, g) for g in subgroup) == y:
                yield x, y


def domain(x, y):
    return sorted(set(submasks(x)) | {x | z for z in submasks(y ^ x)}
                  | {y | z for z in submasks(FULL ^ y)})


# Matrix entries are Gaussian integers (real, imaginary).
def multiply(a, b):
    x, y = a
    u, v = b
    return x*u-y*v, x*v+y*u


def twice_A(s):
    x, y, z = s
    return (((1+z, 0), (x, -y)), ((x, y), (1-z, 0)))


SINGLE = [twice_A(s) for s in [(1, 1, 1), (-1, -1, 1), (1, -1, -1), (-1, 1, -1)]]
POINTS = [tuple(multiply(a[r//2][s//2], b[r%2][s%2]) for r in FOUR for s in FOUR)
          for a in SINGLE for b in SINGLE]
MINORS = [(k, -1 if odd(p) else 1, tuple(4*i+j for i, j in zip(I, p)))
          for k in range(1, 5) for I in combinations(FOUR, k) for p in permutations(I)]


def characteristic(*masks):
    """Coefficients of det(t I - 4 SCALE sum H_q) in descending order."""
    entries = [POINTS[i] for q in masks for i in bits(q)]
    matrix = [(sum(a[j][0] for a in entries), sum(a[j][1] for a in entries))
              for j in range(16)]
    re, im = [1, 0, 0, 0, 0], [0]*5
    for k, sign, indices in MINORS:
        product = (sign * (-SCALE)**k, 0)
        for j in indices:
            product = multiply(product, matrix[j])
        re[k] += product[0]
        im[k] += product[1]
    assert not any(im)
    return re  # includes SCALE^k in coefficient k


def sign(a, b):
    """Sign of a + b sqrt(3), with integer a,b."""
    if a >= 0 and b >= 0:
        return int(a+b > 0)
    if a <= 0 and b <= 0:
        return -1
    diff = a*a-3*b*b
    return (1 if a > 0 else -1) * (int(diff > 0)-int(diff < 0))


def shifted_signs(poly, u, n=1):
    # Horner shift t -> t + 4*u + 4*n*SCALE*sqrt(3).
    a, b = 4*u, 4*n*SCALE
    c = [(1, 0)]
    for h in poly[1:]:
        d = [(h, 0)] + c
        for j, (x, y) in enumerate(c):
            r, s = d[j]
            d[j] = r+a*x+3*b*y, s+a*y+b*x
        c = d
    return [sign(x, y) for x, y in c]


def spectral_bounds():
    # The entries below are certified upper bounds on SCALE*(F(q)-sqrt(3)).
    u = [None]*(FULL+1)
    exact = set()
    representatives = []
    for q in range(FULL+1):
        if u[q] is not None:
            continue
        representatives.append(q)
        poly = characteristic(q)
        lo, hi = -32*SCALE, 32*SCALE
        while hi-lo > 1:
            mid = (hi+lo)//2
            if min(shifted_signs(poly, mid)) >= 0:
                hi = mid
            else:
                lo = mid
        signs = shifted_signs(poly, hi)
        assert min(signs) >= 0 and min(shifted_signs(poly, hi-1)) < 0
        indices = bits(q)
        orbit = {image(indices, g) for g in GROUP}
        for z in orbit:
            assert u[z] is None
            u[z] = hi
        if not signs[0]:
            exact.update(orbit)
    assert None not in u
    return u, exact, representatives


def read_tree(lines, active, u, totals, stats, depth=0):
    data = next(lines).split()
    stats['depth'] = max(stats['depth'], depth)
    if data[0] == "B":
        i, j = map(int, data[1:])
        assert 0 <= i < 16 and 0 <= j < 16 and i != j
        stats['splits'] += 1
        for r, s in ((i, j), (j, i)):
            child = [q for q in active if (q & (1 << r)) or not (q & (1 << s))]
            assert 0 < len(child) < len(active)
            read_tree(lines, child, u, totals, stats, depth+1)
        return
    assert data[0] == "L" and len(data) >= 3 and len(data) % 2 == 1
    weights = []
    for pos in range(1, len(data), 2):
        i, n = int(data[pos]), int(data[pos+1])
        assert 0 <= i < 60 and n > 0
        weights.append((totals[i], n))
    mass = sum(n for _, n in weights)
    for q in active:
        assert SCALE*sum(row[q]*n for row, n in weights) >= 2*mass*u[q]
    stats['leaves'] += 1
    stats['tests'] += len(active)


def verify_tree(path, u, totals):
    stats = Counter()
    with path.open(encoding="ascii") as lines:
        for x, y in cases():
            assert next(lines).split() == ["R", str(x), str(y)]
            active = domain(x, y)
            assert len(active) == 142
            stats['roots'] += 1
            read_tree(lines, active, u, totals, stats)
        assert next(lines, None) is None
    for name in ('roots', 'splits', 'leaves', 'depth', 'tests'):
        print(name, stats[name])


def equality(u, exact, representatives, totals):
    # The 16 witnesses have ones at one chosen site and on the opposite 3x3.
    targets = {sum(1 << (4*i+j) for i in FOUR for j in FOUR if (i == a) == (j == b))
               for a in FOUR for b in FOUR}
    assert len(targets) == 16 and targets <= exact
    for m in targets:
        assert u[m] == 4*SCALE and max(row[m] for row in totals) == 8
        assert shifted_signs(characteristic(m), u[m])[1] > 0
    other = sorted(exact-targets)
    good = {m: {i for i, row in enumerate(totals) if SCALE*row[m] > 2*u[m]}
            for m in other}
    counts = Counter()

    @cache
    def compatible(m, n):
        # Nested masks can share a maximizing state only at a zero determinant.
        return shifted_signs(characteristic(m, n), u[m]+u[n], n=2)[0] == 0

    def extend(m, candidates, common, length):
        assert common
        counts[length] += 1
        more = [z for z in candidates if (m & z) == m and z != m and compatible(m, z)]
        for z in more:
            extend(z, more, common & good[z], length+1)

    for m in representatives:
        if m in good:
            extend(m, other, good[m], 1)
    print("equality chain counts by length", sorted(counts.items()))
    print("maximizer masks", len(targets))


def main():
    assert len(set(GROUP)) == 576
    assert len(set(tables())) == 60
    totals = list(all_sums())
    u, exact, representatives = spectral_bounds()
    print("mask orbits", len(representatives))
    print("masks with unrounded bound", len(exact))
    verify_tree(Path(__file__).with_name("certificate.txt"), u, totals)
    equality(u, exact, representatives, totals)
    print("PASS")


if __name__ == "__main__":
    main()
