"""Independent verifier for the PC-91580 tree certificate. Python 3.10+."""
from hashlib import sha256
from itertools import combinations, permutations, product
from math import comb
from pathlib import Path
import sys


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def odd(perm):
    return sum(a > b for a, b in combinations(perm, 2)) % 2


p4 = tuple(permutations(range(4)))
pairs = tuple(combinations(range(4), 2))


# Gaussian integers, stored as (real, imaginary). Matrices are row-major.
def gsum(values):
    r = s = 0
    for a, b in values:
        r += a
        s += b
    return r, s


def gmul(x, y):
    a, b = x
    c, d = y
    return a*c - b*d, b*c + a*d


def tensor(x, y):
    return tuple(gmul(x[2*(i//2)+j//2], y[2*(i%2)+j%2])
                 for i in range(4) for j in range(4))


def multiply(x, y):
    return tuple(gsum(gmul(x[4*i+k], y[4*k+j]) for k in range(4))
                 for i in range(4) for j in range(4))


def frames():
    twice = []
    for q, p in product(range(2), repeat=2):
        x, y, z = (-1)**p, (-1)**(q+p), (-1)**q
        twice.append(((1+z, 0), (x, -y), (x, y), (1-z, 0)))
    return [tensor(a, b) for a in twice for b in twice]


def projector_table(frame):
    z, a, b = (0, 0), (1, 0), (-1, 0)
    pauli = ((a, z, z, a), (z, a, a, z), (z, (0, -1), (0, 1), z), (a, z, z, b))
    identity, *operators = [tensor(s, t) for s in pauli for t in pauli]
    projectors = set()
    for x, y in combinations(operators, 2):
        xy = multiply(x, y)
        if xy != multiply(y, x):
            continue
        for e, f in product((-1, 1), repeat=2):
            # 4 times the joint eigenprojector of x, y.
            projectors.add(tuple(gsum([i, gmul((e, 0), p), gmul((f, 0), q),
                                        gmul((e*f, 0), pq)])
                                 for i, p, q, pq in zip(identity, x, y, xy)))
    check(len(projectors) == 60, "projector count")
    table = {}
    for s in projectors:
        row = []
        for h in frame:
            r, im = gsum(gmul(s[4*i+j], h[4*j+i]) for i in range(4) for j in range(4))
            check(im == r % 8 == 0, "nonintegral projector score")
            row.append(r // 8)  # 2 Tr(tau (A x A))
        # Assign only the row labels according to the certificate convention.
        support = [(k//4, k % 4) for k, v in enumerate(row) if v == 2]
        rows, cols = (tuple(sorted({p[j] for p in support})) for j in (0, 1))
        if len(rows) == len(cols) == 2:
            check(set(row) == {0, 2} and len(support) == 4, "bad product row")
            label = 6*pairs.index(rows) + pairs.index(cols)
        else:
            special = 2 if support else -1
            check(set(row) == ({0, 2} if support else {-1, 1}), "bad Bell row")
            indices = [k for k, v in enumerate(row) if v == special]
            check([k//4 for k in indices] == list(range(4)), "bad permutation row")
            perm = tuple(k % 4 for k in indices)
            check(odd(perm) == bool(support), "Bell parity")
            label = 36 + p4.index(perm)
        table[label] = row
    check(set(table) == set(range(60)), "incomplete labels")
    return table


def actions():
    def lut(images):
        result = [0]
        for k in images:
            result.extend([n | (1 << k) for n in result])
        return result
    for a, b in product(p4, repeat=2):
        if odd(a) != odd(b):
            continue
        for swap in (False, True):
            seq = [4*b[j]+a[i] if swap else 4*a[i]+b[j]
                   for i in range(4) for j in range(4)]
            yield lut(seq[:8]), lut(seq[8:])


def image(mask, lo, hi):
    return lo[mask & 255] + hi[mask >> 8]


def mask_orbits(group):
    rep = [None] * (1 << 16)
    for s in range(1 << 16):
        if rep[s] is None:
            for lo, hi in group:
                t = image(s, lo, hi)
                check(rep[t] in (s, None), "mask orbit collision")
                rep[t] = s
    return rep


def subsets(mask):
    s = mask
    while s:
        yield s
        s = (s-1) & mask
    yield 0


def verify_tree(data, group, rep, table):
    # No canonical ordering of roots is assumed. Count all disjoint orbits.
    roots, total, counts, bound = set(), 0, [0, 0, 0], {}
    records = iter(data.decode("ascii").splitlines())

    def visit(masks):
        tag, *payload = next(records).split()
        vals = list(map(int, payload))
        if tag == "B":
            i, j = vals
            check(0 <= i < 16 and 0 <= j < 16 and i != j, "invalid comparison")
            counts[0] += 1
            for a, b in ((i, j), (j, i)):
                visit([q for q in masks if (q >> a & 1) >= (q >> b & 1)])
        else:
            check(tag == "L" and vals and len(vals) % 2 == 0, "invalid leaf record")
            weights = list(zip(vals[::2], vals[1::2]))
            check(all(0 <= j < 60 and n > 0 for j, n in weights), "invalid mixture")
            counts[1] += 1
            counts[2] += len(masks)
            denominator = 2*sum(n for j, n in weights)
            scores = [sum(n*table[j][i] for j, n in weights) for i in range(16)]
            for q in masks:
                a = sum(v for i, v in enumerate(scores) if q >> i & 1)
                s = rep[q]
                if s not in bound or a * bound[s][1] < denominator * bound[s][0]:
                    bound[s] = (a, denominator)

    for line in records:
        tag, x, y = line.split()
        x, y = int(x), int(y)
        check(tag == "R" and 0 <= x <= y < 65536 and x & y == x, "bad root")
        check(x.bit_count() == 6 and y.bit_count() == 10, "bad root sizes")
        orbit = {(image(x, lo, hi), image(y, lo, hi)) for lo, hi in group}
        key = min(orbit)
        check(key not in roots, "repeated root orbit")
        roots.add(key)
        total += len(orbit)
        masks = set(subsets(x)) | {x | q for q in subsets(y ^ x)}
        masks |= {y | q for q in subsets(65535 ^ y)}
        check(len(masks) == 142, "bad prefix count")
        visit(list(masks))
    check(total == comb(16, 10)*comb(10, 6), "missing root orbits")
    check(set(bound) == set(rep), "missing prefix orbit")
    print("root orbits, root pairs, splits, leaves, mask tests:", len(roots), total, *counts)
    return bound


# Direct principal minors in Z[sqrt(3), i]. Each entry is a pair of
# Gaussian integers (c, d) representing c + d sqrt(3).
def mul(x, y):
    a, b = x
    c, d = y
    return (gsum([gmul(a, c), gmul((3, 0), gmul(b, d))]),
            gsum([gmul(a, d), gmul(b, c)]))


def certify(frame, mask, numerator, denominator, count=1):
    matrix = []
    for k in range(16):
        x, y = gsum(h[k] for i, h in enumerate(frame) if mask >> i & 1)
        diag = int(k % 5 == 0)
        matrix.append(((4*numerator*diag - denominator*x, -denominator*y),
                       (4*count*denominator*diag, 0)))
    for bits in range(1, 16):
        idx = tuple(i for i in range(4) if bits >> i & 1)
        a = b = c = d = 0
        for p in permutations(idx):
            value = (((-1)**odd(p), 0), (0, 0))
            for i, j in zip(idx, p):
                value = mul(value, matrix[4*i+j])
            (r, s), (u, v) = value
            a += r
            b += u
            c += s
            d += v
        check(c == d == 0, "nonreal principal minor")
        ok = (a >= 0 and b >= 0) or (a >= 0 and a*a >= 3*b*b) or (b >= 0 and a*a <= 3*b*b)
        check(ok, ("negative principal minor", mask, bits, a, b))
    return a == b == 0  # final bits = 15 gives the determinant


def equality(frame, rep, table, bound, tight):
    # Prefixes with zero slack are the only possible jumps at equality.
    # Compare each possible smallest prefix with ALL its proper supersets
    # among these masks, without any further restrictions from the tree.
    exact = [q for q, s in enumerate(rep) if s in tight]
    targets = {sum(1 << i for i in range(16) if (i//4 == a) == (i%4 == b))
               for a in range(4) for b in range(4)}
    check(set(q for q in exact if rep[q] == 7918) == targets, "target orbit")

    def strict(q):
        a, b = bound[rep[q]]
        scores = [sum(row[i] for i in range(16) if q >> i & 1) for row in table.values()]
        if q in targets:
            check(a == 4*b and max(scores) == 8, "wrong target support")
        return {j for j, row in table.items()
                if b * sum(row[i] for i in range(16) if q >> i & 1) > 2*a}

    seen, count = [], 0
    for q in tight:
        a, b = bound[q]
        common = strict(q)
        for r in exact:
            if q == r or q & r != q:
                continue
            count += 1
            c, d = bound[rep[r]]
            # A shared top eigenstate makes the sum of the two PSD slacks
            # singular. Duplicating the frame retains repeated terms.
            if certify(frame + frame, q | (r << 16), a*d + b*c, b*d, 2):
                seen.append((q, r))
                common &= strict(r)
        if q in targets:
            check(not common and all(x != q for x, y in seen), "extra target pair")
        else:
            check(common, "no common improving projector")
            print("strict row for minimum mask", q, ":", min(common))
    print("singular masks, tested pairs, shared-top pairs:", len(exact), count, seen)
    print("target masks:", len(targets))


def main(filename):
    data = Path(filename).read_bytes()
    print("SHA-256", sha256(data).hexdigest())
    frame = frames()
    table = projector_table(frame)
    group = list(actions())
    rep = mask_orbits(group)
    bound = verify_tree(data, group, rep, table)
    tight = sorted(mask for mask, (a, b) in bound.items() if certify(frame, mask, a, b))
    print("projectors, group order, mask orbits, minors:", len(table), len(group),
          len(bound), 15*len(bound))
    print("singular representatives (mask, size, orbit length, score numerator, denominator):")
    for mask in tight:
        print(mask, mask.bit_count(), rep.count(mask), *bound[mask])
    equality(frame, rep, table, bound, tight)
    print("Verified.")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).with_name("certificate.txt"))

