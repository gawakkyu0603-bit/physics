"""Run with python -I -B check.py. No dependencies or binary floating point.

The arithmetic checks cover the proof constants. The two-atom test is an
independent finite example for section 2 only. It has a unitary multiplier
with nonzero mean and does not model the continuous circle of section 1.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F


def require(condition):
    if not condition:
        raise ArithmeticError("check failed")


def constants():
    require(32 + 2 == 34 and 64 + 2 == 66)
    require(3 * 34 * 66**2 < 2**19)
    require(F(34, 272) == F(1, 8))
    require(F(2, 32**2) == F(1, 512))
    require(2 + 3 * (4 + 8) == 38)
    gain = (1 - F(2, 8) - F(36, 512)) / 38
    require(gain > F(1, 64))
    print("gain coefficient", gain, "> 1/64")

    require(72 * 8**2 == 4608)
    require(1 + F(1024, 512) <= 1024)
    entropy_product = 15 * 4608 * 3 * (15 * 1024)**2
    require(entropy_product < F(5, 2)**40)  # exp(1) > 5/2
    require(41 * 64 + 3 == 2627)
    surplus = F(3, 4) - F(2627, 8192)
    require(surplus > F(1, 3) and F(1, 4) - F(1, 8192) > 0)
    require(F(2 * 2**19 * 64, 2**30) == F(1, 16))
    print("entropy product", entropy_product, "surplus factor", surplus)

    # log 2 < 1, log 4 < 2, log 272 < 7.
    require(272 < F(5, 2)**7)
    for width, inverse in [(1, 4), (2, 1)]:
        # width*s and d=s**2/inverse, with s<=1 and log(1/s)<=1/s.
        require(8192 * width * inverse + 60 + 7 + 8 * (2 + 2) < 33000)
    require(33000 * (1 + 2 * 2) * 2 == 330000)
    print("final constant", 330000**2)


# Pairs represent the real and imaginary parts of complex numbers.
def sub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def dot(x, y):
    return x[0] * y[0] + x[1] * y[1]


def square(x):
    return dot(x, x)


def average(table, weights):
    return tuple(sum(w * table[k][t] for k, w in weights.items())
                 for t in (0, 1))


def law(row):
    return {k: F(count, len(row)) for k, count in Counter(row).items()}


def ordered_test(reverse):
    # Vectors (i^a,i^b), atom masses 3/4 and 1/4, multiplier (1,i).
    v = [(0, 0), (2, 2), (0, 1), (3, 2), (1, 1)]
    roots = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    kinds = range(len(v))
    row = [a for a, count in enumerate([7001, 4002, 1201, 1001, 4204])
           for _ in range(count)]
    if reverse:
        row.reverse()
    n, d = len(row), F(1, 8)
    require(n >= 272 / d**2)
    weights = law(row)

    def kernel(a, b, twist):
        x = roots[(v[a][0] - v[b][0]) % 4]
        y = roots[(v[a][1] - v[b][1] + twist) % 4]
        return tuple(F(3 * x[t] + y[t], 4) for t in (0, 1))

    def potential(w):
        return sum(x * y * kernel(a, b, 0)[0]
                   for a, x in w.items() for b, y in w.items())

    K = {(a, b): kernel(a, b, 1) for a in kinds for b in kinds}
    # This lower bound also includes all reversed type pairs.
    floor = min(map(square, K.values()))
    left = [average([K[a, b] for b in kinds], weights) for a in kinds]
    right = [average([K[a, b] for a in kinds], weights) for b in kinds]
    beta = average(left, weights)
    require(beta == average(right, weights) and floor - square(beta) >= d)
    B = [sub(x, beta) for x in left]
    C = [sub(x, beta) for x in right]
    g = [dot(beta, sub(B[k], C[k])) for k in kinds]
    bins = defaultdict(list)
    for a in row:
        bins[g[a] // (d / 8)].append(a)

    joint = defaultdict(F)
    cell_P = F()
    ties = F()
    for block in bins.values():
        mid = len(block) // 2
        if len(block) % 2:
            a = block[mid]
            ties += F(1, n)
            joint[a, a] += F(1, n)
            cell_P += F(1, n)
        if mid:
            hi, lo = law(block[-mid:]), law(block[:mid])
            # Each cell has rank at most one after subtracting its mean.
            for w in (hi, lo):
                require(len(w) <= 2)
                if len(w) == 2:
                    a, b = w
                    require(2 - 2 * kernel(a, b, 0)[0] > d / 512)
                cell_P += F(mid, n) * potential(w)
            for a, x in hi.items():
                for b, y in lo.items():
                    joint[a, b] += F(2 * mid, n) * x * y

    # The norm-maximizing projection separates distinct types in a cell.
    # Thus each child is constant, V=G, and G0 is the between-cell gain.
    P = potential(weights)
    G0, G = cell_P - P, 1 - P
    require(0 <= G0 <= G and 0 < ties <= d / 8)
    require(sum(joint.values()) == 1)
    require(any(square(K[a, b]) != square(K[b, a]) for a, b in joint))
    for k in kinds:
        require(sum(w * ((a == k) + (b == k)) for (a, b), w in joint.items())
                == 2 * weights[k])

    Z = {(a, b): sub(sub(sub(K[a, b], beta), B[a]), C[b])
         for a, b in joint}
    linear = sum(2 * w * (dot(beta, B[a]) + dot(beta, C[b]))
                 for (a, b), w in joint.items())
    require(linear == sum(w * (g[a] - g[b]) for (a, b), w in joint.items()))
    require(0 < abs(linear) <= d / 8)
    require(square(average(Z, joint)) <= G0**2)
    require(sum(w * square(Z[k]) for k, w in joint.items()) <= 8 * G)
    require(sum(w * (square(B[a]) + square(C[b]))
                for (a, b), w in joint.items()) <= 4 * G)
    mean = sum(w * square(K[k]) for k, w in joint.items())
    require(floor - d / 8 <= mean <= square(beta) + d / 8 + 38 * G)
    require(G >= d / 64)
    print("reversed" if reverse else "forward", "n", n, "bins", len(bins),
          "tie mass", ties, "mean squared modulus", mean)
    return linear, mean


if __name__ == "__main__":
    constants()
    x, p = ordered_test(False)
    y, q = ordered_test(True)
    require(x == -y and p != q)
    print("order-sensitive pairing and all constants passed")

