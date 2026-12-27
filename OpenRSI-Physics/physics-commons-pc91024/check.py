"""Integer certificate for PC-91024. Requires python-flint 0.9.0.

The base determinant and the exponential-tail idea are from Zhang and Cui,
https://github.com/DelicateNorman/eleven-blackbody-crossings/tree/a2332effd9056710b03bd24d720746c904ad4ef2
sections 4-7. This program also constructs the two-row-gap determinant,
certifies the modified last row, and sums Taylor coefficients by forward
differences. No input data or floating-point arithmetic are used.
"""

from math import factorial, prod
from flint import fmpz_mpoly_ctx


def require(condition):
    if not condition:
        raise ArithmeticError("determinant certificate failed")


ring = fmpz_mpoly_ctx.get(["X", "Y"])
X, Y = ring.gens()
Z = Y - 1


def quotient(a, b):
    require(bool(b))
    q = a / b
    require(q * b == a)
    return q


def derivative(p):
    return X * (p.derivative(0) + Y * p.derivative(1))


def raised(p, exponent):
    """Numerator of the derivative of p/Z**exponent, at exponent+1."""
    return Z * derivative(p) - exponent * X * Y * p


def determinants():
    # old, old_d, old_gap are numerators at size n-1.
    old = current = ring.constant(1)
    old_d = old_gap = ring.constant(0)
    for n in range(1, 11):
        current_d = raised(current, n*n)
        current_gap = quotient(
            raised(current_d, n*n+1) * old
            - current_d * old_d + current * old_gap, old)
        common = X**(n*(n-1)//2) * Y**(n-1)
        yield n, quotient(current, common)
        if n == 10:
            modified = current_gap + 26*Z*current_d + 840*Z**2*current
            yield "modified", quotient(modified, common)
            return
        d = derivative(current)
        following = quotient(
            Z**2 * (d*d - current * derivative(d))
            + n*n * X * Y * (Z-X) * current**2, old)
        old, old_d, old_gap, current = current, current_d, current_gap, following


def taylor(data, degree, height, cut):
    """Return k! times the Taylor coefficients after Y=exp(X), k=0,...,cut."""
    totals = [0] * (cut + 1)
    for i in range(degree + 1):
        totals[i] = factorial(i) * data.get((i, 0), 0)
    for j in range(1, height + 1):
        # Differences at zero of sum_i c[i,j] j**(degree-i) i! binom(k,i).
        delta = [factorial(i) * data.get((i, j), 0) * j**(degree-i)
                 for i in range(degree + 1)]
        power = 1
        for k in range(cut + 1):
            if k < degree:
                term, rem = divmod(delta[0], j**(degree-k))
                require(rem == 0)
                totals[k] += term
            else:
                totals[k] += delta[0] * power
                power *= j
            for i in range(degree):
                delta[i] += delta[i+1]
    return totals


def certify(p, cut):
    data = {(int(i), int(j)): int(c) for (i, j), c in p.to_dict().items()}
    degree, height = map(int, p.degrees())
    require(cut > degree and height > 0)
    totals = taylor(data, degree, height, cut)
    blocks = []
    for k, a in enumerate(totals):
        if a:
            sign = 1 if a > 0 else -1
            if not blocks or blocks[-1][1] != sign:
                blocks.append((k, sign))

    # Contributions at maximal Y degree, divided by height**k, have
    # degree at most two in k. Check monotonicity by the forward difference.
    top = {i: c for (i, j), c in data.items() if j == height}
    require(max(top) <= 2 and top.get(2, 0) >= 0)
    require(2*cut*top.get(2, 0) + height*top.get(1, 0) >= 0)
    dominant = remainder = signed = 0
    for (i, j), c in data.items():
        term = c * prod(range(cut-i+1, cut+1)) * j**(cut-i)
        signed += term
        if j == height:
            dominant += term
        else:
            require(height*i <= (cut+1)*(height-j))
            remainder += abs(term)
    require(signed == totals[cut] and dominant > remainder)
    return degree, height, blocks


def main():
    cuts = {2: 10, 3: 30, 4: 60, 5: 160, 6: 280, 7: 480, 8: 780,
            9: 1150, 10: 1600, "modified": 1800}
    for label, p in determinants():
        if label == 1:
            require(p == 1)
            continue
        cut = cuts[label]
        degree, height, blocks = certify(p, cut)
        print(label, degree, height, cut, blocks, flush=True)
        if label == "modified":
            require((degree, height, blocks) == (47, 83, [(120, 1)]))
        elif label == 10:
            require(blocks == [(118, 1), (469, -1), (541, 1)])
        else:
            require(len(blocks) == 1 and blocks[0][1] == 1)
    require(label == "modified")
    print("All coefficient and infinite-tail tests passed.")


if __name__ == "__main__":
    main()
