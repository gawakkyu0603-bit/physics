"""Independent finite checks for solution.md. Python 3.10+ and NumPy.

Run python -B check.py or python -B check.py --large.
Only the integer intervals for delta, checked again using Python integers,
are rigorous certificates. The transforms and printed B values are diagnostics.
"""

import argparse
import cmath
from fractions import Fraction
import math
import sys

import numpy as np


BETA = math.log(2)
SCALE = 1 << 45
EXACT_G = {4: Fraction(11, 27), 8: Fraction(249, 578), 32: Fraction(151792, 330689)}
# Published enclosures from Zhang and Cui, Section 12.
REFERENCE_B = {
    16: (2.94974379, 2.94974380),
    48: (2.99758344, 2.99758345),
    384: (2.93879271, 2.93879273),
    4096: (2.95595589, 2.95595590),
    32768: (2.94939405, 2.94939407),
}


def witness(dimension):
    """Find a potential by iteration. Its convergence is not an assumption."""
    x = np.array([(i.bit_length() - 1) * SCALE for i in range(1, dimension + 1)],
                 dtype=np.int64)
    for _ in range(10000):
        assert 0 == x[0] <= x[-1] < (1 << 56)
        slots = np.concatenate((x - SCALE, np.repeat(x + SCALE, 4)))
        slots.sort(kind="stable")
        sums = slots[:4 * dimension].reshape(-1, 4).sum(axis=1)
        if np.ptp(sums - 4 * x) <= 100:
            return x.tolist()
        # Half averaging with rounding and translation to x[0] == 0.
        x = (x + (sums - sums[0] + 2) // 4) // 2
    raise RuntimeError("insufficient accuracy")


def certify(x):
    """Check (1) from scratch using unbounded Python integers."""
    assert x == sorted(x) and x[0] == 0 and all(type(a) is int for a in x)
    slots = sorted(s for a in x for s in (a - SCALE,) + (a + SCALE,) * 4)
    residual = [sum(slots[4*i:4*i+4]) - 4*a for i, a in enumerate(x)]
    lo, hi = min(residual), max(residual)
    assert lo > 0 and hi - lo <= 100
    if len(x) in EXACT_G:
        assert lo <= (1 - 2 * EXACT_G[len(x)]) * 4 * SCALE <= hi
    return lo, hi, slots


def root(delta, n, sign):
    """Newton check of the split zeros in (4) and (5)."""
    s0 = BETA + 2j * math.pi * n
    s = s0 + sign * 1j * cmath.sqrt(2 * s0 * delta)
    for _ in range(20):
        ch, sh = cmath.cosh(s - BETA), cmath.sinh(s - BETA)
        s -= (ch - cmath.exp(-delta * s)) / (delta * ch + sh)
    assert s.real > 0 and abs(cmath.exp(delta * s) * cmath.cosh(s - BETA) - 1) < 1e-12
    return s


def transform(s, slots, means):
    """Compute (8) from the Jensen gaps plus all discarded slots.

    The input positions are shifted using the midpoint of the certificate.
    Using actual group means for the subtracted hinges makes every Jensen
    error nonnegative. These means differ from the witness x by roundoff
    and the certified residual spread. Neither transform is inferred from (9).
    """
    d = len(means)
    t = means[-1]

    def parts(y):
        # Integral of e^(-s*x) (x-y)_+ up to t. Then the integral on the
        # tail with e^(-s*(x-t)), as required for R_D.
        u = np.maximum(t - y, 0)
        left = (np.exp(-s * y) - cmath.exp(-s*t) * (1 + s*u)) / (s*s)
        right = u/s + np.exp(-s * np.maximum(y - t, 0)) / (s*s)
        return np.where(y < t, left, 0), right

    a, r = parts(slots)
    b, q = parts(means)
    return a.sum()/4 - b.sum(), (r.sum()/4 - q.sum())/d


def check(d):
    x = witness(d)
    lo, hi, integer_slots = certify(x)
    delta = (lo + hi)/(8 * SCALE)

    def correction(numerator):
        return math.pi * math.sqrt(BETA * 2 * SCALE / numerator) - math.log(d)

    low_b, high_b = correction(hi), correction(lo)
    if d in REFERENCE_B:
        a, b = REFERENCE_B[d]
        assert a < low_b <= high_b < b
    print(f"D={d:5}  delta*2^47 in [{lo}, {hi}]  B~{(low_b+high_b)/2:.10f}")
    if d < 48:
        return
    slots = np.array(integer_slots, dtype=float)/SCALE - delta
    means = slots[:4*d].reshape(-1, 4).mean(axis=1)
    assert np.max(np.abs(means - np.array(x)/SCALE)) < 1e-11
    assert slots[4*d] >= means[-1]
    central = root(delta, 0, 1)
    roots = [central, root(delta, 1, 1), root(delta, 1, -1)]
    assert abs(roots[1] - roots[2]) > 0.01
    errors = []
    for s in roots:
        a, r = transform(s, slots, means)
        term = d * cmath.exp(-s * means[-1]) * r
        errors.append(abs(a + term)/(1 + abs(a) + abs(term)))
    assert max(errors) < 1e-8
    left, right = transform(complex(BETA), slots, means)
    assert left.real > 0 and right.real > 0
    print(f"         k*t={central.imag*means[-1]:.7f}  "
          f"A(beta)={left.real:.7f}  R(beta)={right.real:.7f}  "
          f"max scaled (9) residual={max(errors):.2e}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--large", action="store_true", help="include D=32768")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("assertions must be enabled")
    print(f"Python {sys.version.split()[0]}, NumPy {np.__version__}")
    for dimension in sorted(set(EXACT_G) | set(REFERENCE_B)):
        if args.large or dimension <= 4096:
            check(dimension)
    print("Passed. Only the delta bounds use exact arithmetic.")
