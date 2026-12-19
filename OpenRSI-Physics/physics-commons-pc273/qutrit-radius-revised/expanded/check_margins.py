"""Exact relative slack of the Gram tests in Sections 3 and 5. Python 3.9+.
SPDX-License-Identifier: Apache-2.0
"""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / "filed-sources"))
from certify import blocks, data, minors, tests


def determinant(matrix):
    """Fraction-free elimination. Only the final pivot may be negative here."""
    a = [row[:] for row in matrix]
    previous = 1
    for k in range(len(a) - 1):
        pivot = a[k][k]
        assert pivot != 0
        for i in range(k + 1, len(a)):
            for j in range(k + 1, len(a)):
                a[i][j], rem = divmod(pivot*a[i][j] - a[i][k]*a[k][j], previous)
                assert rem == 0
        previous = pivot
    return a[-1][-1]


def check():
    if not __debug__:
        raise RuntimeError("Run without -O or -OO to enable every assertion.")
    b, c = data()
    tight = {"physical": (248, 250), "site10": (689, 691)}
    denominator = 100000
    seen = set()
    for name, alpha, m in tests(b):
        seen.add(name)
        lower, upper = tight.get(name, (1000, None))
        # Multiply (1-t) alpha G - M tensor I by the positive denominator.
        scaled = [[denominator*x for x in row] for row in m]
        for _, form in blocks(c, (denominator-lower)*alpha, scaled):
            minors(form)  # asserts strict positivity of all leading minors
        if upper is not None:
            form = dict(blocks(c, (denominator-upper)*alpha, scaled))["diagonal"]
            assert determinant(form) < 0
            print(f"{name}: {lower}/{denominator} < eta < {upper}/{denominator}")
    assert len(seen) == 14 and set(tight) <= seen
    print("All twelve remaining tests: eta > 1/100")


if __name__ == "__main__":
    check()
