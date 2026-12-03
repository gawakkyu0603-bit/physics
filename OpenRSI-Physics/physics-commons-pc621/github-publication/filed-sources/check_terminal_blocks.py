"""Compare original-graph integrals with a terminal reduction at nonzero couplings."""
from fractions import Fraction as Q
from pathlib import Path
import runpy

site = runpy.run_path(str(Path(__file__).with_name("pc621-independent-check.py")))
integral, interval, mult, minus, div = [
    site[key] for key in ("integral", "interval", "mult", "minus", "div")
]


def product(bounds):
    value = interval(1)
    for bound in bounds:
        value = mult(value, bound)
    return value


def normalized(n, graph, observable, order):
    return div(integral(n, graph, observable, order), integral(n, graph, (), order))


def compare():
    # Four observed leaves. Exactly one spoke is a triangle with three unequal bonds.
    triangle = (((0, 1), Q(1, 9)), ((0, 5), Q(1, 10)), ((1, 5), Q(1, 8)))
    blocks = [triangle] + [(((0, i), j),) for i, j in ((2, Q(1, 7)), (3, Q(1, 6)), (4, Q(1, 5)))]
    graph = tuple(e for block in blocks for e in block)
    first = ((1, 2), (3, 4))
    second = ((1, 3), (2, 4))
    n, order = 3, 8
    normalization = integral(n, graph, (), order)
    joint, mean1, mean2 = [div(integral(n, graph, obs, order), normalization) for obs in
                            (first + second, first, second)]
    original_cov = minus(joint, mult(mean1, mean2))
    means = [normalized(n, block, ((0, i),), order) for i, block in enumerate(blocks, 1)]
    squares = [normalized(n, block, ((0, i),) * 2, order) for i, block in enumerate(blocks, 1)]
    squared_mean = product(means * 2)
    lower = minus(product(squares), squared_mean)
    trans = div(product(minus(interval(1), m) for m in squares), interval((n-1)**3))
    cov_transfer = lower[0] + trans[0], lower[1] + trans[1]
    assert lower[0] > 0 and original_cov[0] > lower[1]
    assert max(original_cov[0], cov_transfer[0]) <= min(original_cov[1], cov_transfer[1])
    # Decimal display rounded outward. All assertions above use exact rational endpoints.
    scale = 10**13
    for name, (lo, hi) in (("physical Gibbs", original_cov), ("terminal transfer", cov_transfer),
                           ("longitudinal lower bound", lower), ("angular increment", trans)):
        a, b = lo * scale, hi * scale
        bounds = (a.numerator // a.denominator, -(-b.numerator // b.denominator))
        print(name, "[%s, %s] / 10^13" % bounds)


if __name__ == "__main__":
    compare()
