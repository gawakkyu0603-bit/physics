"""Independent finite-state control comparisons. Run beside the public solver."""

from decimal import Decimal as D, localcontext
from itertools import product
from random import Random

import numpy as np
from scipy.optimize import minimize

from solver import solve


def ordered_jump_work(positions, duration):
    """Independently minimize the exponential jump-work functional on the time simplex."""
    jump_sizes = np.diff(positions)
    count = len(jump_sizes) - 1
    i, j = np.triu_indices(len(jump_sizes), k=1)
    terms = jump_sizes[i] * jump_sizes[j]
    incidence = np.array([(i <= k) & (k < j) for k in range(count)], dtype=float)
    base = 0.5 * (jump_sizes @ jump_sizes)

    def objective(waits):
        weighed = terms * np.exp(-(waits @ incidence))
        return base + weighed.sum(), -(incidence @ weighed)

    result = minimize(objective, np.full(count, duration / count), jac=True, method="SLSQP",
                      bounds=[(0., duration)] * count,
                      constraints={"type": "eq", "fun": lambda times: sum(times) - duration,
                                   "jac": lambda times: np.ones(count)},
                      options={"ftol": 1e-14, "maxiter": 500})
    assert result.success, result.message
    return result.fun


def direct_control_work(choices, duration):
    """Evaluate jumps as trap-energy differences with the particle mean held fixed."""
    step = duration / len(choices)
    decay = np.exp(-step)
    x = old = work = 0.
    for q in choices:
        work += ((q - x) ** 2 - (old - x) ** 2) / 2
        x = q + (x - q) * decay
        old = q
    return work + ((1-x)**2 - (old-x)**2)/2


def main():
    rng = Random(676217)
    errors = []
    for n in range(24):
        sites = sorted([0, 1000, *rng.sample(range(1, 1000), 1 + n % 5)])
        duration = 10 ** rng.uniform(-2.5, 1.4)
        intervals = [(D(s)/1000, D(s)/1000) for s in sites]
        decimal_opt = solve(intervals, str(duration))
        reference = ordered_jump_work(np.array(sites)/1000, duration)
        errors.append(abs(float(decimal_opt["work_over_k"]) - reference))
    print("Independent convex switch-time optimizations:", len(errors), "maximum discrepancy:", max(errors))
    assert max(errors) < 2e-10

    n_paths = 0
    min_margin = 1.
    for middle, duration in [([.17,.56], 1.5), ([.12,.38,.87], .25), ([.06,.53,.97], 4.)]:
        sites = [0., *middle, 1.]
        intervals = [(str(s),str(s)) for s in sites]
        optimum = float(solve(intervals, str(duration))["work_over_k"])
        for choices in product(sites, repeat=5):
            min_margin = min(min_margin, direct_control_work(choices, duration)-optimum)
            n_paths += 1
    print("Five-control sequences including reversals:", n_paths, "smallest cost minus optimum:", min_margin)
    assert min_margin > -5e-14

    with localcontext() as ctx:
        ctx.prec = 82
        # Infinitely many gaps of decreasing size in a compact middle band, with endpoint intervals.
        # g_j=.3 / 2^j, j>=1, A=.7. Sum 330 terms and bound the tail by the omitted total gap length.
        gaps = [D('.3')/(2**j) for j in range(1,331)]
        allowed = D('.7')
        for r in (D('1e-2'),D('1e-4'),D('1e-6'),D('1e-8')):
            time = allowed/r - 2
            excess = allowed*r
            for gap in gaps:
                h = (gap*gap + 4*r*r).sqrt()
                d = 2*r*r/(h+gap)
                time += 2*((h+gap)/(2*r)).ln()
                excess += gap*d
            print("Countable-gap estimate", r, "T*(W/k-floor)=", format(time*excess, ".14f"))
        assert abs(time*excess-allowed**2) < D('1e-4')

    interval=[('0','1')]
    for bad_time in [0, -1, "1e-81", "1000.1", "Infinity", "NaN", True, 0.25]:
        try:
            solve(interval,bad_time)
        except ValueError:
            continue
        raise AssertionError(("unexpected accepted duration",bad_time))
    for bad_positions in [[], [(1,1)], [(1,0)], [(0,"NaN")], [(False,1)], [(0.,1.)]]:
        try:
            solve(bad_positions,1)
        except ValueError:
            continue
        raise AssertionError(("unexpected accepted positions",bad_positions))
    print("Invalid duration/geometry cases rejected:",14)


if __name__=="__main__":
    main()
