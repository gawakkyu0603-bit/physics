"""Independent decimal-arithmetic implementation for the reported examples."""

from decimal import Decimal as D, localcontext
from math import comb

import numpy as np


def solve(ratio, energy, modes, identity_prior="0.5"):
    """A high-precision sample calculation for modest cutoffs and mode counts."""
    with localcontext() as ctx:
        ctx.prec = 52
        r, e, prior = D(ratio), D(energy), D(identity_prior)
        odds = (1-prior)/prior

        def at_cutoff(c):
            # An exactly integral c contributes a zero term at its last shell.
            js = range(int(c) + 1)
            tilts = [1 - j/c for j in js]
            factors = [D(comb(j + modes - 1, modes - 1))
                       / (odds * (1-r)**modes * r**j) for j in js]

            def terms(z):
                roots = [(1-z*t).sqrt() for t in tilts]
                tlist = [z*t/(1+s)*factor
                         for t, s, factor in zip(tilts, roots, factors)]
                return tlist, roots

            # Small candidate cutoffs may be infeasible for rare identity.
            # Return the zero-mean side of the outer bracket in that case.
            if sum(terms(D(1))[0]) <= 1:
                return D(0), prior, [D(1)]

            # Scale the inner root by the slope sum for relative precision
            # even when many small thermal probabilities enter the sum.
            gain = sum(t*w for t, w in zip(tilts, factors))
            lo, hi = D(1), min(D(2), gain)
            for _ in range(112):
                y = (lo+hi)/2
                if sum(terms(y/gain)[0]) < 1:
                    lo = y
                else:
                    hi = y
            z = (lo+hi)/(2*gain)
            vals, roots = terms(z)
            raw = [t/s for t, s in zip(vals, roots)]
            norm = sum(raw)
            shell_p = [w/norm for w in raw]
            mean = sum(j*p for j, p in zip(js, shell_p))
            error = prior*sum(p*z*t/(1+s) for p, t, s in zip(shell_p, tilts, roots))
            return mean, error, shell_p

        low, high = D(1), D(2)
        while at_cutoff(high)[0] < e:
            high *= 2
        for _ in range(112):
            cut = (low+high)/2
            if at_cutoff(cut)[0] < e:
                low = cut
            else:
                high = cut
        mean, error, p = at_cutoff((low+high)/2)
        assert abs(mean-e) < D("1e-20")
        return float(error), np.array([float(x) for x in p])


def check(ratio, energy, modes):
    error, shells = solve(ratio, energy, modes)
    r = float(ratio)
    multiplicities = [comb(j+modes-1, modes-1) for j in range(len(shells))]
    probabilities = np.repeat(shells / multiplicities, multiplicities)
    noise = (1-r)**modes * np.repeat(r**np.arange(len(shells)), multiplicities)
    vector = np.sqrt(probabilities)
    difference = np.outer(vector, vector) - np.diag(noise*probabilities)
    distance = np.linalg.eigvalsh(difference)[-1]
    assert abs(0.5*(1-distance)-error) < 2e-13
    if float(energy) <= modes/(modes+2):
        assert len(shells) == 2
    print(f"n={modes} r={ratio} E={energy} M={len(shells)-1} P_err={error:.11f}")


if __name__ == "__main__":
    for args in [("0.000001", "0.2", 1), ("0.5", "0.8", 1),
                 ("0.5", "0.5", 2), ("0.85", "1.5", 2),
                 ("0.99", "0.6", 3), ("0.7", "1.4", 3)]:
        check(*args)
    print("All six decimal examples agree with direct occupation-basis eigenvalues.")
