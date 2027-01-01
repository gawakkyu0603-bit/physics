# SPDX-License-Identifier: Apache-2.0
"""Exact finite checks for the PC-91642 continuation supplement. Python 3.9+."""
from fractions import Fraction as Q
from itertools import product


def signed_pairs():
    """Test every local sign choice allowed by (7), in units of M."""
    # A state consists of (infinite at the starting sector, inside now, residue).
    states = [(1, 0, 1), (1, 1, 0), (0, 0, -1), (0, 0, 0), (0, 1, 0)]
    accepted, rejected, shared, products = [], 0, 0, []
    for (p, a, u), (q, b, v) in product(states, repeat=2):
        if a == b:
            continue
        # Exterior labels need a positive Schwarz correction to become interior.
        # Residues of the two corrections are r and -r.
        r = Q(-u-v, (1-a)-(1-b))
        if p and q:
            assert r in (-1, 1)  # incompatible with purely imaginary residue
            shared += 1
            continue
        if (p+q == 0) != (r == 0):
            rejected += 1
            continue
        if p != q:
            products.append(-r if p else r)
        # Compute updates from actual changes of the two interior indicators.
        new_u = u + (b-a)*r
        new_v = v - (a-b)*r
        assert (new_u, new_v) == (-v, -u)
        assert (p, b, new_u) in states and (q, a, new_v) in states
        accepted.append((p, q, a, b, r))
    assert len(products) == 4 and set(products) == {1}
    assert shared == 2 and rejected == 4 and len(accepted) == 6
    print("Local opposite-side cases: %d compatible, %d excluded, %d shared-pole contradictions"
          % (len(accepted), rejected, shared))
    print("Mixed orientations and statuses: %d, every limiting product / M = 1" % len(products))


def disk_crossings():
    """Model actual simultaneous crossings on the unit disk, in both directions.

    Write z = exp(2*pi*i*j/(4*m)) * r**p and s=1/r near r=infinity.
    In the finite-a model T=i(1+z**m)/(1-z**m), use z**m=-r**m.
    In the infinite-a model T=z**m+z**(-m), use z**m=i*r**m and
    z**m=-i*r**(-m). Both paths cross the real axis at t=0 as r passes
    through 1. The current exterior integral is exactly -1/z and the
    interior integral is zero. These give independent expected residues.
    """
    counts = []
    for shared in (False, True):
        total = 0
        for m in range(1, 11):
            zlist = [(4*j+(1 if shared else 2), 1) for j in range(m)]
            if shared:
                zlist += [(4*j+3, -1) for j in range(m)]
            wlist = zlist[::-1] if shared else [(4*j+2, -1) for j in range(m)]
            for radius in (Q(2), Q(1, 2)):
                def value(j, p, reflected):
                    power = radius**(p*m)
                    if shared:
                        assert j % 4 in (1, 3)
                        return (1 if j % 4 == 1 else -1)*(power-1/power)
                    assert j % 4 == 2
                    return (-1 if reflected else 1)*(1-power)/(1+power)

                targets = {value(j, p, False) for j, p in zlist}
                targets.update(value(j, p, True) for j, p in wlist)
                assert len(targets) == 1 and 0 not in targets
                before, expected, pairs = {}, {}, []
                for side, labels in enumerate([zlist, wlist]):
                    for j, p in labels:
                        outside = radius**p > 1
                        # -dz/z has normalized residue p when z=constant*s**(-p).
                        before[side, j] = p if outside else 0
                        expected[side, j] = 0 if outside else p
                for j, p in zlist:
                    partner = (-j) % (4*m)
                    assert (partner, -p) in wlist
                    pairs.append(((0, j), (1, partner)))
                assert len(set(k for pair in pairs for k in pair)) == len(before)
                for order in (pairs, pairs[::-1], pairs[1:]+pairs[:1]):
                    observed = dict(before)
                    for left, right in order:
                        observed[left], observed[right] = -observed[right], -observed[left]
                    assert observed == expected
                total += len(pairs)
        counts.append(total)
    print("Unit-disk crossings with finite a / infinite a: %d / %d pairs, 3 orders each"
          % tuple(counts))


# Exact polynomial arithmetic over Q. Coefficients are in ascending order.
def trim(p):
    while p and not p[-1]:
        p.pop()
    return p


def linear(f, g, scale=1):
    out = list(f) + [0]*max(0, len(g)-len(f))
    for k, c in enumerate(g):
        out[k] += scale*c
    return trim(out)


def multiply(f, g):
    out = [0]*(len(f)+len(g)-1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            out[i+j] += a*b
    return trim(out)


def derivative(f):
    return [i*f[i] for i in range(1, len(f))]


def gcd_degree(f, g):
    f, g = list(map(Q, f)), list(map(Q, g))
    while g:
        while len(f) >= len(g):
            f = linear(f, [0]*(len(f)-len(g))+g, -f[-1]/g[-1])
        f, g = g, f
    return len(f)-1


def critical_fibers():
    """Check the shared-pole family after rotating the source and target.

    Take rho**m=i and divide target values by i. Then T(rho*x)/i=A/B
    and T*(conj(rho)*x)/i=-A/B. The pairs of quadratic critical values
    become 1+-2i and -1+-2i. Sums of squares keep the tests rational.
    """
    for m in range(2, 17):
        power = [0]*m+[1]
        # With u=i(x**m+1/2), put B0=2*x**m+1 so A/B=B0/2-2/B0+1.
        b0 = linear([1], power, 2)
        b = linear([], b0, 2)
        a = linear(linear(multiply(b0, b0), [-4]), b)
        assert len(a)-len(b) == m and len(a)-1 == 2*m
        assert gcd_degree(a, b) == 0
        assert gcd_degree(b, derivative(b)) == 0
        crit = linear(multiply(derivative(a), b), multiply(a, derivative(b)), -1)
        assert len(crit)-1 == 3*m-1 and gcd_degree(crit, b) == 0
        for sign in (1, -1):
            numerator = linear([], a, sign)
            center = linear(b, numerator, 2)
            shifted = linear(numerator, b, -1)
            pair = linear(multiply(shifted, shifted), multiply(b, b), 4)
            observed = gcd_degree(crit, center), gcd_degree(crit, pair)
            assert observed == ((m-1, 2*m) if sign == 1 else (0, 0))
        # Additional order checks, given the branch description in section 7.
        degree_projection = 2*m
        contribution = 4*m*m + 2*m*(m-1) + m*(m-1)
        canonical_degree = contribution - 2*degree_projection
        assert canonical_degree > 0 and canonical_degree % 2 == 0
        assert canonical_degree + 6*m >= 4*m*m+2*m > 8*m
    print("Shared-pole family for m=2..16: exact critical-fiber gcd degrees and order checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are active")
    signed_pairs()
    disk_crossings()
    critical_fibers()
    print("PASS: finite diagnostics only. No proof of analytic continuation or general rigidity.")
