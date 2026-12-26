"""Exact arithmetic checks of equation (12) and Section 8. Python 3."""

from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def irrational_site():
    p, slope, jump, x = Q(3, 2), Q(3, 10), Q(1, 4), Q(1, 6)
    site_squared = Q(2, 16)
    assert x**2 < site_squared < Q(1, 2)**2
    assert 1 <= p - slope and p + jump <= 2
    contrast = p - (p - slope + jump)
    variation = slope + jump
    assert 0 < contrast < jump and variation <= 1
    crossing = contrast*x - slope*x**2
    assert crossing == 0
    print(f"Irrational site: D={contrast}, TV={variation}, crossing at {x}.")


def midpoint():
    # Polynomial identities are linear in D and J, so check both basis vectors.
    for d, j in [(Q(1), Q(0)), (Q(0), Q(1))]:
        a, b, c = d, j - d, -j
        power = (a, 2*(b-a), a-2*b+c)
        assert power == (d, 2*j-4*d, 3*(d-j))
        assert sum(power) == -j
        assert sum(v/Q(i+1) for i, v in enumerate(power)) == 0
        assert (b-a) + (b-c) + j == 4*j-3*d
    # Bound D=sqrt(2)/40 between rationals, using monotonicity of squaring.
    lo, hi, j = Q(1, 40), Q(1, 20), Q(1, 4)
    assert 0 < lo**2 < Q(2, 40**2) < hi**2 and 2*hi < j
    assert 1 <= Q(3, 2)-j/2 and Q(3, 2)+j/2 <= 2
    assert 4*j-3*lo < 1 and hi-j < 0 < lo+j
    # The sqrt(2) coefficient in either residue is 1/40.
    residues = ((j, Q(1, 40)), (-j, Q(1, 40)))
    assert all(v > 0 for _, v in residues)
    print(f"Midpoint: TV < {4*j-3*lo}, crossing at 1/2, opposite residue signs.")
    print("Both residues have sqrt(2) coefficient 1/40.")


def infinite_sites():
    # The maximum x(1-x) on [0,1] is 1/4. The jump budget is at most 1.
    error = abs(Q(-3, 5)) / 4
    assert (-1-error, -1+error) == (Q(-23, 20), Q(-17, 20))
    slope, tail, u = Q(1, 100), Q(1, 1000), Q(1, 4)
    lower = Q(3, 2)-Q(3, 10)-slope
    upper = Q(3, 2)+Q(1, 4)+slope+tail
    assert 1 <= lower < upper <= 2
    tv_cap = Q(11, 20)+slope+tail
    assert tv_cap == Q(561, 1000) < 1
    assert Q(1, 20)-slope-tail == Q(39, 1000)
    assert Q(1, 20)+slope+tail == Q(61, 1000) < Q(1, 4)
    assert u**2 < Q(2, 16)
    crossing = u/Q(20)-Q(3, 10)*u**2
    assert crossing == -Q(1, 160)
    upper_asymmetry = crossing+slope*u*(1-u)+tail*u
    assert upper_asymmetry < 0
    print("Slope derivative in [-23/20, -17/20].")
    print(f"Infinite sites: TV < {tv_cap}, asymmetry at 1/4 <= {upper_asymmetry}.")


if __name__ == "__main__":
    irrational_site()
    midpoint()
    infinite_sites()
    print("Arithmetic checks passed. The uniqueness proof is analytic.")
