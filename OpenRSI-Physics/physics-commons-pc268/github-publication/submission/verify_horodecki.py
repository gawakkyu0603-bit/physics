"""Independent regression against the analytic Horodecki mixed-state REE."""

from decimal import Decimal as D, getcontext

getcontext().prec = 85
one = D(1)
half = one / 2
log2 = D(2).ln()

def case(c):
    # c is the mixing weight of the singlet into |00><00|.
    gap = ((one - c)**2 + c**2).sqrt()
    nu = (gap - (one - c)) / 2
    p = (one + (one - c) / gap) / 2
    q = one - p
    t = ((one + 2 * nu) / (one - 2 * nu)).ln()
    r = ((p * q).sqrt() * t).exp()
    a, b = (-p * t).exp(), (-q * t).exp()
    # Evaluate the worst equal-population product by direct substitution.
    x = (r - b) / (2 * r - a - b)
    stationary = a*x*x + b*(1-x)**2 + 2*r*x*(1-x)
    moment = max((r + 1/r)/2, stationary)
    lower = (t*nu - moment.ln()) / log2
    f = half + nu
    envelope = one + (f*f.ln() + (1-f)*(1-f).ln()) / log2
    truth = ((c-2)*(one-c/2).ln() + (one-c)*(one-c).ln()) / log2
    assert 0 < envelope < lower < truth, (c, envelope, lower, truth)
    return tuple(map(float, (c, p, nu, envelope, lower, truth)))

samples = [D(j)/1000 for j in range(1, 1000)]
samples += [D(10)**-j for j in (4, 6, 8, 10)]
samples += [one-D(10)**-j for j in (4, 6, 8, 10)]
for c in samples:
    case(c)
print(f"Horodecki states with strict inequalities: {len(samples)}")
print("singlet_fraction, Schmidt_p, negativity, envelope, witness_lower, exact_REE")
print(case(half))
