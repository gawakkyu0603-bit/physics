"""Independent rational checks for proof.md. Python 3.9+, standard library."""
from fractions import Fraction as F
from math import comb, factorial


def direct(cos_q, nmax):
    """Coefficients of H^(2) at powers 1/(s+1)^(N+3), per Fourier mode.

    Use the embedded simple walk. Put Z_N=sum_{i=0}^N exp(i q(S_i-S_N)).
    State entries are probability, mean Re Z_N, mean Im Z_N / sin q
    (a polynomial continuation when sin q=0), and mean |Z_N|^2.
    All entries include the endpoint indicator. The simplex second
    moment contributes (|Z_N|^2+N+1)/2 at degree N+3 in 1/(s+1).
    """
    c = cos_q
    s2 = 1-c*c
    states = {0: (F(1), F(1), F(0), F(1))}
    out = []
    for n in range(nmax+1):
        out.append({j: (zz+(n+1)*p)/2 for j, (p, _, _, zz) in states.items()})
        nxt = {}
        for j, (p, re, im, zz) in states.items():
            for step in (-1, 1):
                a = c*re + step*s2*im
                b = c*im - step*re
                update = (p, p+a, b, p+2*a+zz)
                row = nxt.setdefault(j+step, [F(0)]*4)
                for index, val in enumerate(update):
                    row[index] += val/2
        states = nxt
    return out


def mul(a, b, n):
    out = [F(0)]*(n+1)
    for i, ai in enumerate(a):
        if ai:
            for j in range(n-i+1):
                if b[j]:
                    out[i+j] += ai*b[j]
    return out


def check_mode(x, nmax=48, kmax=18):
    c = 2*x-1
    paths = direct(c, nmax)
    m = nmax+3
    inv_d = [F(0)]*(m+1)
    z_over_C = inv_d.copy()
    rho = inv_d.copy()
    for degree in range(m+1):
        j = degree//2
        u = F(comb(2*j, j), 4**j)
        if degree % 2:
            rho[degree] = u/(2*(j+1))
        else:
            z_over_C[degree] = u
            if j:
                inv_d[degree] = x**(j-1)
    inv_d2 = mul(inv_d, inv_d, m)
    P = mul(z_over_C, inv_d, m)
    R = mul(z_over_C, inv_d2, m)
    assert all((1-x)*r <= 2*p for p, r in zip(P, R))
    rho_k = [F(1)]+[F(0)]*m
    cos0, cos1 = F(1), c
    sin0, sin1 = F(0), F(1)
    matches = 0
    for k in range(1, kmax+1):
        rho_k = mul(rho_k, rho, m)
        A = (1-cos1)/(4*(1-x))
        ab_sin = 2*x*(1-x)*sin1
        q_closed = [(k*p+ab_sin*r)/2 + A*(d+2*x*(1-x)*d2)
                    for p, r, d, d2 in zip(P, R, inv_d, inv_d2)]
        q_closed = mul(rho_k, q_closed, m)
        lower = mul(rho_k, P, m)
        assert q_closed[k+2] > 0
        for n, row in enumerate(paths):
            value = (row.get(k-1, F(0))-row.get(k+1, F(0)))/2
            assert value == q_closed[n+3], (x, n, k, value, q_closed[n+3])
            assert k*lower[n+3]/18 <= value <= 5*k*k*lower[n+3]
            matches += 1
        cos0, cos1 = cos1, 2*c*cos1-cos0
        sin0, sin1 = sin1, 2*c*sin1-sin0
    return matches


def constants():
    # Alternating series and Machin's identity enclose pi.
    def arctan(q, n):
        return sum(F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(n))
    pi_lo = 16*arctan(5, 8)-4*arctan(239, 9)
    pi_hi = 16*arctan(5, 9)-4*arctan(239, 8)
    e_hi = sum(F(1, factorial(j)) for j in range(12)) + F(2, factorial(12))
    assert 1-pi_lo/3+pi_hi**2/324 < 0
    assert e_hi**2 < 8 and e_hi**3 < 25
    assert pi_hi**2*e_hi**7 < 120**2
    assert 2/pi_lo+2*e_hi/3 < F(5, 2)
    assert 8*8*6*80*18 == 552960 < 10**6
    assert 640*8640 == 5529600 < 8*10**6
    # The extra large-time argument in extension.md uses rough
    # bounds 7/5 < sqrt(2) < 3/2 and exp(-1/2) < 2/3.
    assert F(7, 5)**2 < 2 < F(3, 2)**2
    coeff = 128/F(7, 5)*(1+F(3, 2*10**6))**2*(4/pi_lo+2*e_hi/3)
    assert coeff < 320
    assert 320*8640 == 2764800 and 2764800**2 < 10**13


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run Python without -O. Assertions are required.")
    xs = [F(0), F(1, 16), F(1, 8), F(1, 4), F(1, 3), F(1, 2),
          F(2, 3), F(3, 4), F(4, 5), F(15, 16), F(63, 64), F(255, 256)]
    results = [check_mode(x) for x in xs]
    constants()
    print("PASS: independent embedded-walk and simplex coefficients vs. formula (3)")
    print("Exact rational modes =", len(xs), "  N = 0..48   k = 1..18")
    print("Coefficient comparisons including (5) =", sum(results))
    print("PASS: shifted series bound (4), leading signs, analytic constants")
    print("PASS: primitive estimate constants and large-time strict margin")
    print("Scope: finite checks, not an official checker or a proof of the general claim.")
