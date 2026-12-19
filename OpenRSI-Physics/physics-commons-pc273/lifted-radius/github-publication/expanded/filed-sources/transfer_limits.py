# SPDX-License-Identifier: Apache-2.0
"""Certify three transfer thresholds. Supply the reference frame.json on the CLI.

These checks supplement the reference endpoint and frame certificates. The
transfer with free q is due to Zhang and Cui (issue #943, comment 7866963552).
The upper bounds here apply to scalar lower estimates, not to code existence.
"""
from fractions import Fraction as F
from hashlib import sha256
from math import lcm
from pathlib import Path
import json
import sys


def need(ok):
    if not ok:
        raise ArithmeticError("failed transfer check")


def gram(data, key, skip):
    rows = [x[skip:] + y[skip:] for x, y in zip(data[key + 're'], data[key + 'im'])]
    need(len(rows) == 32 and data['D'] == 10**12)
    return [[F(sum(a*b for a, b in zip(x, y)), data['D']**2) for x in rows]
            for y in rows]


def certify(c, v, y):
    """Prove c I - v V - y Y positive and return a candidate near-null vector."""
    indices = [i for i in range(32) if i != 25] + [25]
    m = [[c*(i == j) - v*V[i][j] - y*Y[i][j] for j in indices] for i in indices]
    scale = lcm(*(a.denominator for row in m for a in row))
    m = [[a.numerator * (scale // a.denominator) for a in row] for row in m]
    need(m == [list(row) for row in zip(*m)])
    # Bareiss elimination on the upper triangle. The pivots are leading minors.
    last = 1
    for i, row in enumerate(m):
        need(row[i] > 0)
        for j in range(i+1, 32):
            for h in range(j, 32):
                m[j][h], rem = divmod(m[j][h]*row[i] - row[j]*row[h], last)
                need(rem == 0)
        last = row[i]
    # Rounded back substitution is only a proposal. Every use checks the
    # resulting integer direction by exact substitution into the original forms.
    x = [0]*32
    x[25] = 10**28
    for i in reversed(range(31)):
        x[indices[i]] = -sum(m[i][j]*x[indices[j]] for j in range(i+1, 32)) // m[i][i]

    def rayleigh(g):
        return sum(a*b*t for a, row in zip(x, g) for b, t in zip(x, row)) / sum(a*a for a in x)
    return rayleigh(V), rayleigh(Y)


def radius_pair(name, prefix):
    lo = F("0." + prefix)
    hi = lo + F(1, 10**len(prefix))
    need(d < lo < hi < F(".08"))
    return lo, hi, f"{name}: 0.{prefix} < R < 0.{int(prefix)+1:0{len(prefix)}d}"


def original(fixed):
    if fixed:
        q = F(".207")
        lo, hi, label = radius_pair("Fixed q", "0794485631385877279734731498726634886079")
    else:
        q = F(".2073750569548307993954151732547167497853")
        lo, hi, label = radius_pair("Optimal q", "0794485648102406578660248242798839817275")
    C, D = 3 + 5*eta, F("2.28")
    a, f = k*(lo**2-d**2), F("1.009")*lo**2/2
    b, y = certify(K - 3*a - f*q*C, a + f*q*D, f/q)
    g = C + D*b
    H = K - k*(hi**2-d**2)*(3+b)
    z = F("1.009")*hi**2/2
    if fixed:
        need(H < z*(q*g + y/q))
    else:
        need(H > 0 and H**2 < 4*z*z*g*y)
        # Any optimal q must pass the test on this direction at lo.
        low = F(".207375056954830799")
        high = F(".207375056954830800")
        w = (K - a*(3+b))/f
        need(low < q < high)
        need(low*g + y/low > w > q*g + y/q and high*g + y/high > w)
    print(label)
    if not fixed:
        print("0.207375056954830799 < optimal q < 0.207375056954830800")


def centered():
    lo, hi, label = radius_pair("Centered", "0794579523125316016217256681399586913469")
    slope = F(".179857288973615864438405779529394387669544")
    L = F(".178251873827738951910893265083376307946396")
    b, y = certify(L, slope, 1)
    a = k*(lo**2-d**2)/lo**2
    T = K/lo**2-3*a
    p, c, s = 3 + 2*eta, 5*eta, 1-eta
    need(T-a*vmax > 0 and (vmax+c)/s < F(".281"))

    def quartic(x):
        # Return value, first derivative and second derivative at x.
        h, m, g = T-a*x, L-slope*x, 3-((x+c)/s)**2
        gp = -2*(x+c)/s**2
        return (h*h*g - (p+x)**2*m,
                h*h*gp - 2*a*h*g - 2*(p+x)*m + slope*(p+x)**2,
                2*a*a*g - 4*a*h*gp - 2*h*h/s**2 - 2*m + 4*slope*(p+x))

    # The leading coefficient is -a^2/s^2, so the second derivative is concave.
    floor = F("0.8")
    need(quartic(0)[2] > floor and quartic(vmax)[2] > floor)
    value, derivative, _ = quartic(F(".1783932710774868204350663728"))
    need(2*floor*value > derivative**2)
    h = (K-k*(hi**2-d**2)*(3+b))/hi**2
    need(h > 0 and h*h*(3-((b+c)/s)**2) < (p+b)**2*y)
    print(label)


if __name__ == "__main__":
    data = Path(sys.argv[1]).read_bytes()
    need(sha256(data).hexdigest() ==
         "93265e5418fb191d292d1917590fabd4c30dc3959a5c7926faffd3edde87ed0b")
    frame = json.loads(data)
    V, Y = gram(frame, 'V', 0), gram(frame, 'Y', 18)
    d, alpha, t, eta, vmax = map(F, (".07868", "1.37", ".414", "1e-8", ".28"))
    k = alpha/(2*d)
    h0 = F("1.281")*F(".465")
    K = F("6e-6") - 300*eta + F("2.13")*d*d*h0
    need(k*min(t, 1-t)*(1-eta) > h0)
    need(200 + 750*d/(2*alpha) + 2*k*F(".08")**2 < 300)
    need(F(".817")**2 > F(2, 3))
    need(1 + 3*((F(".817")*vmax+eta)/(3-2*eta))**2 < F("1.009")**2)
    need(2*(2+vmax)+eta < 5)
    original(fixed=True)
    original(fixed=False)
    centered()
