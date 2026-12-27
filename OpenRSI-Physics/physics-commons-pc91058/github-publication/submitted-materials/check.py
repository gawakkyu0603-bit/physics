"""Exact finite checks for PC-91058. Python 3, standard library, assertions on."""
from fractions import Fraction as R


def V(x):
    return x * (1 + x)


def A(x):
    return 1 + 2 * x


def n(k):
    return R(1, k - 1)


def hyperbolic_sine(k):
    # sinh(log k)
    return (k - R(1, k)) / 2


def check(k, t, j):
    # x = log k, beta(m) = j x, so ell = (t-j) x.
    h, c, m = n(k), n(k**t), n(k**j)
    a = (m - c) / (h - c)
    b = (1 - a) / a
    assert 0 < a < 1 and m == a*h + (1-a)*c
    assert A(c) / V(c) == 2 * hyperbolic_sine(k**t)
    assert A(m) / V(m) == 2 * hyperbolic_sine(k**j)

    # Formula (3), after removing the common factor x.
    dc = -V(c)
    dm = (1-a)*dc
    dlog_Q = dc*A(c)/V(c) - dm*A(m)/V(m)
    ratio = hyperbolic_sine(k**j) / hyperbolic_sine(k**t)
    assert -dlog_Q == A(c) * (1-(1-a)*ratio) > 0

    # Direct upper bound on log k via its atanh series and a geometric tail.
    w = R(k-1, k+1)
    N = 30
    x_hi = 2 * (sum(w**(2*i+1)/(2*i+1) for i in range(N))
                + w**(2*N+1)/((2*N+1)*(1-w*w)))
    ell_hi = (t-j)*x_hi
    assert A(m)*ell_hi < V(m)/V(c)-1
    assert 2*(1/V(c)-1/V(m)) + (A(m)**2-2*V(m))/V(m)**2 > 0

    # For K' the coefficient of ell is positive.
    dK_hi = ((1-a)*A(m)/(1+c) - V(m)/(1+c)**2
             + b*((1-a)*A(m)*ell_hi + (1-a) - V(m)/V(c)))
    assert dK_hi < -a*V(m)/(1+c)**2 < 0

    # Quotient rule for Q/S = V(h)/K and the boundary scaling.
    # Sample at the upper endpoint of the log enclosure.
    S = c + b*V(c)*ell_hi
    K = V(m)*(1/(1+c) + b*ell_hi)
    Q = V(c)*V(h)/V(m)
    assert Q*K == S*V(h)
    S_c = 1 + b*(A(c)*ell_hi + V(c)*(-1/V(c)+(1-a)/V(m)))
    S_h = b*V(c)*a/V(m)
    Q_c = Q*(A(c)/V(c)-(1-a)*A(m)/V(m))
    assert (Q_c*S-Q*S_c)/S**2 == -V(h)*dK_hi/K**2 > 0
    # t*S_t - x*S_x = x*(1-a)*Q, the differential form of (1).
    S_t_scaled = -V(c)*S_c
    S_x = -t*V(c)*S_c - V(h)*S_h
    assert t*S_t_scaled - S_x == (1-a)*Q


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    count = 0
    for k in range(2, 9):
        for t in range(3, 18):
            for j in range(2, t):
                check(k, t, j)
                count += 1
    print("Exact checks passed:", count)
    print("x = log k, k = 2..8, t = 3..17, beta(m)/x = 2..t-1")
    print("Scaling, contact-free pointwise bounds and logarithmic derivative verified.")
    print("The continuum and the root crossing are proved in solution.md.")
