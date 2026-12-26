"""Exact algebra checks for PC-90992. The theorem itself is analytic."""
from fractions import Fraction as F
from itertools import product
from random import Random


def early_insertion():
    for i in range(1, 31):
        rho = F(1, i)
        for D in (F(0), F(i, 2), F(i), F(3*i, 2), F(10**i)):
            if D <= 1/rho:
                tau = D*rho**2
                cost = tau/rho**2
                kinetic = 0
            else:
                delta = 1/D
                tau = rho
                speed = 2*(rho-delta)/rho
                cost = 2*(1/delta-1/rho)/speed
                kinetic = speed**2*tau
            assert cost == D and tau <= rho and kinetic <= 4*rho
    print("Early dilation: 150 exact area and transport checks")


def budgets():
    rng = Random(4992)
    # Rates are represented by their interval integrals. The e values
    # represent the interval integrals of E/h.
    count = 0
    for num in (3, 13, 100):
        rate = [[F(rng.randrange(50), 11) for _ in range(num)] for _ in range(2)]
        e = [F(2, j+1) for j in range(num)]
        cap = [[min(x, y) for x, y in zip(r, e)] for r in rate]
        L = list(map(sum, cap))
        A = sum(map(sum, rate))
        for j, i in product(range(num+1), (0, 1)):
            k = 1-i
            pre = sum(sum(r[:j]) for r in rate)
            tail = sum(min(x, 2*x-y) for x, y in zip(rate[i][j:], e[j:]))
            D = sum(rate[k][j:])-sum(cap[k][j:])
            corr = sum(cap[k][:j])-sum(cap[i][:j])
            assert D >= 0 and abs(corr) <= sum(e[:j])
            assert pre+tail == A+L[i]-L[k]-D+corr-sum(e[j:])
            count += 1
    print("Capped budget identity (5):", count, "splits")


def log_generator():
    # In moving coordinates, -v_t = Laplacian(v)/2 + r v.
    # Test the conjugation on a general spatial two-jet at a point.
    # Common factor sqrt(B t) exp(-|X|^2/4) is omitted.
    n = 0
    for t, X1, X2 in product((F(1, 8), F(1), F(7)), range(-3, 4), range(-3, 4)):
        q = X1**2+X2**2
        for j in range(5):
            v, v1, v2, lap, Vv = [F(i == j) for i in range(5)]
            euler = X1*v1+X2*v2
            from_time = -v/2 + lap/2 - euler/2 + Vv
            from_space = (lap-euler+(F(q,4)-1)*v)/2-F(q,8)*v+Vv
            assert from_time == from_space
            # For h=1+t the conjugated spatial generator has a
            # skew term (X.grad+1)/(2h) and the same quadratic trap.
            h = 1+t
            lap_z = lap-euler/h+(F(q,4)/h**2-1/h)*v
            euler_z = euler-F(q,2)/h*v
            assert lap_z/2+(euler_z+v)/(2*h)-F(q,8)/h**2*v == lap/2-F(q,4)/h**2*v
            n += 1
    print("Two Gaussian conjugations:", n, "jet tests")


def transfer():
    n = 0
    for dplus, dminus, l, sign in product((F(0), F(1, 5), F(4)), (F(1, 11), F(5)),
                                          (F(0), F(3), F(10**6)), (-1, 1)):
        b = F(-4, 3)
        bnew = b-(dplus-dminus)*l
        s, t = F(5, 8), F(1, 9)
        assert sign*(b+s-t) == sign*(bnew+s+dplus*l-t-dminus*l)
        beta, hgap, bgap, delta = F(7, 8), F(21), F(22), F(1, 100)
        D = hgap+bgap+beta*l-(dplus+dminus)*l+delta
        assert D+(dplus+dminus)*l-bgap-beta*l == hgap+delta
        n += 1
    print("Transfer (14)-(15):", n, "exact exponent checks")
    for s, t, x in product((F(1), F(4), F(777)), (F(1, 100), F(1)), range(-9, 10)):
        # Choose B=s^2, B+tau=(s+t)^2 and offset the means by 2st.
        B = s*s
        tau = (s+t)**2-B
        d = 2*s*t
        exponent = x*x/(2*B)-(x-d)**2/(2*(B+tau))
        assert exponent+d*d/(2*tau) == (tau*x+B*d)**2/(2*B*tau*(B+tau))
        assert 0 <= d <= tau and exponent >= -tau/2
    print("Terminal Gaussian comparison: 114 exact checks")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    early_insertion()
    budgets()
    log_generator()
    transfer()
    print("PASS (algebra and normalizations only)")
