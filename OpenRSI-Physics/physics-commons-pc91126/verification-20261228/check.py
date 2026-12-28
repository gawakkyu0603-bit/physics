"""Integer and rational checks for the PC-91126 supplement.

Run with Python 3.10+ and assertions enabled. The upper certificate is
the upper() function from the accepted solution, Section 10.
"""
from fractions import Fraction as Q
from math import isqrt


# Rows give the left endpoint coefficients and the interval multiplier,
# all in units of 1/100000. The last row gives only the endpoint.
TABLE = [
    (160238, 10805, 87360),
    (159384, 18218, 97255),
    (157726, 25606, 105666),
    (155771, 30240, 112546),
    (153563, 32979, 118126),
    (151201, 34476, 122647),
    (148776, 35128, 126319),
    (146354, 35182, 129305),
    (143981, 34797, 131738),
    (141682, 34088, 133723),
    (139471, 33141, 135343),
    (137355, 32017, 136665),
    (135336, 30766, 137742),
    (133411, 29428, 138620),
    (131577, 28034, 139333),
    (129829, 26608, 139911),
    (128163, 25169, 140378),
    (126574, 23734, 140754),
    (125056, 22315, 141055),
    (123604, 20920, 141295),
    (122214, 19558, 141485),
    (120882, 18234, 141634),
    (119604, 16952, 141750),
    (118375, 15716, 141840),
    (117194, 14526, 141908),
    (116055, 13385, 141959),
    (114958, 12292, 141997),
    (113898, 11249, 142024),
    (112874, 10254, 142042),
    (111884, 9307, 142055),
    (110925, 8407, 142063),
    (109996, 7553, 142068),
    (109095, 6744, 142071),
    (108220, 5978, 142072),
    (107370, 5254, 142073),
    (106544, 4571, 142073),
    (105740, 3927, 142073),
    (104958, 3320, 142074),
    (104196, 2749, 142075),
    (103453, 2213, 142078),
    (102729, 1709, 142081),
    (102022, 1238, 142085),
    (101332, 797, 142090),
    (100658, 385, 142097),
    (100000, 0, 0),
]

# A polynomial in r,z is a dictionary with index (power of r, power of z).
def product(a, b):
    c = {}
    for (i, j), m in a.items():
        for (k, l), n in b.items():
            key = (i+k, j+l)
            c[key] = c.get(key, 0) + m*n
    return c


def integral(p):
    return sum(Q(c, (i+1)*(j+1)) for (i, j), c in p.items())


def lower():
    P = 100000
    assert len(TABLE) == 45 and TABLE[-1][:2] == (P, 0)
    bound = Q(9, 2)
    for i, ((a, b, lam), (x, y, _)) in enumerate(zip(TABLE, TABLE[1:])):
        m = min(a, x)
        assert m > 0 and min(b, y) >= 0 and lam > 0
        j, da, db = i+4, x-a, y-b
        # 16*t, P*w, P*w - m, 3*P*G.
        t = {(0, 0): j, (1, 0): 1}
        w = {(0, 0): a, (1, 0): da, (0, 2): b, (1, 2): db}
        d = w.copy()
        d[0, 0] -= m
        g = {(0, 1): 3*j*da, (1, 1): 3*da,
             (0, 3): j*db-2*b, (1, 3): -db}
        # Polynomial part after multiplying the integral by 256*P.
        total = 4*lam + integral(product(t, product(w, w)))/(4*lam)
        total -= integral(product(t, w))
        # Replace (P*w)^(-2) by its Taylor polynomial at m, degree 14.
        p = product(t, product(g, g))
        for k in range(15):
            total += Q((-1)**k*(k+1)*lam, 9*m**(k+2))*integral(p)
            if k < 14:
                p = product(p, d)
        bound += total/(256*P)
    scale = 10**10
    cap = Q(-((-bound*scale)//1), scale)
    assert 0 < bound <= cap
    print("lower: intervals =", len(TABLE)-1, "L(3) <=", cap)
    assert (3-Q(12695, 100000))**4 > Q(2, 3)**6*(6*cap)**3



def upper(N=2**15, n=256):
    # t=j/N, a=X/P. Each affine segment has intercept Y/P.
    assert N % 4 == 0 and n >= 2
    P, S = N*2**30, 2**40
    n2 = n*n
    base = n2*P*P
    den = 2*n*S*(2*n2*P)**2
    assert den % (4*n2) == 0
    nodes = [(k*k, n2-k*k, S*base) for k in range(n+1)]
    X = 0
    for j in range(N // 4, 4*N):
        # Integer upper weights for composite trapezoids.
        X2 = X*X
        s0 = s1 = s2 = 0
        for k2, v, weight in nodes:
            w = 1+(weight-1)//(base-k2*X2)
            if k2 and v:
                w *= 2
            s0 += w
            s1 += w*v
            s2 += w*v*v
        z = 2*n2*(P-X)
        c2, c1, c0 = s2, 2*z*s1, z*z*s0
        # Solve the quadratic majorant for a candidate step, then verify it.
        budget = (N*den)//(4*(j+1))-den//(4*n2)
        Ymax = (isqrt(c1*c1-4*c2*(c0-budget))-c1)//(2*c2)
        step = max(1, (X-Ymax+j-1)//j)
        Y = X-j*step
        last = min(P,X+step)
        assert -P <= Y <= X < P and 2*(P-last)+Y >= 0
        assert 4*(j+1)*(c2*Y*Y+c1*Y+c0+den//(4*n2)) <= N*den
        if last == P:
            num, div = j*step+P-X, N*step
            print("upper: N =", N, "n =", n, "last j =", j)
            print("join time =", num, "/", div)
            # T-(2T/3)^(3/2) < 12963/100000, after squaring.
            assert 2*num >= 3*div
            assert 27*div*(100000*num-12963*div)**2 < 100000**2*8*num**3
            return
        X = last
    raise AssertionError("No join before time 4")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to run the certificates")
    lower()
    upper()
    print("certified: 12695/100000 < C < 12963/100000")
