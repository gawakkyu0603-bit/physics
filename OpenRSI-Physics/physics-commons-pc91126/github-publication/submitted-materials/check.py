"""Exact finite certificates for the auxiliary bounds in Section 10.

Run with Python 3.10+ and assertions enabled. Uses only integers and math.isqrt.
The convergence proof and the exact value in (1) are independent of these checks.
"""
from math import isqrt


def lower(N=2**18):
    # Area at j/N is bounded above by X/(2*N*N).
    assert N % 4 == 0
    X = (N // 4)**2
    for j in range(N // 4, 3*N):
        d = max(j*j-X-2*N, 0)
        l = j+1
        num = N*(4*l**4 - 3*d*d)
        den = 4*l**3
        assert num > 0
        X += 1+isqrt((num-1)//den)
    # Show 3-(2/3)^(3/2)*(6L)^(3/4) > 12393/100000 by fourth powers.
    print("lower: N =", N, "X =", X, "at time 3")
    assert (300000-12393)**4 * 3**6 * (2*N*N)**3 > 100000**4 * 2**6 * (6*X)**3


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
    print("certified: 12393/100000 < C < 12963/100000")
