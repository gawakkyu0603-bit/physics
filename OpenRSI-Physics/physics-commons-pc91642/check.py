"""Exact finite diagnostics for the slope and equality notes."""
from fractions import Fraction as Q
from itertools import product
from math import comb


def require(condition):
    if not condition:
        raise ArithmeticError("failed check")


def trim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def gcd(a, b):
    a, b = trim(a), trim(b)
    while b:
        while len(a) >= len(b):
            f, k = Q(a[-1], b[-1]), len(a) - len(b)
            for i, x in enumerate(b):
                a[k+i] -= f*x
            a = trim(a)
        a, b = b, a
    return [Q(x, a[-1]) for x in a]


def examples():
    # Coefficients of 2^d (x^d+y^d) at z=1.
    for d in range(4, 65, 4):
        F = [comb(d, i) * (1 + (-1)**i) for i in range(d+1)]
        require(F[0] == F[-1] == 2 and not any(F[1::2]))
        derivative = [i*F[i] for i in range(1, d+1)]
        require(gcd(F, derivative) == [1])
    for a, b in product((Q(0), Q(1, 2)), repeat=2):
        require((a*a + b*b == a+b) == (a == b == 0))
    require(max(i*(4-i) for i in range(5)) < min(i*(8-i) for i in range(1, 8)))
    print("even forms with distinct nonisotropic roots", 16)
    print("singular octic: maximum branch intersection 4, minimum Bezout product 7")


def polar_bounds():
    counts = [0, 0, 0]
    for d in range(3, 151):
        for e in range(d//2 + 1):
            # e=0 means both isotropic points absent.
            lo = (2 if e else 0) + int(d > 2*e)
            hi = (2 if e else 0) + d - 2*e
            for r in range(lo, hi+1):
                G = d*(d-1) - (d-r)
                require(G == d*(d-2)+r)
                B = d if e == 0 else (3*d-4 if e == 1 else 2*d)
                require(G > B)
                counts[min(e, 2)] += 1
    print("smooth numerical profiles (absent, transverse, tangent)", *counts)


def divisor_check():
    # Local orders i,j on the cover, Bz,Bw downstairs, local degree e.
    size = 0
    for e, x, y in product(range(1, 5), range(9), range(9)):
        Bz, Bw = Q(x, e), Q(y, e)
        for i, j in product(range(-8, 9), repeat=2):
            if i < -x or j < -y:
                continue
            require(j >= -e*min(Bw, Bz + Q(i-j, e)))
            require(j >= -e*max(Bz, Bw) + max(j-i, 0))
            size += 1
    print("local order checks including fractional bounds", size)


def shear():
    count = 0
    for k in range(-10, 11):
        if k == 0:
            continue
        # Each derivative multiplied by 17 t^3.
        dz = [-2*k, 0, 0, 17, 2*k]
        dw = [-2*k, -17, 0, 0, 2*k]
        require(gcd(dz, dw) == [1])
        for s in range(1, 21):
            t = Q(s, 3)
            eps = Q(k, 17)
            z = t + eps*(t*t + 1/(t*t))
            w = 1/t + eps*(t*t + 1/(t*t))
            x, y2 = (z+w)/2, -(z-w)**2/4
            require((x-eps*(2-4*y2))**2+y2 == 1)
            require(z-eps*(2-4*y2) == t)
            count += 1
    print("shear derivative gcd checks", 20, "parameter checks", count)


def imprimitive():
    # Four times t^3 times each derivative.
    for a in range(5, 201):
        dz = [-2, -2*a, 0, 4*a, 8]
        dw = [-8, -4*a, 0, 2*a, 2]
        require(gcd(dz, dw) == [1])
        require(Q(-dz[1], dz[3]) == Q(1, 2))
        require(Q(-dw[1], dw[3]) == 2)
    print("imprimitive derivative and inversion checks", 196)


if __name__ == "__main__":
    examples()
    polar_bounds()
    divisor_check()
    shear()
    imprimitive()
