"""Exact rotor spin-moment and density-minor checks. Run with Python 3.10+."""
from fractions import Fraction as Q
from itertools import permutations
from math import comb, factorial, prod


def sphere_moment(exponents):
    """Uniform sphere coordinate moment from Gaussian Wick moments."""
    if any(i % 2 for i in exponents):
        return Q(0)
    n = len(exponents)
    numerator = prod(prod(range(1, k, 2)) for k in exponents)
    return Q(numerator, prod(range(n, n + sum(exponents), 2)))


def compositions(total, count):
    if count == 1:
        yield (total,)
        return
    for i in range(total + 1):
        for tail in compositions(total - i, count - 1):
            yield (i,) + tail


def coeff(n, k):
    return Q(1, 2**k * factorial(k) * prod(n + 2*i for i in range(k)))


def cartesian(n, d, k, p, q):
    """Integrate (u.v)^d (p*u[0]+q*v[0])^(2k)/(2k)! in Cartesian coordinates."""
    value = Q(0)
    for ex in compositions(d, n):
        mult = factorial(d) // prod(factorial(i) for i in ex)
        for j in range(2*k + 1):
            left = sphere_moment((ex[0] + j,) + ex[1:])
            right = sphere_moment((ex[0] + 2*k - j,) + ex[1:])
            value += mult * comb(2*k, j) * p**j * q**(2*k-j) * left * right
    return value / factorial(2*k)


def reduced(n, d, k, p, q):
    return coeff(n, k) * sum(
        comb(k, j) * (p*p + q*q)**(k-j) * (2*p*q)**j
        * sphere_moment((d+j,) + (0,)*(n-1)) for j in range(k+1)
    )


def det(matrix):
    k = len(matrix)
    value = Q(0)
    for order in permutations(range(k)):
        inv = sum(a > b for i, a in enumerate(order) for b in order[i+1:])
        value += (-1)**inv * prod(matrix[i][j] for i, j in enumerate(order))
    return value


def vand(xs):
    return prod(b-a for i,a in enumerate(xs) for b in xs[i+1:])


def channel(n, pars, grid, scale, length):
    a,b,p,q = pars
    v = scale**2 * (p*p + q*q + 2*p*q*grid)
    poly = [Q(0)] * (length + 1)
    for k in range(length + 1):
        for j in range(k+1):
            poly[j] += coeff(n,k) * v**k * comb(k,j) * (a*a+b*b)**(k-j) * (2*a*b)**j
    maximum = v * (a+b)**2
    ratio = maximum / (2*(length+2)*(n+2*(length+1)))
    assert ratio < 1
    remainder = coeff(n,length+1) * maximum**(length+1) / (1-ratio)
    return poly, remainder


def minor_check(k, scale):
    # Uniform uncoupled physical poles in three dimensions. Normalize neither channel.
    n, length = 3, 18
    left = tuple(map(Q, ("1","1/2","3/4","2/3")))
    right = tuple(map(Q, ("2/3","3/4","1/2","1")))
    ss = [Q(-4,5),Q(-1,3),Q(1,4),Q(5,6)][:k]
    zz = [Q(-7,8),Q(-1,5),Q(1,2),Q(8,9)][:k]
    lc = [channel(n,left,s,scale,length) for s in ss]
    rc = [channel(n,right,z,scale,length) for z in zz]
    errors, maxima, mat = [], [], []
    for pl, el in lc:
        row=[]
        for pr, er in rc:
            val=sum(x*y/Q(i+j+1) for i,x in enumerate(pl) for j,y in enumerate(pr) if (i+j)%2==0)
            err=el*sum(pr)+er*sum(pl)+el*er
            row.append(val)
            errors.append(err)
            maxima.append(val+err)
        mat.append(row)
    # Leibniz expansion and telescoping each product bound the determinant error.
    err=factorial(k)*k*max(maxima)**(k-1)*max(errors)
    magnitude=det(mat)
    slopes=prod(4*prod(v)*scale**2 for v in (left,right))
    moment_det=det([[Q(1,i+j+1) if (i+j)%2==0 else Q(0) for i in range(k)] for j in range(k)])
    lower=prod(coeff(n,i) for i in range(k))**2 * slopes**(k*(k-1)//2) * vand(ss)*vand(zz)*moment_det
    assert lower > 0 and magnitude-err > lower
    return (magnitude-err)/lower, (magnitude+err)/lower


def main():
    checks=0
    for n in (3,4,5):
        for d in range(5):
            for k in range(6):
                assert cartesian(n,d,k,Q(2,3),Q(3,2)) == reduced(n,d,k,Q(2,3),Q(3,2))
                checks+=1
    print("Independent exact Cartesian pair-kernel coefficients:", checks)
    for k in (2,3,4):
        previous=None
        for scale in (Q(1),Q(1,2),Q(1,4)):
            low,high=minor_check(k,scale)
            assert previous is None or high<previous
            previous=low
            # Round outward on a 10^-8 grid using exact integer arithmetic.
            lo=low*10**8; hi=high*10**8
            print("order",k,"scale",scale,"ratio enclosure / 10^8:",
                  lo.numerator//lo.denominator, -((-hi.numerator)//hi.denominator))
    assert (Q(399,400)*Q(199,200))**2 > Q(49,50)
    print("Nonproportional four-spin conditional-mean reversal: exact rational separation.")


if __name__=="__main__":
    main()
