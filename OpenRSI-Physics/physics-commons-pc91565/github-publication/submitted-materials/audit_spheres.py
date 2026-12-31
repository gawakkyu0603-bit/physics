"""Independent rational check for PC-91565. No input files required."""
from fractions import Fraction as F
from math import comb
from functools import lru_cache


@lru_cache(None)
def homogeneous(a, d):
    # Coefficients of (4+z)^a (1+z)^d
    return tuple(sum(comb(a, i)*4**(a-i)*comb(d, j-i)
                     for i in range(max(0, j-d), min(a, j)+1)) for j in range(a+d+1))


def independent(n):
    N = n+5
    # Each key a,b denotes x^a y^b, x=1-y, after division by y.
    c = F(3, 20)
    terms = [(0, n, -F(2*n+3,n+1)), (1, n-1, 2*n-1),
             (1, n+2, -(6*n+1)*c), (3, n, -(6*n+1)*c*n)]
    if n == 1:
        terms.append((0, 1, 7*c))
    # Directly expand (1-u)^n in integral of u^k on [0,x].
    for j in range(n+1):
        for k in range(1, 5):
            terms.append((j+1, k-1, F((2*n+3)*comb(n,j)*(-1)**j, k+j+1)))
    # y=3z/(4+4z), x=(4+z)/(4+4z), multiply by (4+4z)^N.
    poly = [F(0)]*(N+1)
    for a,b,w in terms:
        factor = w*3**b*4**(N-a-b)
        for j,h in enumerate(homogeneous(a,N-a-b)):
            poly[j+b] += factor*h
    return [F(value, 4**N*comb(N,j)) for j,value in enumerate(poly)]


if __name__ == "__main__":
    coeffs = [(value,n,j) for n in range(1,45) for j,value in enumerate(independent(n))]
    print(len(coeffs), min(coeffs))
    if min(coeffs)[0] <= 0:
        raise ArithmeticError("Nonpositive coefficient")
    print("Tail tests", F(3,4)**44*44*(12+2*44**2), F(3,4)*F(45,44)**3)

