"""Rational enclosures for the shape of G. Python 3 standard library."""
from fractions import Fraction as F
from math import factorial
from functools import lru_cache

def require(ok):
    if not ok:
        raise ArithmeticError("unresolved comparison")

Q = 10**25
N = 50
tail = F(1, 10**8)
require(sum(F(64,3)**i/factorial(i) for i in range(25)) * tail > 1)

def initial(j, n):
    # P^(j)(0) on 0 <= y <= 2, exponential through index n.
    return sum(2**(3*j+1)*F(-64,3)**k / ((2*j+6*k+1)*factorial(k))
               for k in range(n+1))

M = [(initial(j,101), initial(j,100)+tail) for j in range(3)]
for j in range(N+4):
    M.append(tuple((8*j+4)*x for x in M[j]))
require(all(0 < l <= h for l,h in M))

def floor(t):
    return t.numerator // t.denominator

def jet(j):
    a = [(floor(Q*l/factorial(n)), -floor(-Q*h/factorial(n)))
         for n,(l,h) in enumerate(M[j:j+N+1])]
    b = 2*sum(M[n+j][1]*F(3,2)**n / factorial(n)
              for n in range(N+1,N+4))
    return a, -floor(-Q*b)

jets = [jet(j) for j in range(4)]

@lru_cache(None)
def value(k, d):
    require(d > 0 and 2*abs(k) <= 3*d)
    out = []
    for a,b in jets:
        l = h = 0
        for m,n in reversed(a):
            l,h = min(k*l,k*h)//d + m, n - ((-max(k*l,k*h))//d)
        require(l > b)
        out.append((l-b,h+b))
    return out

def shape(k):
    p,q = value(k,100)[:2]
    return F(q[0],p[1]**2), F(q[1],p[0]**2)

def main():
    d = 4000
    for k in range(-66*d//100,40*d//100):
        a,b,c = [p[0] for p in value(k,d)[:3]]
        A,B,C,H = [p[1] for p in value(k+1,d)]
        require(A*A*H + 6*B**3 < 6*a*b*c)
    print("G'' < 0 on [-0.66,0.40] in",106*d//100,"cells")
    for k in range(33,100):
        require(shape(-33+k+1)[0] > shape(-33-k)[1])
    print("Left comparison passed on 67 cells")
    for k in range(20,100):
        require(shape(20+k)[1] < shape(20-k-1)[0])
    print("Right comparison passed on 80 cells")

if __name__ == "__main__":
    main()
