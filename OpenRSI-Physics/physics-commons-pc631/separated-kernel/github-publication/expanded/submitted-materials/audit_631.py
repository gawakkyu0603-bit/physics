"""Independent numerical check at a=3/2. Uses only Python's standard library.

For rational sites, group the defining cosine series by a full period. Evaluate
the resulting Hurwitz zeta values by Euler--Maclaurin. Determinants use
Decimal arithmetic; these checks are numerical evidence and not certificates.
"""
from decimal import Decimal as D, getcontext
from fractions import Fraction as Q
from functools import cache
from math import comb, factorial

getcontext().prec = 73
pi = D("3.141592653589793238462643383279502884197169399375105820974944592307816406")
a = D("1.5")
k = D(2).sqrt() / (2*pi)
bernoulli = [Q(1)]
for n in range(1, 43):
    bernoulli.append(-sum(comb(n+1,j)*bernoulli[j] for j in range(n))/(n+1))

def dec(x):
    return D(x.numerator)/D(x.denominator)

@cache
def zeta(s,b):
    n = 64
    x = b+n
    ans = sum((b+j)**(-s) for j in range(n)) + x**(1-s)/(s-1) + x**(-s)/2
    rising = s
    for r in range(1,22):
        ans += dec(bernoulli[2*r])*rising*x**(1-s-2*r)/factorial(2*r)
        rising *= (s+2*r-1)*(s+2*r)
    return ans

@cache
def cosine(t):
    phi = pi*dec((t+1)%2-1)
    term = ans = D(1)
    for j in range(1,60):
        term *= -(phi*phi)/((2*j)*(2*j-1))
        ans += term
    return ans

@cache
def fourier(t):
    period = 2*t.denominator
    return (period*pi)**(-a)*sum(cosine((m*t)%2)*zeta(a,D(m)/period) for m in range(1,period+1))

def gram(u,v):
    return fourier(u-v)+fourier(u+v)-2*fourier(u)-2*fourier(v)+2*fourier(Q(0))

@cache
def residual(u,v):
    one = Q(1)
    mass = gram(one,one)
    return gram(u,one-v)-gram(u,one)*(gram(one,one-v)+gram(v,one))/mass

def det(rows):
    if len(rows)==1:
        return rows[0][0]
    return sum((-1)**j*h*det([row[:j]+row[j+1:] for row in rows[1:]]) for j,h in enumerate(rows[0]))

def constant(r):
    def entry(i,j):
        p=2*i+2*j+1-a
        gamma=pi.sqrt()
        h=D("0.5")
        while h<p:
            gamma*=h
            h+=1
        return 4*k*gamma*(1-D(2)**(-p))*zeta(p,D(1))/(factorial(2*i)*factorial(2*j))
    return det([[entry(i,j) for j in range(1,r+1)] for i in range(1,r+1)])

def alternant(xs):
    return det([[dec(x)**(2*j) for j in range(1,len(xs)+1)] for x in xs])

def check():
    for r in (1,2,3):
        B=constant(r)
        print(f"B_{r} = {B:.17g}")
        previous=None
        for scale in (1,2,4):
            xs=[Q(j,8*scale) for j in range(1,r+1)]
            zs=[Q(j+1,8*scale) for j in range(1,r+1)]
            value=det([[residual(x,z) for z in zs] for x in xs])
            ratio=value/(B*alternant(xs)*alternant(zs))
            assert ratio>1 and (previous is None or ratio<previous)
            previous=ratio
            print(f"  scale=1/{scale}: determinant / sharp bound = {ratio:.15g}")
    for t in (Q(1,8), Q(1,2), Q(7,8)):
        z=1-t
        assert residual(t,z)>constant(1)*dec(t*z)**2
    print("Three physical-diagonal (x+z=1) checks passed.")

if __name__ == "__main__":
    check()
