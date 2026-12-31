"""Independent rational check using a different integrand expansion and a basis substitution."""
from fractions import Fraction as F
from math import comb

def calc(n):
    # Form y*poly by first expanding (1-xv)^n in x, then x=1-y.
    h=[F(0)]*(n+7)
    def xy(j,k,c):
        for l in range(j+1):
            h[l+k]+=c*(-1)**l*comb(j,l)
    for k in range(5):
        for i in range(n+1):
            xy(i+1,k,F((2*n+3)*(-1)**i*comb(n,i),k+i+1))
    xy(0,0,-F(2*n+3,n+1))
    xy(1,n,2*n-1)
    if n==1: xy(0,2,F(21,20))
    xy(1,n+3,-F(3*(6*n+1),20))
    xy(3,n+1,-F(3*n*(6*n+1),20))
    assert not h[0]
    # y=(3/4)*z/(1+z). Multiply by (1+z)^N and normalize coefficients.
    N=n+5
    c=[F(0)]*(N+1)
    for j,a in enumerate(h[1:]):
        for k in range(N-j+1):
            c[k+j]+=a*F(3,4)**j*comb(N-j,k)
    return [a/comb(N,i) for i,a in enumerate(c)]

data=[(v,n,i) for n in range(1,45) for i,v in enumerate(calc(n))]
print("alternative minimum",len(data),min(data))
assert min(data)==(F(1177,30720),1,6)
for j in [44,45]:
    print(j, float(j*(12+2*j*j)*F(3,4)**j))

