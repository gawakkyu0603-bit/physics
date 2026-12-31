"""Exact small checks for the two-scale predictor inequality and grid filter."""
from fractions import Fraction as Q
from math import isqrt,comb

def need(v):
    if not v:
        raise ArithmeticError("verification failed")

lo,hi=Q(61803,100000),Q(61804,100000)
need(lo*lo+lo<1<hi*hi+hi)
x=Q(9,40)
def A(p):
    return p*(1+x*x)-4*(1-p)*x

b=1-lo
need(A(lo)-4*hi*x*(1+x)*b-3*x*x*b*b>Q(1,50))
need(A(hi)**2/(8*lo*x*(1+x)*(1-x)**2)<Q(115,1000))
need((4*b)**13<2**8 and (4*(1-hi))**5>2**3)
need(Q(3,2)*Q(5,8)/8>Q(115,1000))
need(2*(Q(13,8)-1)*Q(8,5)==2)
print("Gate bounds and strict exponent comparison passed.")

def cheb(a,b,d):
    f,g=1,a
    for _ in range(d-1):
        f,g=g,2*a*g-b*b*f
    return g

def test(m):
    # T=b=1 in the paper, m=128.
    values=[1]*m
    for s in range(m.bit_length()-1):
        k=2**s
        D=100+(1+isqrt((m-1)//k))*(8+s)
        v0=cheb(m+k,m-k,D)
        for j in range(m):
            v=cheb(m+k-2*j,m-k,D)
            need(abs(v)<=v0)
            values[j]*=v
    need(max(map(abs,values[1:]))*10**18<values[0])
    seq=values[::-1]
    deltas=[]
    while seq:
        deltas.append(seq[0])
        seq=[y-x for x,y in zip(seq,seq[1:])]
    for n in range(m):
        need(sum(a*comb(n,j) for j,a in enumerate(deltas[:n+1]))==values[m-1-n])
    print("Exact integer Newton reconstruction:",m,"points.")
test(128)
