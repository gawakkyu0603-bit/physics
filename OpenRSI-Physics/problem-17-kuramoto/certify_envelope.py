"""Outward-rounded integer proof of phase-restricted Kuramoto extremum, n <= 4000."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil

S=10**24


def atan_recip(k):
    # Alternating series, with the difference between successive truncations bounding the tail.
    v=F(); i=0
    while True:
        term=F((-1)**i,(2*i+1)*k**(2*i+1)); w=v+term
        if abs(term)<F(1,100*S): return min(v,w),max(v,w)
        i+=1;v=w


a,b=atan_recip(5);c,d=atan_recip(239)
pi_lo=(16*a-4*d)*S;pi_hi=(16*b-4*c)*S
PI=(pi_lo.numerator//pi_lo.denominator,ceil(pi_hi))


def posprod(x,y,den=1):
    return (x[0]*y[0]//(S*den),-((-x[1]*y[1])//(S*den)))


@lru_cache(maxsize=None)
def sin_pi(t):
    t=t%2
    if t>1:
        a,b=sin_pi(t-1);return -b,-a
    if t>F(1,2):return sin_pi(1-t)
    if t==0:return (0,0)
    if t==F(1,2):return S,S
    n,d=t.numerator,t.denominator
    x=PI[0]*n//d,ceil(F(PI[1]*n,d)); xx=posprod(x,x)
    term=x; lo,hi=x
    for j in range(1,17):
        term=posprod(term,xx,(2*j)*(2*j+1))
        if j%2:lo-=term[1];hi-=term[0]
        else:lo+=term[0];hi+=term[1]
    # First omitted term has negative sign after j=16.
    return lo-posprod(term,xx,34*35)[1],hi


def ratio(num,den):
    a,b=num;c,d=den;assert c>0
    v=[F(a,c),F(a,d),F(b,c),F(b,d)];return min(v),max(v)


def upper(m,b):
    t=F(1,m); count=2*b-1
    coslo,coshi=sin_pi(F(1,2)+2*b*t); assert coshi<0
    # Cost threshold c^2 - c on a negative cosine; decreasing in c.
    lamlo=1/((F(coslo,S)**2)-F(coslo,S)); lamhi=1/((F(coshi,S)**2)-F(coshi,S))
    dir_one=ratio(sin_pi(count*t),sin_pi(t));dir_two=ratio(sin_pi(2*count*t),sin_pi(2*t))
    balance=dir_one[1]-(count+dir_two[0])/2
    return (count+max(lamlo*balance,lamhi*balance))/m


def main():
    limit=4000; cap=F(2614,3823);best=F();equal=[]; cases=0
    for m in range(5,limit+1):
        central=34*m//100
        vals=[upper(m,b) for b in range(max(m//4+1,central-2),min(m//2,central+3)+1)]
        assert vals;bound=min(vals)
        for k in range(1,limit//m+1):
            n=m*k; deg=ceil(n*bound)-2
            if m==19:deg=k-1+2*((deg-k+1)//2)
            v=F(deg,n-1); assert v<=cap,(m,k,n,deg,float(bound),v)
            if v==cap:equal.append((m,k,n,deg))
            best=max(best,v);cases+=1
    print('n <=',limit,'polygon/multiplicity cases verified',cases)
    print('maximum permitted by rigorous upper bounds',best,'equality cases',equal)
    assert best==cap and equal==[(16,239,3824,2614)]
    def cosine(d):return tuple(F(z,S) for z in sin_pi(F(1,2)+F(d,8)))
    gap=[]
    for f in range(1,16):
        lower=F()
        for j,k in enumerate((239,239,239,239,232),1):
            lo,hi=cosine(j*f);lower+=2*k*min(x*y for x in cosine(j) for y in (1-hi,1-lo))
        gap.append(lower)
    transverse=239+2*239*sum(cosine(j)[0] for j in range(1,5))+4*232*cosine(5)[0]
    assert min(gap)>F(1779,100000) and transverse>846
    print('cell Fourier gaps > 0.01779; orthogonal complement > 846')


if __name__=='__main__': main()
