"""Central moment and background step certificates. Standard library only."""
from math import isqrt
from fractions import Fraction as F

Q=1<<40
xs=list(range(10,200,10))+[195,198,199]
weights=[-1274185,-192700,-51303,-28469,-13340,-9467,-6875,-3957,-3125,-2041,-1752,-1464,-1439,-1056,-2666,2220,1344,553,368,228,91,95]
shift=996
data=[(200-i,40000-i*i,i*i*200,w) for i,w in zip(xs,weights)]
def rad(a,b):
    return isqrt((a*Q)//b) if a>0 else 0

def high(a,b,c,l,r,t):
    u=(200*Q-a*l)*b
    v=(200*Q-a*r)*b
    h=c*t
    d=200*b
    if v>h:return rad(v,d)+1-rad(v-h,d)
    return rad(min(u,h),d)+1

def low(a,b,c,l,r,t):
    u=(200*Q-a*l)*b
    v=(200*Q-a*r)*b
    if v<=0:return 0
    h=c*t
    d=200*b
    return max(0,min(rad(u,d)-rad(u-h,d)-1,rad(v,d)-rad(v-h,d)-1))

def verify():
    if not (len(xs)==len(weights) and weights==sorted(weights,key=lambda w:w>0) and shift+sum(w for w in weights if w>0)<=9000):raise ArithmeticError('c')
    if not all(w<=0 or b*200<=c for a,b,c,w in data):raise ArithmeticError('t')
    counts=last=0
    stack=[(Q,0,Q,0)]
    while stack:
        l,t,h,d=stack.pop()
        r=l+8*h
        counts+=1
        last=max(last,d)
        bound=shift*Q-1000*l
        for a,b,c,w in reversed(data):
            if w>0:bound+=w*high(a,b,c,l,r,t+h)
            elif bound<=0:break
            else:bound+=w*low(a,b,c,l,r,t)
        if bound<=0:continue
        if d>=30:raise ArithmeticError(l/Q,t/Q,d,bound/Q)
        z=h//2
        stack.extend((l+i*8*z,t+j*z,z,d+1) for i in range(2) for j in range(2))
    value=(shift+sum(F(i,200)**5*w for i,w in zip(xs,weights)))/1000
    print('Boxes',counts,'depth',last)
    print('Dual lower bound',value,float(value))
def upper_check():
    # Upper bound 1/8 times the Eddington inverse of a step, in i_5 units.
    r=F(70710678118,10**11)
    s=F(70710678119,10**11)
    if not 2*r*r<1<2*s*s:raise ArithmeticError("sqrt")
    u=F(9,50)
    def root(v):
        return isqrt(Q*Q*v.numerator//v.denominator)
    N=10000
    for i in range(1800,N):
        a,b=F(i,N),F(i+1,N)
        t=root((1-r*u)**3/(1-s*b)**5)+1
        t+=root((1+s*u)**3/(1+r*a)**5)+1
        if 1000*(t-2*Q)>=999*16*root(a**7):
            raise ArithmeticError("upper",i)
    print("Step test",N-1800,"intervals")

def constants():
    from math import gamma, sqrt, pi
    def beta(x,y):return gamma(x)*gamma(y)/gamma(x+y)
    a=48*sqrt(2)/(5*pi)
    D0=8*sqrt(2)*a/(3*1.75)
    L=a*beta(21/4,.5)*beta(31/8,.5)/(54*sqrt(2))
    M=(shift+sum(F(i,200)**5*w for i,w in zip(xs,weights)))/1000
    S=.82**1.5/(2*beta(4.5,1.5))
    print("Upper slope (approximate)",S)
    print("Lower and upper coefficients (approximate)",L*sqrt(D0/(7.5-.75*M)),L*sqrt(D0/S))

if __name__=='__main__':
    verify()
    upper_check()
    constants()
    print("PASS")
