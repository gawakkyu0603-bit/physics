"""Exact formal coefficient checks for the one-reference construction.

Run with Python 3.9+ and no external modules. These are diagnostics of the
transfer identities. The stability estimates are analytic.
"""
from fractions import Fraction as F
from math import factorial

def require(test):
    if not test:
        raise ArithmeticError("coefficient mismatch")

def add(a,b):
    return tuple((a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0)
                 for i in range(max(len(a),len(b))))
def mul(a,b):
    if not a or not b:return ()
    c=[0]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):c[i+j]+=u*v
    return tuple(c)
def scale(a,b):return tuple(b*u for u in a)
def integral(a):
    # Primitive with value zero at x=1.
    c=tuple(F(u,i+1) for i,u in enumerate(a))
    return (-sum(c),)+c
def deriv(a):return tuple(i*a[i] for i in range(1,len(a)))
def atzero(a):return a[0] if a else F(0)

M,N=5,6
def verify(v):
    require(atzero(v)==0 and sum(v)==0)
    # Coefficients in the profile multiplier and in kappa, independently.
    Y,Yp={},{}
    for m in range(M+1):
        for n in range(N+2):
            def u(i,j):return Y.get((i,j),())
            source=add(u(m,n-2),add(mul(deriv(v),u(m-1,n)),mul(mul(v,v),u(m-2,n))))
            boundary=F((-1)**n,factorial(n)) if m==0 else F(0)
            Yp[m,n]=add((n*boundary,),integral(source))
            Y[m,n]=add((boundary,),integral(Yp[m,n]))
    # Ordered exponentials have signs -,+,-,+,... starting at the left.
    # For odd m, recurse from the right by prepending a point.
    B={(0,0):(F(1),)}
    for m in range(1,M+1):
        for n in range(N+1):
            s=()
            for j in range(n+1):
                prod=mul(v,B.get((m-1,n-j),()))
                term=scale((0,)*j+prod,F((2*(-1)**m)**j,factorial(j)))
                s=add(s,term)
            B[m,n]=scale(integral(s),-1)
        mass=-atzero(integral(v))
        require(atzero(B[m,0])==mass**m/factorial(m))
    checks=0
    for m in range(M+1):
        for n in range(N+1):
            left=atzero(Yp[m,n+1])+atzero(Y[m,n])
            right=-2*atzero(B[m,n]) if m%2 else 0
            require(left==right)
            checks+=1
    return checks

tests=[(0,0,1,-2,1),(0,0,1,-4,5,-2)]
print("Exact transfer coefficients",sum(verify(v) for v in tests))
print("PASS")
