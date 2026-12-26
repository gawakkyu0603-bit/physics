"""PC-91004. Rational certificate. Run with assertions enabled."""
from fractions import Fraction as F
from math import isqrt
c, b, d = F(58,25), F(9,25), F(1,10)
e, k, a = F(19,20), F(21,25), F(1,30)
Q = 2**30
N = 4096

def low_min(A,B):
    """Lower bound for min_{s>=1} A*s+B/s."""
    assert A >= 0 and B >= 0
    if B <= A:
        return A+B
    w = A*B
    m = isqrt(w.numerator*Q**2//w.denominator)
    assert F(m*m,Q**2)<=w
    return F(2*m,Q)

def bound(l,u):
    """Assume l <= g <= u, x=g^2."""
    L,U = l*l,u*u
    # h=(1-x)(c-b*x-d*x^2), W=-h'
    W = c+b-2*(b-d)*L-3*d*L*L
    assert c-b-d>0 and b>d and W>=c-b-d
    hlo = (1-U)*(c-b*U-d*U*U)
    hhi = (1-L)*(c-b*L-d*L*L)
    A = L*(1-2*(b+d*U)*(1-L))
    inner = e*(1-U)+low_min(A,k*(1-U))
    B = (1-u)*(1-a)*hlo
    # Tangents to a^2*(s-1)^2 at s=1+j.
    outer = max(1-2*a-2*a*u*hhi-a*a*(2*j+j*j)
                + low_min(2*a+2*a*a*j,B) for j in range(7))
    assert min(inner,outer)>0
    val = U*W*W/min(inner,outer)
    return -((-val.numerator*Q)//val.denominator)

if __name__ == '__main__':
    assert __debug__
    assert 2*(b+d)<1 and 0<a<1 and c>b+d
    total = sum((2*i+1)*bound(F(i,N),F(i+1,N)) for i in range(N))
    M = F(total,Q*N*N)
    L = 1+2*c-e/2-k/3
    H = L-M
    print("Intervals in g",N)
    print("Integral of the majorant",M)
    print("Source weight mean",L)
    print("Difference",H)
    print("Upper bound on C_* squared",1/(2*H))
    assert H>0 and 2*H*F(432,1000)**2>1
    print("PASS C_* < 0.432")
