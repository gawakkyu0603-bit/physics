"""Exact checks for the small-support exclusions. Standard Python only."""
from fractions import Fraction as F
from math import comb, factorial


def check(test):
    if not test:
        raise ArithmeticError("support check failed")


def difference(n,m):
    """Coefficients after dividing the power polynomial by x."""
    out=[F(comb(n,j),n**j) for j in range(n+1)]
    out[0]-=1
    for k in range(1,m):
        q=[F((-1)**j*comb(k-1,j-1),factorial(j)) for j in range(1,k+1)]
        for i,x in enumerate(q):
            for j,y in enumerate(q):
                out[2+i+j]-=x*y
    check(out[0]==0)
    return out[1:]


def positive(b,k=0):
    """Bernstein coefficients and midpoint subdivision."""
    if min(b)>0:
        return k,1
    check(k<32)
    left,right=[],[]
    while b:
        left.append(b[0])
        right.append(b[-1])
        b=[(x+y)/2 for x,y in zip(b,b[1:])]
    a,n=positive(left,k+1)
    b,m=positive(right[::-1],k+1)
    return max(a,b),n+m


def test_point(n,m,s):
    ell=n-2*m
    C=sum(comb(n,i)**2 for i in range(m))
    lhs=C*sum(comb(j+2*m-2,j)*s**j for j in range(ell+2))
    rhs=comb(n,m)**2*comb(n-1,ell+1)*s**ell*(1-s)
    return lhs<rhs


if __name__=="__main__":
    check((4*13**4)**2>2*factorial(5)**2*F(272,100)**13)
    for m,n0 in [(2,5),(3,19),(4,43)]:
        coeff=difference(n0,m)
        result=positive([x/comb(n0-1,i) for i,x in enumerate(coeff)])
        print("M, cutoff, Bernstein depth and leaves",m,n0,result)
        for n in range(2*m+1,n0):
            check(any(test_point(n,m,F(j,100)) for j in range(1,100)))
        print(n0-2*m-1,"smaller orders excluded")
