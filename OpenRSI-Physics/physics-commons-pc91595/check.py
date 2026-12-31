"""Independent algebraic checks for PC-91595. Standard library only."""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


def require(ok):
    if not ok:
        raise ArithmeticError("identity failed")


def moment_polynomial(z):
    # Complete homogeneous polynomials through degree four.
    H = [1,0,0,0,0]
    for x in z:
        for j in range(1,5):
            H[j] += x*H[j-1]
    S,Q,T,R = [sum(x**i for x in z) for i in range(1,5)]
    M1,M2,M3,M4,M5 = 1,H[1],H[2]+1,H[3]+H[1],H[4]+H[2]
    # Twice the middle expression on the right of (5).
    value = 2*(4+2*Q+R-M1-2*M3-M5)+S*(2*M2+M4)
    return 12*value,24+12*Q+18*R+S**4-3*Q**2-4*S*T


def direct(z):
    # Differentiate the quotient for v_j directly. These tests use
    # distinct rational z and do not use the moment reduction.
    z = tuple(map(F,z))
    d = [-(1+x*x)**2/4 for x in z]
    dd = [-x*(1+x*x)*t for x,t in zip(z,d)]
    v,dv,ddv = [],[],[]
    for j,x in enumerate(z):
        others = [k for k in range(4) if k!=j]
        a = (1+x*x)/prod(x-z[k] for k in others)
        first = -x*(1+x*x)/2
        second = -(1+3*x*x)*d[j]/2
        for k in others:
            w = (d[j]-d[k])/(x-z[k])
            first -= w
            second -= (dd[j]-dd[k])/(x-z[k])-w*w
        v.append(a)
        dv.append(a*first)
        ddv.append(a*(second+first*first))
    p = [((x*x-1)/(1+x*x),2*x/(1+x*x)) for x in z]
    def contract(w):
        require(sum(w)==0)
        return tuple(sum(x*y[i] for x,y in zip(w,p)) for i in range(2))
    require(contract(v)==(0,0))
    a,b = contract(dv),contract(ddv)
    require(a==(1,-sum(z)/2))
    det = a[0]*b[1]-a[1]*b[0]
    require(det>0 and 96*det==moment_polynomial(z)[1])
    return det


def main():
    # Both sides of the reduced moment identity have degree at most 4
    # in each variable, so the product grid is unisolvent.
    for z in product(range(-2,3),repeat=4):
        a,b = moment_polynomial(z)
        require(a==b)
    print("Degree-four identity on 625 interpolation nodes passed")
    print("Raw determinants",direct([-1,0,1,2]),direct([0,1,2,3]))
    count=0
    for z in combinations([F(x,3) for x in range(-7,8)],4):
        direct(z)
        count+=1
    print("Direct second-derivative checks",count)
    # The block step in section 7, including all non-unit shifts as well.
    for q in range(5,601):
        for m in (2,3):
            for a in range(1,q):
                overlap=max(m-a,0)+max(m-q+a,0)
                require((overlap==m-1)==(a in (1,q-1)))
    print("Block overlap tests through q=600 passed")


if __name__=="__main__":
    main()
