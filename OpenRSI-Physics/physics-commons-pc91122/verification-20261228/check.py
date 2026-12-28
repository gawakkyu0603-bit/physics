"""Check the kernel identity constants on rational grids. See original check.py for Z."""
from fractions import Fraction as F
# For 0<=r=h/d<=1/4, (1-2r)^(-5/2) <= 1+60 r
# follows from the derivative bound 5*2^(7/2)<60.
assert 25*2**7<60**2
for j in range(1001):
    r=F(j,4000)
    assert (1-2*r)**5*(1+60*r)**2>=1
    k=F(1000+j,10000)
    p=2/(k*(1+k))
    dp=-2*(1+2*k)/(k*(1+k))**2
    b=4/(k*(1+k))
    c=(1+2*k)/(k*(1+k))-3
    assert dp+c*p+3*b/2==0
    assert dp/2+c*p/2+b==b/4
    rho=k/(1-k)
    assert (2/k+2/(1-k)-p)/rho==b
    assert F(4,15)/F(2,3)*(2*rho)==4*rho/5
    assert 15*k**4-8*k**3-24*k*k+24*k+1 > 1
print("1001 rational values for the half-integral remainder and endpoint identities passed")
