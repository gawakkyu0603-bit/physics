"""Exact checks for PC-91033. The decimal comparisons at the end are diagnostics."""
from fractions import Fraction as F
from math import factorial, exp, sqrt, pi

# Poisson deletion, with common exponential cancelled. Binomial tagging.
for k in range(1, 14):
    for p in (F(1,3), F(2,5)):
        assert k*p**k/factorial(k) == p*p**(k-1)/factorial(k-1)
        n=17
        def C(n,k): return F(factorial(n),factorial(k)*factorial(n-k))
        assert k*C(n,k)*p**k*(1-p)**(n-k) == n*p*C(n-1,k-1)*p**(k-1)*(1-p)**(n-k)
print('Deletion and tagged-point identities OK')

# Continuous broken line from (T,0) to (R,R). Include both signs of T.
for T in [F(i,7) for i in range(-18,19)]:
    R=F(5)
    for u in (F(-1,4), F(4,3), F(2)):
        v=(2*R/(R-T)-u)
        assert (R-T)*(u*u+v*v)/2-R == (R-T)*((u-1)**2+(v-1)**2)/2+T
print('Slope correction OK')

# Integral of two affine polynomials against exp(-2as).
def dot(p,q,a):
    return sum(x*y*factorial(i+j)/(2*a)**(1+i+j)
               for i,x in enumerate(p) for j,y in enumerate(q))
A,B=(1,1),(1,0)
aa,ab,bb=[dot(p,q,F(1)) for p,q in [(A,A),(A,B),(B,B)]]
assert (aa,ab,bb)==(F(5,4),F(3,4),F(1,2))
for z in [F(i,11) for i in range(1,101)]:
    x,y,r=2+z*aa,1+z*ab,1+z*bb
    det=x*r-y*y
    assert det==1+3*z/4+z*z/16
    assert z*(4*r-4*y+x)/det-2*z/(1+5*z/8)==z**3/(32*(1+5*z/8)*det)
for a in [F(i,23) for i in range(8,41)]:
    zx=-1-1/(2*a)
    p,q=(1,-a),(-1,a-1)
    cross=dot((a*zx,),p,a)+dot((-1-a*zx,),q,a)
    norm=2*(dot(p,p,a)+dot(q,q,a))
    b=2*a*a+a-F(1,2)
    e=a*b/(2*(1+2*a*a))
    assert cross==-b/(4*a*a) and cross+norm*e==0
    assert (2*cross*e+norm*e*e)/4==-b*b/(32*a*(1+2*a*a))
print('Two projections and upper perturbation OK')
def f(z):
    return exp(-z)*z*(2+z/4)/(4*(1+3*z/4+z*z/16))
h=.001
lo=h/3*sum(f(i*h)*(1 if i in (0,50000) else 2+2*(i%2)) for i in range(50001))
a=sqrt(6)/(2*pi)
hi=pi/(4*sqrt(6))-(2*a*a+a-.5)**2/(32*a*(1+2*a*a))
print('Approximate bounds only: %.9f %.9f'%(lo,hi))
