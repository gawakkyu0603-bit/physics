"""Arb certificate and floating-point diagnostics for solution.md.

Run python -B check.py with python-flint, NumPy and SciPy available.
"""
# Rigorous enclosure of K, independent of all diagnostics below.
from math import comb
import flint
from flint import acb, arb, ctx

ctx.prec=112
R=64
pi=arb.pi()

def regular_part(z,analytic):
    a=z*z
    total=acb(0)
    for sign in (-1,1):
        h=(sign*a/4).hypgeom([1],[2,2.5])/6
        u=1+sign*a*h
        total+=((1+u).log(analytic=analytic)-h.log(analytic=analytic))/2
        if sign==-1:
            total-=u
    return z*total

def middle(z,analytic):
    u=z.sin()/z
    w=z/z.sinh()
    def atanh(q):
        return ((1+q).log(analytic=analytic)-(1-q).log(analytic=analytic))/2
    return z*(atanh(u)-u+atanh(w))

def integrate(f,a,b):
    z=acb.integral(f,a,b,abs_tol=1e-22,rel_tol=1e-22)
    assert z.is_finite() and z.imag.contains(0)
    return z.real

def sine_moment(n,w):
    iw=acb(0,w)
    phase=(iw*R).exp()
    p=n+18
    box=arb(0,1)
    val=acb(box,box)/((p-1)*R**(p-1))
    for j in reversed(range(n,p)):
        val=(j*val-phase/R**j)/iw
    return val.imag

near=arb(1)/2+integrate(regular_part,0,1)
mid=sum(integrate(middle,j,j+1) for j in range(1,R))
tail=arb(0)
for m in (1,2,3):
    n=2*m+1
    tail+=sum((-1)**(m-j)*comb(n,j)*sine_moment(2*m,n-2*j)
              for j in range(m+1))/(4**m*n)
remainder=(arb(1)/(9*7*R**7*(1-arb(1)/R**2))+
           6*(R**2+2*R+2)*arb(-R).exp())
Kball=(1+near+mid+tail+arb(0,1)*remainder)*4/pi
print("python-flint",flint.__version__,"bits",ctx.prec)
print("near",near,"middle",mid,"retained tail",tail)
print("tail remainder bound",remainder)
print("K",Kball)
assert Kball>arb("8.39765103464595") and Kball<arb("8.39765103464599")
print("PASS (central slope enclosure)")

# Noncertified consistency checks only.
import sys
import numpy as np
import scipy
from scipy.linalg import expm
from scipy.integrate import quad
from scipy.optimize import root

X=np.array([[0.,1.],[1.,0.]])
Y=np.array([[0.,-1j],[1j,0.]])
Z=np.diag([1.,-1.])
print("versions",sys.version.split()[0],np.__version__,scipy.__version__)
# Confirm the transformed generator, including both signs of v.
for y,v,a in [(2.,-1.,-.34),(2.,5.,.24),(5.,2.,.6),(1.,-2.,-.4)]:
    D=expm((a/2)*Y)
    H=y*X-1j*v*Z
    Ht=(y*np.cosh(a)-v*np.sinh(a))*X+1j*(y*np.sinh(a)-v*np.cosh(a))*Z
    assert np.linalg.norm(np.linalg.solve(D,H@D)-Ht)<1e-13
print("basis identity OK")

# Smoothness of the test field is unnecessary. Use a monotone staircase.
vlist=np.array([3.,1.8,1.,.8,.5,.24])
detunings=np.r_[vlist,-vlist[::-1]]
def mat(x,k=12):
    A=np.eye(2,dtype=complex)
    for v in detunings[:k]:
        A=expm(-1j*(x*X+v*Z)/12)@A
    return A
for x in [.8,2.1-1j,3.4,4j]:
    L=mat(x,6)
    assert np.linalg.norm(X@L.T@X@L-mat(x))<1e-12
print("reflection and half-product identity OK")
for label,k,j,l,x0,sign in [('B',12,0,1,np.pi,1),
                            ('a',6,0,0,np.pi,-1),
                            ('b',6,1,0,2*np.pi,-1)]:
    def residual(z):
        r=mat(z[0]+1j*z[1],k)[j,l]
        return np.array([r.real,r.imag])
    sol=root(residual,[x0,0],tol=1e-12)
    assert np.linalg.norm(residual(sol.x))<1e-10
    lam=complex(*sol.x)**2
    assert sign*lam.imag>1e-3
    print(label,"test zero in lambda",f"{lam:.9f}")
# Abel identity from the known deficiency of a finite step profile.
def deficit(y):
    return y-np.mean(np.sqrt(np.maximum(y*y-detunings**2,0.)))
r=6.
actual=quad(lambda t:r*np.sin(t)*deficit(r*np.sin(t)),0,np.pi/2,
            points=np.arcsin(vlist/r),epsabs=1e-11,epsrel=1e-11)[0]
expected=np.pi/4*np.mean(np.minimum(r,abs(detunings))**2)
assert abs(actual-expected)<1e-9
print("Abel identity",f"{actual:.12f}",f"{expected:.12f}")
# The explicit proxy M(u)=min(1,2 log(e+u)/(pi u)) has the predicted tail.
def deficit_proxy(y):
    return quad(lambda t:min(y*np.sin(t),2/np.pi*np.log(np.e+y*np.sin(t))),
                0,np.pi/2,epsabs=1e-10)[0]
for y in (1.e3,1.e5,1.e7,1.e9):
    d=deficit_proxy(y)
    print("y",y,"E/log(y)",f"{d/np.log(y):.9f}","E-log(y)",f"{d-np.log(y):.9f}")
assert abs(d-np.log(y)+np.log(2.))<1e-5
# Central slope, with finite cutoffs, for orientation.
def positive_integrand(u):
    w=np.sin(u)/u
    return u*(np.arctanh(w)-w)
def negative_integrand(u):
    return u*np.arctanh(u/np.sinh(u))
B=quad(negative_integrand,0,60,epsabs=1e-9)[0]
for n in (64,256,1024):
    A=sum(quad(positive_integrand,j*np.pi,(j+1)*np.pi,epsabs=1e-10)[0]
          for j in range(n))
    K=4/np.pi*(1+A+B)
    print("central slope at cutoff",n,"pi",f"{K:.10f}")
assert 8.397<K<8.399
print("PASS (diagnostics only)")
