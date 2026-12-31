"""Numerical cross-checks for PC-91610. None is used as a proof."""
import math
import sys
import numpy as np
import scipy
from scipy.integrate import quad
from scipy.optimize import brentq

def integrate(fun, l, r):
    return quad(fun, l, r, epsabs=3e-14, epsrel=2e-13, limit=200)[0]

def w(x):
    return ((1-x)*np.sinh((x+1)/4) /
            (8*np.cosh((x+3)/4)*np.cosh((x+2)/2)))

def edge_constants():
    c = 4*math.exp(integrate(lambda x: math.log(w(x)), -1, 1)/2)
    slopes = [1/(16*math.cosh(.5)**2),
              math.sinh(.5)/(8*math.cosh(1)*math.cosh(1.5))]
    return c, [s/(2*c) for s in slopes]

def sine_cost(a):
    # f(z)=sin(z), P(-v^2)^2=sinh(v)^2/(a v^2).
    # H(X) = E[log(1 + X/sigma)] under the sigma law.
    def density(v):
        X = max(0.,a*v*v-1)
        U = 1/(1+math.sinh(v)**2/(a*v*v))
        if X == 0:
            return 0.
        # Evaluate H(X)-H(X*(1-U))+2*X*U without tail cancellation.
        A,B = math.sqrt(X),math.sqrt(X*(1-U))
        C,D = math.hypot(1,A),math.hypot(1,B)
        dA,dC = X*U/(A+B),X*U/(C+D)
        return 4*v*(math.log1p((dA+dC)/(B+D))+dA*C+B*dC)
    return integrate(density,1/math.sqrt(a),19.)

# Integration in theta on [0, pi]. Log singularities at the zeros of
# the reflection polynomial are integrated by an analytic primitive.
gx, gw = np.polynomial.legendre.leggauss(30)

def active(n, lam):
    l = brentq(lambda x: w(x)-lam,-1,0,xtol=1e-15)
    r = brentq(lambda x: w(x)-lam,0,1,xtol=1e-15)
    m, h = (l+r)/2, (r-l)/2
    th = np.pi*(np.arange(n+1)[:,None]+(gx+1)/2)/(n+1)
    weights = np.pi*gw/(2*(n+1))*np.sin(th)*h
    return m,h,th.ravel(),weights.ravel()

def continuum(n, lam):
    m,h,th,weights = active(n,lam)
    W = w(m+h*np.cos(th))
    t = np.arccosh(np.sqrt(np.maximum(W/lam,1.)))
    B = np.dot(weights,lam/(1+np.tanh(t)))
    B += integrate(w,-1,m-h)+integrate(w,m+h,1)
    return np.dot(weights,t),B

def chain(n, lam):
    m,h,th,weights = active(n,lam)
    # ZC section 5. The common analytic factor is computed by the
    # exponential of the one-sided cosine series of log k.
    nodes = 128
    t = np.pi*(np.arange(nodes)+.5)/nodes
    v = np.log(np.sin(t)/np.sqrt(w(m+h*np.cos(t))-lam))
    k = np.arange(min(20,n)+1)
    coeff = 2*np.mean(v*np.cos(k[:,None]*t),axis=1)
    coeff[0] *= .5
    q = [np.exp(coeff[0])]
    for j in k[1:]:
        q.append(sum(i*coeff[i]*q[j-i] for i in range(1,j+1))/j)
    q = np.array(q)
    def factor(theta):
        return np.polynomial.polynomial.polyval(np.exp(1j*theta),q)
    def phase(theta):
        return (n+1)*theta-np.angle(factor(theta))
    p = (np.sqrt(lam)*np.imag(np.exp(1j*(n+1)*th)*
                              np.conj(factor(th)))/np.sin(th))
    W = w(m+h*np.cos(th))
    loss = np.dot(weights,W*p*p/(1+p*p))
    roots = np.cos([brentq(lambda u: phase(u)-j*np.pi,0,np.pi,xtol=1e-15)
                    for j in range(1,n+1)])
    logint = (2*math.log(math.sqrt(lam)*q[0])+2*n*math.log(2)+
              math.fsum((1-r)*math.log1p(-r)+(1+r)*math.log1p(r)-2
                        for r in roots))
    budget = .5*np.dot(weights,np.log1p(p*p))-h*logint
    for s in [-1,1]:
        def ext(v):
            t = v/n
            st = np.sinh(t)
            p = math.sqrt(lam)*np.dot(q*s**k,np.sinh((n+1-k)*t))/st
            return h*st/n, p*p, w(m+s*h*np.cosh(t))
        def integrand(v):
            jac,p2,W = ext(v)
            return jac*(W*p2 if W>0 else -W)/(1+p2)
        def contact(v):
            jac,p2,_ = ext(v)
            return .5*jac*np.log1p(1/p2)
        transition = n*math.acosh((1-s*m)/h)
        loss += integrate(integrand,0.,transition)+integrate(integrand,transition,30.)
        budget += integrate(contact,0.,30.)
    return budget,loss

def solve_budget(evaluate,n,c):
    beta = 2*math.log(n)
    lam = brentq(lambda lam:evaluate(n,lam)[0]-beta, .6*c/n**2, 1.5*c/n**2,
                 xtol=1e-20,rtol=2e-15)
    b,L = evaluate(n,lam)
    return lam,b-beta,L

def check_moves():
    # A separate test of the contact identity with complex moves.
    projected = [-.75,-.2,.4,.67]
    heights = [.05,0.,.1,.04]
    poles = [x+1j*y for x,y in zip(projected,heights)]
    q = np.poly(poles+list(np.conj(poles))).real
    q[-1] += 1
    roots = np.roots(q)
    b = math.pi*sum(-z.imag for z in roots if z.imag<0)
    def f(x):
        p2 = math.prod((x-t)**2 for t in projected)
        Q = math.prod((x-t)**2+y*y for t,y in zip(projected,heights))
        return .5*(math.log1p(1/p2)+math.log1p((Q-p2)/(1+p2)))
    points = [-math.inf]+projected+[math.inf]
    value = sum(quad(f,l,r,epsabs=2e-11,epsrel=2e-11)[0]
                for l,r in zip(points,points[1:]))
    if abs(value-b)>1e-8:
        raise ArithmeticError("contact mismatch")
    print(f"Moved-root budget from poles {b:.11f}, integral {value:.11f}")

if __name__=="__main__":
    print("Python",sys.version.split()[0],"NumPy",np.__version__,"SciPy",scipy.__version__)
    check_moves()
    c, aa = edge_constants()
    costs = [sine_cost(a) for a in aa]
    upper = c/4*sum(costs)
    print(f"c = {c:.12g}")
    for a,cost in zip(aa,costs):
        print(f"a = {a:.12g}  E(sine) = {cost:.12g}")
    print(f"Sine trial upper bound (numerical) {upper:.12g}")
    print("   n    n^2 lambda_ref   n^2 lambda_design     delta b      n^4 excess")
    for n in (32,64,128,256):
        lr,dr,B = solve_budget(continuum,n,c)
        ld,dd,L = solve_budget(chain,n,c)
        scaled = n**4*(L-B)
        print(f"{n:4d}    {n*n*lr:13.10f}     {n*n*ld:13.10f}    {dd: .2e}    {scaled:.10f}")
        if max(abs(dd),abs(dr))>1e-9:
            raise ArithmeticError("unmatched contact widths")
    if abs(scaled/upper-1)>.06:
        raise ArithmeticError("finite trial not close to predicted cost")
    print("Checks passed. The trial is not asserted to minimize the edge energy.")
