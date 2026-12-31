"""Numerical cross-check of the analytic limits in proof.md. Python 3.9+, standard library."""
from math import pi, sin, cos, tanh, sqrt, exp, expm1, atan, fsum

k = 2*pi
b = 9/(8*k**4)

def bisect(fun, a, c):
    fa = fun(a)
    if fa*fun(c) > 0:
        raise ValueError("not bracketed")
    for i in range(70):
        m = (a+c)/2
        if fun(m)*fa > 0:
            a = m
        else:
            c = m
    return (a+c)/2

def frequencies(n):
    for j in range(3,n+3):
        p = (-1)**j
        v = j*pi
        if p < 0:
            v = bisect(lambda x: x+2*atan(2/x)-j*pi, (j-1)*pi, j*pi)
        yield v, p, v*v/(2*(v*v-k*k)**2)

def energy(bands, ell, cuts):
    # Exact elementary integration of the thermal response on each interval.
    # Homogeneous correction integrated using exponentials decaying from each end.
    vals=[]
    edge=[]
    for nu, p, B in bands:
        def primitive(t):
            return (sin(nu*t)+(p-1)*(1-cos(nu*t))/nu)/nu
        def integral(a,c):
            if ell==0:
                return primitive(c)-primitive(a)
            F = -ell*expm1((a-c)/ell)
            L = (exp(-a/ell)+p*exp((c-1)/ell))*F/(1+p*exp(-1/ell))
            return (primitive(c)-primitive(a)-L)/(1+(ell*nu)**2)
        w=fsum(integral(a,c) for a,c in cuts)
        vals.append(2*B*w*w)
        edge.append(2*B*w)
    return fsum(vals), fsum(edge)

def balanced_weight(ell, cuts):
    def primitive(t):
        return ell*(exp((t-1)/ell)-exp(-t/ell))/(1+exp(-1/ell))-sin(k*t)/k
    return fsum(primitive(c)-primitive(a) for a,c in cuts)

def weak(bands):
    x=bisect(lambda x: -x*cos(2*x)/pi+sin(x)*((4*x-2*pi)*cos(x)+pi-x)/2,pi/2,3*pi/4)
    a=x/k
    def mask(c):
        return [(0,.5-a),(c,.5+a)]
    J,h=energy(bands,0,mask(.5))
    print(f"weak limit  a={a:.10f}, J={J:.12g}, A={J**(-.5):.10g}, slope={-2*h:.12g}")
    if not .349999302 < a < .349999303 or h<=0:
        raise ArithmeticError
    for ell in (1e-3,1e-4,1e-5):
        c=bisect(lambda t: balanced_weight(ell,mask(t)),.45,.55)
        V,_=energy(bands,ell,mask(c))
        print(f"ell={ell:g}, rebalanced local mask, slope estimate={(V-J)/ell:.12g}")
    if abs((V-J)/ell+2*h)>.00001:
        raise ArithmeticError

def strong(bands):
    M,L,N = 1/32,1/96-1/(4*k*k),7/1440-1/(6*k*k)
    E = (pi*pi/6-1)/(2*k*k)
    def D(z):
        T=(1-z)**2/(2*(1+3*z))
        H=M*(1+T)**2-2*L*(1+T)+N
        P=(M*(1+T)-L)/H
        return 1-3*z-3*E*(1+z)**2/(2*H)-z*(1+z)*(5+3*z)/(1+3*z)*P
    z=bisect(D,.04,1/6)
    X,Y=[((1+s*sqrt(z))*(1+z)/(1+3*z))**2 for s in (1,-1)]
    a,c=sqrt(2*b*X),sqrt(2*b*Y)
    S1 = 3*(X+Y)/(8*k*k)
    Q1 = S1-E*(X+Y)
    U,V=X**1.5-Y**1.5,X-Y
    S2,Q2=U*M-V*L,U*L-V*N
    S,Q=S1+S2,Q1+Q2
    mu=S+(S-Q)/(k*k*a-1)
    right=(mu-Q1+Q2)/(k*k*(mu-S1+S2))
    coeff=b*b/(2*k**4)*(E*(X+Y)**2+M*U*U-2*L*U*V+N*V*V)
    print(f"strong limit  z={z:.12g}, a={a:.12g}, c={c:.12g}, c/a={c/a:.12g}")
    print(f"S={S:.12g}, Q={Q:.12g}, mu={mu:.12g}, second root={right:.12g}")
    print(f"scaled threshold={coeff**(-.5):.12g}")
    if not (abs(c-right)<1e-13 and mu>S>Q>0 and 326565<coeff**(-.5)<326567):
        raise ArithmeticError
    for ell in (1.,2.,3.):
        def mask(g):
            return [(0,g*a/ell**2),(1-g*c/ell**2,1.)]
        gamma=bisect(lambda g: balanced_weight(ell,mask(g)),.5,1.5)
        V,_=energy(bands,ell,mask(gamma))
        print(f"ell={ell:g}, edge trial, gamma={gamma:.10g}, scaled threshold={V**(-.5)/ell**8:.12g}")
    if abs((V*ell**16/coeff)-1)>.2:
        raise ArithmeticError

if __name__=="__main__":
    bands=list(frequencies(30000))
    weak(bands)
    strong(bands)
