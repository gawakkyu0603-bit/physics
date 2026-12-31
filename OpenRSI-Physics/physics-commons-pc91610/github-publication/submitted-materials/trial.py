"""Numerical shifted-sine trials for PC-91610. No rigorous output bounds."""
from math import pi, sin, sinh, asinh, hypot, log1p, sqrt
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar

def w(x):
    return ((1-x)*sinh((x+1)/4)/
            (8*hypot(1,sinh((x+3)/4))*hypot(1,sinh((x+2)/2))))

def cost(a,d,N=80):
    def exterior(v):
        t = sqrt(v*v+d)
        U = 1/(1+(sinh(t)/t)**2/a)
        X = max(0.,a*v*v-1)
        if X == 0:
            return 0.
        A,B = sqrt(X),sqrt(X*(1-U))
        C,D = hypot(1,A),hypot(1,B)
        dA,dC = X*U/(A+B),X*U/(C+D)
        return 4*v*(log1p((dA+dC)/(B+D))+dA*C+B*dC)
    def square(Y):
        if Y==d:
            return 1.
        t = sqrt(abs(Y-d))
        return ((sin(t) if Y>d else sinh(t))/t)**2
    def excess(Y):
        return Y*square(Y)-1.
    def interior(Y):
        t = sqrt(max(0.,excess(Y)/(1+square(Y)/a)))
        # Psi(2*sqrt(1+t^2)) with the small-t series.
        if t<.001:
            return t**3*(4/3+t*t*(-2/5+t*t*3/14))
        return 2*(t*hypot(1,t)-asinh(t))
    value = quad(exterior,1/sqrt(a),25.,epsabs=1e-11)[0]
    if d>0:
        for j in range(N):
            l,r = (j*pi)**2+d,((j+1)*pi)**2+d
            if j==0:
                l = 0.
            center = ((j+.5)*pi)**2+d
            y1 = brentq(excess,l,center)
            y2 = brentq(excess,center,r)
            value += quad(interior,y1,y2,epsabs=1e-12)[0]
    return value

if __name__=="__main__":
    from math import log,exp
    c=4*exp(.5*quad(lambda x:log(w(x)),-1.,1.)[0])
    pair=[1/(32*c*hypot(1,sinh(.5))**2),
          sinh(.5)/(16*c*hypot(1,sinh(1))*hypot(1,sinh(1.5)))]
    total = 0.
    for a in pair:
        best = minimize_scalar(lambda d:cost(a,d,25),bounds=(0.,20.),method="bounded")
        d = round(best.x,2)
        print(f"a={a:.9f} d={d:.2f} E_sine={cost(a,0):.8f}")
        for n in (80,160,320):
            value = cost(a,d,n)
            print(f"  N={n:3d} E_trial={value:.9f}")
        total += c*value/4
    print(f"Combined trial cost {total:.9f}")
