"""Outward ball arithmetic certificate of an upper bound 1/10 for PC-91610.
Requires python-flint. There are no floating-point inputs.
"""
import flint
from flint import arb, ctx

ctx.prec = 100
pi = arb.pi()

def verify(test, label):
    if not test:
        raise ArithmeticError(label)

def constants():
    n = 4096
    lo,hi = arb(0),arb(0)
    def sh(x):
        return (x.sinh()/x).log() if x>0 else arb(0)
    def ch(x):
        return x.cosh().log()
    for j in range(n):
        l,r = arb(j)/n,arb(j+1)/n
        lo += sh(l/2)-ch((1+r)/2)-ch(arb(1)/2+r)
        hi += sh(r/2)-ch((1+l)/2)-ch(arb(1)/2+l)
    cmin = (lo/n-2).exp()/2
    cmax = (hi/n-2).exp()/2
    print("c bounds", cmin, cmax)
    am = 1/(32*cmin*(arb(1)/2).cosh()**2)
    ap = (arb(1)/2).sinh()/(16*cmin*arb(1).cosh()*(arb(3)/2).cosh())
    print("a upper bounds",am,ap)
    verify(100000*cmax < 3355,"c")
    verify(1000*am < 734 and 1000*ap < 268,"slopes")

def interior(a,d):
    n,N = 1024,16
    def psi(Y,r):
        t2 = ((Y*r-1)/(1+r/a)).upper()
        if t2 <= 0:
            return arb(0)
        t = t2.sqrt()
        return 2*(t*(1+t2).sqrt()-t.asinh())
    value = arb(0)
    for j in range(n):
        t = (d*(n-j)/n).sqrt()
        value += (d/n)*psi(d*(j+1)/n,(t.sinh()/t)**2)
    for k in range(N):
        for j in range(n):
            l,r = pi*(k*n+j)/n, pi*(k*n+j+1)/n
            if k==0:
                ratio = (l.sin()/l)**2 if j>0 else arb(1)
            else:
                top = r if 2*j<n else l
                ratio = (top.sin()/l)**2
            value += (r*r-l*l)*psi(d+r*r,ratio)
    return value + 8*d*d/(3*pi*pi*(N-1)**2)

def exterior(A,d):
    a,n = arb(A)/1000,1024
    value = arb(0)
    for j in range(12*n):
        Xn = A*(j+1)**2-1000*n*n
        if Xn<=0:
            continue
        X = arb(Xn)/(1000*n*n)
        v = arb(j)/n
        t = (v*v+d).sqrt()
        T = a/(a+(t.sinh()/t)**2)
        def H(x):
            return 2*((x*(1+x)).sqrt()+x.sqrt().asinh()-x)
        value += 2*arb(j+1)/(n*n)*(H(X)-H(X*(1-T))+2*X*T)
    return value + 54*12**5*arb(-24).exp()/(2-arb(5)/12)

if __name__=="__main__":
    print("python-flint",flint.__version__,"precision",ctx.prec)
    constants()
    total = arb(0)
    for A,D in [(734,174),(268,48)]:
        d = arb(D)/100
        pin = interior(arb(A)/1000,d)
        pout = exterior(A,d)
        print("d =",D,"/ 100, upper sums",pin,pout)
        total += pin+pout
    total *= arb(3355)/400000
    print("Combined upper sum",total)
    verify(10*total<1,"upper bound")
    print("Certified trial cost below 1/10.")
