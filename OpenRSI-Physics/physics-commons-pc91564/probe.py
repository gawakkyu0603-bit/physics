"""Exploration of the real backward recurrence. This is not a certificate."""
import numpy as np
from math import sinh,cosh,exp

def symbols(n,h):
    x=2*h*n
    if x<1.e-3:
        return 2/3-4*x*x/45+4*x**4/315, 1/3-7*x*x/90+31*x**4/2520
    if x>350:
        return 1/x,2*exp(-x)*(1-1/x)
    sh=sinh(x)
    ch=cosh(x)
    return ch/(x*sh)-1/sh**2, ch/sh**2-1/(x*sh)

def calc(h,rat,e,th,N):
    w=np.exp(-1j*th)
    r=e*e/4
    V=Y=Vp=Yp=0
    for n in range(N,0,-1):
        a,c=symbols(n,h)
        X=1+rat*a-r*V
        Z=rat*c+r*w*Y
        Xp=-r*Vp
        Zp=r*w*(Yp-1j*Y)
        D=X*X-Z.real**2-Z.imag**2
        Dp=2*(X*Xp-(Zp*Z.conjugate()).real)
        V=X/D
        Y=Z/D
        Vp=(Xp-V*Dp)/D
        Yp=(Zp-Y*Dp)/D
    return 1-2*r*(V+(w*Y).real),-2*r*(Vp+(w*(Yp-1j*Y)).real)

if __name__=='__main__':
    ang=np.array([.02,.2,.4,.7,1,1.6,2,2.4,2.8,3.,3.13])
    for h in [1.,.5,.25,.1,.05,.02,.01,.005]:
        ratio=np.logspace(-10,1,48)[None,:,None]
        e=np.array([.8,.92,.97,.99,.999,.99999,.9999999])[:,None,None]
        N=1800
        W,d=calc(h,ratio,e,ang,N)
        f=d/(ratio*np.sin(ang))
        i,j,k=np.unravel_index(np.argmin(f),f.shape)
        print(h,e[i,0,0],ratio[0,j,0],ang[k],f[i,j,k],f[i,j],flush=True)

