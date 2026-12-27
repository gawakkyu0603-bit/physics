"""Numerical illustrations for PC-90991, (5), (8), (18). Apache-2.0.
Place beside the original check.py and run python diagnostics.py.
"""
import numpy as np
from scipy.special import roots_legendre, expit
from check import radial

def experiment(n, M=8):
    j = np.arange(n)
    g = np.sqrt(M/n)*np.cumprod(np.r_[1.,(1-M/n)*(1-0.5/j[1:])])
    t = j/n
    chi = np.where(t < .5,1.,0.)
    inner = (.25<t)&(t<.75)
    chi[inner] = expit(1/(t[inner]-.25)-1/(.75-t[inner]))
    center = -g*(-1.)**j*chi
    center[:2]=0
    edge = np.convolve(g,np.maximum(j-1,0))[:n]*(1-t)*chi
    theta = 2*np.pi*np.arange(4*n)/(4*n)
    def sample(s):
        r, b = np.sqrt(s), np.sqrt(1-s)
        w = min(1.,np.sqrt(b/(n*r)),n*(1-s))
        u = np.arccos(r*np.cos(theta))
        dv = 2*(1-s)*(np.cos((n-2*j[:,None])*u) * (center+edge)[:,None]).sum(axis=0)
        return w,np.mean((2*np.cos(n*u)+dv)**2)-2,np.mean(abs(dv)+dv**2)
    c0,c1 = [],[]
    for y in (.5,1.,2.,4.):
        for s in ((y/n)**2,1-(y/n)**2):
            w,a,b=sample(s)
            c0.append(a/w)
            c1.append(b/w)
    nodes,weights=roots_legendre(n)
    s=(1+nodes)/2
    mass=weights*.25/(np.sqrt(n)*(1-s))
    assert sum(mass)<1
    T=np.dot(mass,1-s)
    H=np.dot(mass,np.minimum(1,np.minimum(np.sqrt(np.sqrt((1-s)/s)/n),n*(1-s))))
    phi=np.pi*(np.arange(2*n+8)+.5)/(2*n+8)
    r2=np.cos(phi/2)**2
    shift=-.4*np.sin(phi)**2*np.cos((n-1)*phi)*np.pi/len(phi)
    def entry(m):
        q=radial(n,m,r2)
        return n*abs(np.dot(q*q,shift/(1-r2)))
    print(n,*[f'{x:.7g}' for x in (max(c0),max(c1),np.sqrt(n)*T,n*H,
          *(entry(2*round(k*np.sqrt(n)/2)) for k in (0,2,4)))])
if __name__=='__main__':
    print('n  max_excess/W  max_D/W  sqrt(n)T  nH  n|delta_00|/tau at m near 0,2,4 times sqrt(n)')
    for n in (64,128,256):experiment(n)
