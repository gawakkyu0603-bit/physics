import numpy as np
from scipy.optimize import brentq

def screen(n=1600,modes=36):
    k=2*np.pi
    t=(np.arange(n)+.5)/n
    nu=np.array([j*np.pi if j%2==0 else brentq(lambda x:x+2*np.arctan(2/x)-j*np.pi,(j-1)*np.pi,j*np.pi) for j in range(3,3+modes)])[:,None]
    p=(-1.)**np.arange(3,3+modes)[:,None]
    B=nu**2/(2*(nu**2-k**2)**2)
    R=np.cos(nu*t)+(p-1)/nu*np.sin(nu*t)
    for l in np.unique(np.round(np.r_[np.geomspace(.005,.05,8),np.linspace(.055,.26,42),np.geomspace(.265,1.3,15)],5)):
        u=np.exp(-t/l)
        h=np.exp(-1/l)
        L=(u-h*u[::-1])/(1-h*h)
        C=L+L[::-1]
        F=(C-np.cos(k*t))/n
        G=np.sqrt(2*B)*(R-L-p*L[::-1])/(1+(l*nu)**2)/n
        def update(d):
            x=d@G/F
            order=np.argsort(x)
            delta=np.abs(F[order])
            z=np.cumsum(delta)-np.sum(F[F>0])
            j=np.argmax(z>=0)
            m=np.where(F>0,1.,0.)
            m[order[:j]]=1-m[order[:j]]
            i=order[j]
            m[i]=z[j]/delta[j] if F[i]>0 else 1-z[j]/delta[j]
            return G@m,m
        best=(0,None)
        for a in np.linspace(0,2*np.pi,10,endpoint=False):
            x=np.eye(modes)[0]*np.cos(a)+np.eye(modes)[1]*np.sin(a)
            for _ in range(50):
                y,m=update(x)
                if np.linalg.norm(y-x)<1e-7*np.linalg.norm(x): break
                x=y
            J=y@y
            if J>best[0]:
                edges=np.r_[0.,np.flatnonzero((m[1:]>.5)!=(m[:-1]>.5))/n,1.]
                if m[0]<.5: edges=1-edges[::-1]
                best=(J,edges)
        print('%7.5f %12.7g'%(l,best[0]**-.5),np.round(best[1],4))
if __name__=='__main__':
    screen()
