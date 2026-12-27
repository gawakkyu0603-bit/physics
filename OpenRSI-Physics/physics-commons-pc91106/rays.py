"""Exploratory quadrature for relaxed antipodal pairs of rays."""
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import minimize
t,wt=roots_legendre(180)
t=(t+1)*5
wt=wt*5
t=np.tile(t,2)
wt=np.tile(wt,2)/2
s=np.sqrt(t)
s[:len(t)//2]*=-1
G=np.stack((t,1j*t,s,1j*s))
def opt(f,xx):
    Y=t*t+f
    def cost(x):
        p=Y+x@G
        w=wt/(1+abs(p/2)**2)
        return -w.sum(),.5*(G@(p.conj()*w*w/wt)).real
    cand=[]
    for x in xx:
        r=minimize(cost,x,jac=True,method='BFGS',options={'gtol':1.e-8})
        cand.append((-r.fun,*r.x))
    return np.asarray(max(cand))
if __name__=='__main__':
    for f in (0,.1,.25,.5,1,1.5,2,3,4,6,10):
        vals=[]
        for th in np.linspace(0,np.pi,9):
            v=opt(f*np.exp(1j*th),[[-a,0,b,0] for a,b in [(2.45,0),(3.2,.3),(5,2),(1,2),(-1,4),(8,8)]])
            vals.append(v)
        vals=np.array(vals)
        print(f,'mean',np.trapezoid(vals[:,0])/8,'maxB',abs(vals[:,3:]).max(),'0,90,180',vals[[0,4,8]].round(4).tolist(),flush=True)
