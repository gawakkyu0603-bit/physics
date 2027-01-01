"""Exploratory replay only. Use the published exact certificates for proofs."""
import numpy as np

def run(x,q,ret=False):
 p=np.sqrt(1+q*q)
 u=0;v=1; u0=0;v0=1
 for j,d in enumerate(x):
    if j%2==0:
        f=p
        u0,v0=u0*np.cos(d)+v0*np.sin(d),v0*np.cos(d)-u0*np.sin(d)
    else:
        f=q
        u0,v0=u0+v0*d,v0
    c=np.cos(f*d);s=np.sin(f*d)
    u,v=u*c+v*s/f,v*c-u*f*s
 d=np.arctan2(v0,u0)%np.pi
 c=np.cos(p*d);s=np.sin(p*d)
 u,v=u*c+v*s/p,v*c-u*p*s
 y=u*u+(v/q)**2
 if ret:return d, y
 return np.max(y)
q=np.linspace(.00001,1.8,500)
from scipy.signal import find_peaks

rng=np.random.default_rng(4101)
from scipy.optimize import minimize
q=np.linspace(0.0001,1.7,280)
def opt(x):
 init=np.r_[x,run(x,q)]
 fun=lambda b:b[-1]
 cons=lambda b:b[-1]-run(b[:-1],q,True)[1]
 z=minimize(fun,init,bounds=[(.00001,8)]*len(x)+[(.6,5)],constraints={'type':'ineq','fun':cons},method='SLSQP',options={'ftol':1e-10,'maxiter':200})
 xx=z.x[:-1];qq=np.linspace(.00001,2,10001);d,y=run(xx,qq,True);j=find_peaks(y)[0]
 return [float(1/max(y)),xx.tolist()+[float(d)],qq[j],1/y[j],1/y[0]]
x=[1.7308496970480598,1.728326786296793,2.6630522534446364,.9490449108937898,.19463361342777652,1.979370197301378,.013168600669700048]
for y in [.03,.3,.8,1.1,1.3,1.8,2,2.3,2.8,3.3]:
 print(opt(x+[y]),flush=True)
