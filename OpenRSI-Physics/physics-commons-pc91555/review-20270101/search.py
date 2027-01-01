"""Exploratory replay only. Use the published exact certificates for proofs."""
import numpy as np
from scipy.optimize import linprog
def build(X):
    X=np.array(X,dtype=float)
    gamma=X**2/(1-X**2)
    def U(c,t):
        y=1-(1-X)*c[:,None]
        return np.sqrt(np.maximum(y,0))-np.sqrt(np.maximum(y-t[:,None]*gamma,0))
    aa=1/gamma
    bb=(1-X)/gamma
    cross=(aa[:,None]-aa)/(bb[:,None]-bb+np.eye(len(X)))
    c1=np.unique(np.r_[np.linspace(1,5,81),1/(1-X),cross[cross>=1]])
    t1=np.unique(np.r_[np.geomspace(.001,2,12),0,1/gamma])
    c,t=map(np.ravel,np.meshgrid(c1,t1))
    cx=np.repeat(c1,len(X))
    tx=np.maximum(0,(aa-bb*c1[:,None]).ravel())
    c=np.r_[c,cx];t=np.r_[t,tx]
    W=U(c,t)
    m=linprog(-np.r_[1,X**5],A_ub=np.c_[np.ones_like(c),W],b_ub=c,bounds=(None,None))
    print(-m.fun,np.round(m.x,5),np.round(X,4))
    print('lower',.04168292742653156*np.sqrt(9.312837812920048/(7.5+.75*m.fun)))
    print('W=',np.round(m.x[1:]*1000).astype(int).tolist())
build(np.r_[np.arange(1,20)/20,.975,.99,.995])
