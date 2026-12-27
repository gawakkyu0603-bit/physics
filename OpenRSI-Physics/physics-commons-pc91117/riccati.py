"""Explore the linearized optimal-control inequalities on a finite interval."""
from explore import branch
import numpy as np
from scipy.integrate import solve_ivp

def jac(k,sol):
    def vals(s):
        x,th,d,u,du,Q=sol.sol(s)
        r=np.exp(x)
        v=np.sin(th)
        F=d/np.cos(th)
        A=r*du
        q=(1-u*u)**2*r*r/2
        p=d*np.cos(th)
        return r,v,F,p,Q,q,A*A,k*d*d
    def ode(s,y):
        r,v,F,p,Q,q,X,V=vals(s)
        a,b,c=y;w=v*a+q+b
        return -np.array([2*q-b*b/V-w*w/X,p*a-b*c/V-w*(v*b+c)/X,q*p+2*p*b-c*c/V-(v*b+c)**2/X])/r
    s=np.geomspace(.00002,12,1200)
    mat=solve_ivp(ode,(13,s[0]),[0.,0.,0.],rtol=1e-10,atol=1e-20,dense_output=True)
    r,v,F,p,Q,q,X,V=vals(s)
    a,b,c=mat.sol(s)
    D0=p*Q;D=X*p*a/(v*a+q)
    print("k",k,"mins",np.min(b/p),"C/pQ",np.max(c/D0),"C/D",np.max(c/D),flush=True)
    if k in (.05,.2,.28):
        ix=np.searchsorted(v,[0,.01,.05,.1,.15,.2,.25,.3,.4,.45,.5,.6,.7,.8,.9,.95])
        print('v F a/Q b/pQ C/pQ C/D (c-D)/b')
        print(np.round(np.stack([v,F,a/Q,b/(p*Q),c/D0,c/D,(c-D0)/b])[:,ix[ix<len(s)]].T,5))
if __name__=='__main__':
    for kk in [[.2,.23,.25,.27,.28,.29],[.2,.17,.14,.12,.10,.09,.08,.07,.06,.05,.04,.03]]:
        sol=None
        for k in kk:
            sol=branch(k,guess=sol)
            jac(k,sol)
