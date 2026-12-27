"""Numerical exploration only. Units as in PC-91117.

The boundary data and arclength equations follow Zhang and Cui,
https://github.com/DelicateNorman/membrane-sleeve/tree/688e33cfb566bdd72997f938273eac84ad0c3d87
The response columns are finite differences on a truncated interval.
Neither this program nor riccati.py is part of the proof.
"""
import numpy as np
from scipy.integrate import solve_bvp


def branch(k, radius=None, guess=None, end=14):
    def ode(s,y):
        x,theta,d,u,p,q=y
        r=np.exp(x); v=np.sin(theta); c=np.cos(theta)
        return np.stack((v/r,d/r,c*(q/k-v)/r,p,u**3-u-p*v/r,-r*(1-u**2)**2/2))
    def boundary(start,finish):
        return np.array([start[1],start[3],start[2] if radius is None else start[0]-np.log(radius),
                         finish[2]-np.cos(finish[1]), finish[3]-1, finish[5]])
    s=np.r_[0,np.geomspace(1e-5,end,300)]
    if guess is None:
        a=0.85
        u=np.tanh(s/np.sqrt(2))
        r=np.hypot(a,s)
        y=np.stack((np.log(r),np.arctan(s/a),a/r,u,(1-u**2)/np.sqrt(2),a*(1-u)**2/2))
    else:
        y=guess.sol(s)
    out=solve_bvp(ode,boundary,s,y,tol=1e-8,max_nodes=40000)
    if not out.success: raise ValueError(out.message)
    return out


def scan(k,sol):
    a=np.exp(sol.y[0,0]);eps=1e-5
    above=branch(k,a*np.exp(eps),sol);below=branch(k,a*np.exp(-eps),sol)
    s=np.r_[0,np.geomspace(1e-6,10,400)]
    x,theta,d,u,p,q=sol.sol(s)
    dx,dt,dd,du,dp,dq=(above.sol(s)-below.sol(s))/(2*eps)
    r=np.exp(x);v=np.sin(theta);c=np.cos(theta)
    H=-dp/p+du/p*((u**3-u)/p-v/r)
    R=dx-v*du/(p*r)
    J=-(dt-d*du/(p*r))/c
    Z=R-H
    G=-(dd-c*(q/k-v)*du/(p*r))/c+v*d*J/c
    f=v*Z+c*c*J
    print("%.4f %9.5f %8.5f %8.5f"%(k,a,-dd[0],(R*r)[-1]),np.round([z.min() for z in (H,R,J,Z,G,f)],7),flush=True)


if __name__=='__main__':
    for kk in [[.2,.23,.25,.27,.28,.29,.294,.295],[.2,.17,.14,.12,.10,.09,.08,.07,.06,.05,.04,.03]]:
        sol=None
        for k in kk:
            sol=branch(k,guess=sol)
            scan(k,sol)
