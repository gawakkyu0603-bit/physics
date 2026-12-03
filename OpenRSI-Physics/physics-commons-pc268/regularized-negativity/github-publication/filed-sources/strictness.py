"""Compute the directional derivative independently by full 16-dimensional spectral calculus."""
from pathlib import Path
import json
import numpy as np
from stress import projector,pt_four,eigen_function

s=np.array([0,1,-1,0])/np.sqrt(2);p=projector(s)
v=np.array([1,0,0,1])/np.sqrt(2);u=np.array([1,0,0,-1])/np.sqrt(2)
vv=np.kron(v,v);uu=np.kron(u,u)
G=np.outer(uu,vv)+np.outer(vv,uu);direction=-pt_four(G)

def divided_difference(x,y):
    if abs(x-y)<1e-12*max(x,y):return 2/(x+y)
    return np.log1p((x-y)/y)/(x-y)

def test(nu,a,b):
    c=1-2*a-b;f=nu+a;d=(b-c)/2
    rho=np.diag([a,b,c,a]);rho[1,2]=rho[2,1]=-f
    assert np.linalg.eigvalsh(rho).min()>-1e-14 and abs(d)>1e-9
    omega=np.kron(rho,rho);r=(.5+nu)/(.5-nu)
    T=np.eye(4)+(r-1)*p;Y=np.kron(T,T)
    w,V=np.linalg.eigh(Y)
    D=np.array([[divided_difference(x,y) for y in w] for x in w])
    Yder=V@(D*(V.T@direction@V))@V.T
    slope=np.trace(omega@Yder);L=d**2*(1/r-2*np.log(r)/(r*r-1))
    assert np.isclose(slope,L,rtol=2e-9,atol=3e-15),(slope,L)
    A=((1+r)/2)**2;K=4+1/(2*(r-1)*A);eps=L/(2*K)
    assert eps<1/(2*np.sqrt(2))
    def objective(X):
        return np.trace(omega@eigen_function(X,np.log))-np.log(max(abs(np.linalg.eigvalsh(pt_four(X)))))
    gain=objective(Y+eps*direction)-objective(Y)
    promised=L*L/(4*K)
    assert gain+4e-13>=promised,(gain,promised)
    return dict(nu=nu,a=a,b=b,c=c,r=r,d=d,predicted_slope=L,independent_16x16_slope=slope,
                epsilon=eps,actual_two_copy_gain_nats=gain,guaranteed_two_copy_gain_nats=promised)

out=[test(*xs) for xs in [(0.125,0.05,0.75),(0.25,0.,0.75),(0.32,0.02,0.7),(0.4,0.,0.73)]]
summary=json.dumps(out,indent=2)+'\n'
if __name__=='__main__':
    Path(__file__).with_name('strictness-results.json').write_text(summary);print(summary)
