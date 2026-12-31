"""Optional numerical diagnostics for PC-91595. Requires NumPy and SciPy.

Search in centered unit-norm channels. Each parameter triple is eccentricity,
initial mean anomaly and orientation. A near coincidence of both channels
allows independent positive amplitude normalization for position and velocity.
Such a search is more permissive than the rational-frequency problem.
It is exploratory, with no exclusion claim based on floating point.
"""
import numpy as np
from scipy.optimize import least_squares
from scipy.spatial import cKDTree
def f(pt,q):
    e,phi,theta=pt.T[:, :, None]
    t=phi+2*np.pi*np.arange(q)/q
    L=t-1;U=t+1
    for _ in range(40):
        M=(L+U)/2
        ok=M-e*np.sin(M)<=t
        L=np.where(ok,M,L)
        U=np.where(ok,U,M)
    u=M-theta
    def norm(arr):
        a=arr-arr.mean(1)[:,None]
        return a/np.linalg.norm(a,axis=1)[:,None]
    return norm(np.cos(u)),norm(-np.sin(u)/(1-e*np.cos(M)))
def near(q=4,n=6000,p=-1):
    rng=np.random.default_rng(82062)
    e=1-rng.random(n)**2
    U=np.c_[e,rng.uniform(-np.pi,np.pi,(n,2))]
    X,Y=f(U,q)
    J=(p*np.arange(q))%q
    tree=cKDTree(np.c_[X[:,J],Y[:,J]])
    d,i=tree.query(np.c_[X,Y],k=2)
    H=np.c_[e*np.cos(U[:,2]),-e*np.sin(U[:,2]),np.sin(U[:,1]-U[:,2]),np.cos(U[:,1]-U[:,2])]
    j=0 if p!=1 else 1
    diff=np.linalg.norm(H-H[i[:,j]],axis=1)
    z=np.argsort(d[:,j]/(diff+1e-25))
    return [(float(d[a,j]),float(diff[a]),U[a],U[i[a,j]]) for a in z[:80] if diff[a]>.02]
def orbit(xx,q):
    e,phi,theta=xx
    t=phi+2*np.pi*np.arange(q)/q
    M=t+np.sign(np.sin(t))*.85*e
    for _ in range(18):
        step=(M-e*np.sin(M)-t)/(1-e*np.cos(M))
        M-=step
        if max(abs(step))<1e-14:break
    if max(abs(M-e*np.sin(M)-t))>1e-12:raise ArithmeticError("anomaly")
    u=M-theta
    c=np.cos(u);s=np.sin(u);D=1-e*np.cos(M)
    dM=np.array([np.sin(M)/D,1/D,np.zeros(q)])
    du=dM.copy();du[2]-=1
    dD=e*np.sin(M)*dM;dD[0]-=np.cos(M)
    X,Y=c,-s/D
    dX=-s*du;dY=-c/D*du+s/D**2*dD
    def z(x,dx):
        w=x-x.mean()
        W=np.linalg.norm(w)
        x=w/W
        dw=dx-dx.mean(axis=1)[:,None]
        return x,(dw-(dw@x)[:,None]*x)/W,W
    x,dx,Xs=z(X,dX);y,dy,Ys=z(Y,dY)
    return np.r_[x,y],np.c_[dx,dy].T,Xs/Ys
def fit(x,q,p):
    j=p*np.arange(q)%q
    J=np.r_[j,j+q]
    def fun(v):
        u,a,k=orbit(v[:3],q)
        w,b,l=orbit(v[3:],q)
        return (u-w[J])[:-1],np.c_[a,-b[J]][:-1],l/k
    y=np.asarray(x)
    res=least_squares(lambda v:fun(v)[0],y,jac=lambda v:fun(v)[1],bounds=([0,-np.inf,-np.inf]*2,[1-1e-11,np.inf,np.inf]*2),max_nfev=150,ftol=1e-13,gtol=1e-13,xtol=1e-13)
    ratio=fun(res.x)[2]
    return np.sqrt(res.cost),res.x,ratio

if __name__=="__main__":
    print("q step initial_distance fitted_distance fitted_scale_ratio")
    for q,p in [(4,1),(4,-1),(5,1),(5,-1),(5,2)]:
        results = []
        for d,_,x,y in near(q,6000,p)[:5]:
            err,sol,ratio=fit(np.r_[x,y],q,p)
            orb1,_,_=orbit(sol[:3],q)
            orb2,_,_=orbit(sol[3:],q)
            j=p*np.arange(q)%q
            results.append((np.linalg.norm(orb1-orb2[np.r_[j,j+q]]),d,ratio))
        best,initial,ratio=min(results)
        print(q,p,"%.6g %.6g %.8g"%(initial,best,ratio))

