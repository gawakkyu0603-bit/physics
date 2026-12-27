"""Produce dyadic trial data. The rigorous verifier works independently."""
import json
import sys
from finite import np, optimize, radial


def warm_start(n):
    with open("trials.json",encoding="ascii") as f:
        data=json.load(f)
    prior=next(r for r in data if r["n"]==800-n%2)
    n0=prior["n"]
    s=np.array(prior["s"][::-1],dtype=float)/prior["scale"]
    u0=np.arccos(2*s-1)
    w0=np.array(prior["w"][::-1],dtype=float)/prior["scale"]
    j=np.arange(1,n//2+n%2)
    k=np.arange(1,n0//2+n0%2)
    v=np.interp(j/n,k/n0,n0*u0[k]-2*np.pi*k)
    u=(2*np.pi*j+v)/n
    w=np.interp(j/n,k/n0,w0[k]*np.tan(u0[k]/2))/np.tan(u/2)*(n0/n)**1.5
    if not n%2:
        u=np.r_[u,np.pi]
        w=np.r_[w,w0[-1]*(n0/n)**2]
    return np.r_[0.,u],np.r_[1-w.sum(),w]


def design(n):
    start=warm_start(n) if n>800 else None
    u,w=optimize(n,start=start,steps=22,verbose=False)
    # One more Newton step near stationarity, without noisy value comparisons.
    value,G,H=radial(n,u,w)
    if max(abs(G))<1e-4:
        delta=np.linalg.solve(H,-G)
        k=n//2
        w[1:]+=delta[:k]
        w[0]=1.-w[1:].sum()
        u[1:k+n%2]+=delta[k:]
    scale=2**80
    s=[round(scale*np.cos(t/2)**2) if t>=np.pi/2 else
       scale-round(scale*np.sin(t/2)**2) for t in u[::-1]]
    weight=[round(scale*v) for v in w[:0:-1]]
    weight.append(scale-sum(weight))
    print(n, "trial gain", n*(value-2), "|g|",max(abs(G)),flush=True)
    return dict(n=n,scale=scale,s=s,w=weight)


if __name__=="__main__":
    data=[]
    for n in map(int,sys.argv[2:]):
        data.append(design(n))
        with open(sys.argv[1],"w",encoding="ascii",newline="\n") as f:
            json.dump(data,f,indent=1)
            f.write("\n")
