"""Independent two-sided bound for the functional in PC-91009.
CPython, python-flint 0.9.0. No exploratory run or source data needed.
All bounds use ball arithmetic. Any float computations only pick an integer trial vector.
"""
import math,sys
from flint import arb as A,ctx
ctx.prec=128

def schur(U,V,E,w,rigorous=True):
    T=0
    G=0
    rows=[]
    for u,v,e,r in zip(U,V,E,w):
        d=e+T*v*v
        p=1-r*d
        H=u+T*v
        if rigorous:
            assert p>0
            G-=p.log()
        else:
            G-=math.log(p)
        rows.append((r,v,d,p,H))
        T+=r*H*H/p
    D=0
    g=[]
    for r,v,d,p,H in reversed(rows):
        g.append(d/p+D*(H/p)**2)
        D=r*v*v/p+D*(1+r*v*H/p)**2
    return G,list(reversed(g))

def guess(N):
    # Midpoint lattice used ONLY to select integer candidates
    V=[(1+.36*math.tan((i+.5)*math.pi/(2*N))**2)**(-.75) for i in range(N)]
    U=[1/v for v in V]
    E=[1]*N
    w=[.5/N]*N
    for step in range(8):
        G,g=schur(U,V,E,w,False)
        eta=math.log(2)-G+sum(v*z for v,z in zip(w,g))
        w=[eta/(N*r) for r in g]
    return [round(N*x*1000000) for x in w]

def certificate(N):
    W=guess(N)
    assert len(W)==N and min(W)>0 and sum(W)<1000000*N
    w=[A(r)/(1000000*N) for r in W]
    # U_i=exp(1.5(s_i-d)) on the left endpoints of each bin
    U=[(1+(A(3)/5*(A(i)/(2*N)).tan_pi())**2)**(A(3)/4) for i in range(N)]
    assert all(U[i]>U[i-1] for i in range(1,N))
    V=[1/u for u in U]
    E=[U[i]*V[i+1] for i in range(N-1)]+[A(0)]
    Glo,glo=schur(U,V[1:]+[A(0)],E,w)
    Ghi,ghi=schur(U[1:]+[A(0)],V,[A(1)]*N,w)
    # The term j=1 always has kernel one.
    Glo+=sum((1-e)*r for e,r in zip(E,w))
    glo=[1+c-e for c,e in zip(glo,E)]
    assert all(z>0 for z in glo)
    c0=A(2).log()
    # Scale toward the feasible side. Upper endpoint enclosure suffices.
    S=(c0/Ghi).lower()
    assert 0<S<1
    trial=(sum((r*N).log() for r in w)/N).exp()*S/2
    tangent=(c0-Glo+sum(r*x for r,x in zip(w,ghi)))*(-sum(y.log() for y in glo)/N).exp()/2
    print("N",N)
    print("G lower and upper",Glo,Ghi)
    print("Lower bound",trial)
    print("Upper bound",tangent)
    print("Bracket width",tangent-trial)
    return trial,tangent
if __name__=='__main__':
    assert __debug__
    n=int(sys.argv[1]) if len(sys.argv)>1 else 16384
    trial,tangent=certificate(n)
    if n==16384:
        assert trial>A(2985891)/10**7 and tangent<A(2986529)/10**7
        print("PASS 0.2985891 < C < 0.2986529")
