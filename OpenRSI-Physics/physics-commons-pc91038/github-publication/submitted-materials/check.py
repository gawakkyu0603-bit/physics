"""Auxiliary exact checks on the decomposition and threshold inequalities."""
from fractions import Fraction as Q
from itertools import product

def data(w, a, b):
    n = len(w)
    p = [b if j else a for j in w]
    c = [(1+y*y)/(1-y*y) for y in p]
    F = []; B = []; K = 0
    for i in range(n):
        z = 1; f = 0; weight = 0; marked = 0
        for k in range(n):
            f += z
            marked += z*weight
            z *= p[(i+k)%n]
            weight += c[(i+k)%n]
        F.append(f/(1-z))
        K += marked/(1-z)+weight*f*z/(1-z)**2
        z = 1; g = 0
        for k in range(n):
            g += z
            z *= p[(i-k-1)%n]
        B.append(g/(1-z))
    U = [f+g-1 for f,g in zip(F,B)]
    G = sum(U)
    tau = sum((c[i]+c[i-1])*x*x for i,x in enumerate(U))/(2*G)
    assert sum(F) == sum(B)
    ff = sum(x*x for x in F)
    bb = sum(x*x for x in B)
    S = (1+a*a)/(1-a*a)+(1+b*b)/(1-b*b)
    D = 4/((1-a*a)*(1-b*b))-1
    assert G*(tau+D)==S*(ff+bb)+2*K
    return tau, sum(F), K, ff, bb

def check(a,b):
    ca, cb = [(1+y*y)/(1-y*y) for y in (a,b)]
    S = ca+cb
    D = 4/((1-a*a)*(1-b*b))-1
    K0 = 2*ca+2*b*(cb-ca)/(b-a)
    assert (D-K0)/S==1/S-2*a*b/(1-a*a*b*b)
    A=1/(1-a)
    t0=(1+a)/(1-a*b)
    U0=(1+b)/(1-a*b)
    alpha=1+(a+1/(1+a))*U0
    for y,x in [(a,U0),(b,t0)]:
        assert alpha-x>=1+y*y*(alpha-(1+y*x))
    assert alpha-A<=(1+b)*A
    lam=2*((1+a/b)*A-a/b/(1-b*b))
    rhs=(cb*(2/(1-b)-1)+D-K0)/S
    checks=0
    for n in range(3,10):
        std={}
        for k in range(n+1):
            w=tuple((i+1)*k//n-i*k//n for i in range(n))
            std[k]=(w,data(w,a,b))
        for w in product((0,1),repeat=n):
            k=sum(w)
            u,(t0,v0,h0,f0,g0)=std[k]
            t,v,h,f,g=data(w,a,b)
            assert h-h0>=K0*(v-v0)
            assert v>=v0
            assert min(f-f0,g-g0)>=lam*(v-v0)
            if 2*k<=n:
                assert min(f-f0,g-g0)>=2/(1-a*a)*(v-v0)
            if 2*k<=n or lam>rhs:
                assert t>=t0 and (t==t0)==any(w==u[i:]+u[:i] for i in range(n))
                checks+=1
    print(a,b,checks)
for a,b in [(Q(1,5),Q(9,20)),(Q(1,3),Q(99,100)),(Q(9,10),Q(97,100)),(Q(3,4),Q(4,5))]:
    check(a,b)
