"""PC-91050. Self-contained strict-minor enumeration at the critical value."""
from fractions import Fraction as Q
from itertools import combinations
from math import log,exp,sqrt,pi
assert __debug__

def poly(p,q):
    return sum(c*p**(6-i)*q**i for i,c in enumerate((17,-138,831,-3148,831,-138,17)))
D=10**90
lo,hi=0,D
while hi-lo>1:
    h=(lo+hi)//2
    if poly(h,D)>0:lo=h
    else:hi=h
assert poly(lo,D)>0>poly(hi,D)
r=lo/D
z=(1-r)**2/4
lam=(z+sqrt(z*z+3*z))/3
beta=-log(lam)
kap=2*((1-r)*(lam**2+lam)/2+2*r)/(lam**2*(6*lam-2*z))
nu=sqrt(kap/beta**2-.25)
print("Diagnostic lambda, kappa, C:", *(format(x,".10f") for x in (lam,kap,2*(1-exp(-pi/nu))/beta)))
T=2*D
tol=10**55
def update(W,i,p,d):
    return [tuple((-2*p*x if j==i else 2*d*y+(d+p)*x if abs(i-j)==1 else 2*d*y)
                  for x,y in zip(W[i],W[j])) for j in range(3)]
def rows(w,p,d):
    W=[(1,0,0),(0,1,0),(0,0,1)]
    out=[]
    for i in w:
        out.append(W[i])
        W=update(W,i,p,d)
    return out
def det(a,b,c):
    return a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0])
def cof(L,i,j):
    a,b,c,d=L[0],L[i],L[j],L[-1]
    return (det(b,c,d),-det(a,c,d),det(a,b,d),-det(a,b,c))
def reject(w):
    n=len(w)
    L=rows(w,r/2,.5)
    for i,j in combinations(range(1,n-1),2):
        cs=cof(L,i,j)
        if min(cs)<=0<=max(cs):continue
        # Floats propose a sign only. Use the full integers for every rejection.
        signs=cof(rows(w,lo,D),i,j)
        s=1 if signs[0]>0 else -1
        if all(s*v*tol>T**(i+j+n-1-k) for v,k in zip(signs,(0,i,j,n-1))):return True
    return False
pool={()}
for n in range(1,21):
    new=set()
    for v in pool:
        for a in range(3):
            w=v+(a,)
            if w[1:] not in pool:continue
            if n==2 and a==v[0]:continue
            if n==3 and w in ((0,2,0),(2,0,2)):continue
            if n==5 and len(set(w))<3:continue
            if n>=4 and reject(w):continue
            new.add(w)
    pool=new
    if n in (10,15,20):print(n,len(pool))
k=0
while True:
    A={w[1:] for w in pool}
    B={w[:-1] for w in pool}
    new={w for w in pool if w[:-1] in A and w[1:] in B}
    if new==pool:break
    k+=1
    pool=new
print("Deletion rounds and core size:",k,len(pool))
assert pool=={((0,1,2,1)*6)[i:i+n] for i in range(4)}
print("Core verified.")
