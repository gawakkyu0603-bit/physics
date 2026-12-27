"""PC-91059. Run python -B check.py with assertions enabled and NumPy 2.x."""
from math import gcd
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations
import numpy as np

assert __debug__
def prod(seq):
    x=1
    for a in seq:x*=a
    return x

@lru_cache(None)
def factors(s):
    ans=[]
    for p in range(2,s+1):
        if s%p:continue
        r=1
        while s%p==0:
            r*=p
            s//=p
        ans.append((p,r))
    return ans

def weights(s):
    return [prod(p-1 if j%p==0 else p for p,r in factors(s)) for j in range(s)]

def axis(s):
    D=32
    m=128
    w=weights(s)
    H=m*s*D
    best=None
    for k in range(D if s==1 else 0,2*D+1):
        z=0
        for t in range(m):
            for j,r in enumerate(w):
                y=(m*D*j+s*t*k)%H
                for g in (y,H-y):
                    h=max(0,g-s*D*t)
                    z+=r*(1 if t==0 else 2)*h*h*(3*(H-g)+2*h)
        if best is None or z<best:best=z
    return Q(best,sum(w)*2*m*H**3)-Q(1,2*D*D)-Q(11,2*m*m)

def loss(r):
    return Q([0,8,27,15,7,8][r] if r<=5 else 4,1000)

def axis_checks():
    for r in range(1,20):
        assert axis(r)>Q(3,10)-loss(r)
    # for r>=20, D(r) <= (4/sqrt(6)) r^(-3/2) < 1/50
    assert 16*50**2<6*20**3
    for q in (18,19):
        assert Q(2**len(factors(q)),q*q)<Q(1,50)
    print("One-axis tests passed")

def modes(K):
    for l in range(2,K+1):
        for m in range(1,l):
            n=l-m
            if gcd(m,n)==1:
                yield m,n,Q(l*l-m*n,60*(l*m*n)**2)

def large_s():
    K=50
    G=[Q(0)]*(K+1)
    A=G.copy()
    for m,n,c in modes(K):
        G[m+n]+=3*c
        A[m+n]=max(A[m+n],c)
    top=0
    for k in range(2,K+2):
        # k=K+1 means no order-one line through the cutoff
        bound=Q(1,10)
        exception=0
        for j in range(2,K+1):
            t=min(Q(3,8) if j<k else Q(1),Q(3*(k*j)**2,128**2))
            if k==K+1:t=Q(3,8)
            bound-=(1-t)*G[j]
            if k==j:bound+=(1-t)*A[j]
            if j<k and 2*j*j<128:
                diff=max(0,t-Q(11,81))
                bound-=diff*G[j]
                exception=max(exception,diff*A[j])
        top=max(top,bound+exception)
    assert top<Q(27,1000)
    print("Nonaxis loss for s >= 128 below 0.027")

def large_drift():
    for i in range(10):
        bound=10**9
        for m,n,c in modes(45):
            l=m+n
            for w in [Q(8*max(10*n-m*(i+1),m*i-10*n,0),10),
                      Q(8*(m*i+n*(10+i)),10),Q(8*(10*m+n*(10+i)),10)]:
                if w:
                    b=min(c,1/(30*m*n*l*w))
                    if w>l:
                        b=min(b,sum(j/(w*w-j*j) for j in (m,n,l))/(375*m*n*l*w))
                    bound-=int((c-b)*10**10)
        assert bound<(9*10**7 if i<3 else 2*10**8)
    print("All 10 drift sectors passed")

@lru_cache(None)
def Dvalue(r):
    return Q(2**len(factors(r)),r*r)

def finite():
    # Sieve in units of 10^-9, rounding each subtracted estimate DOWN.
    scale=10**9
    for s in range(1,128):
        H=[prod(Q(p*p+2,t**4) for p,t in factors(s//gcd(s,i))) for i in range(s)]
        ax=[(scale*min(loss(r),Dvalue(r)/5)).__ceil__() for r in (s//gcd(s,i) for i in range(s))]
        tests=None
        for q in range(1,min(s+1,18)):
            if s%q:continue
            a=q%s
            units=[i for i in range(1,s+1) if gcd(i,s)==1 and (i-1)%(s//q)==0]
            for b in range(s):
                if gcd(q,b)>1 or max(gcd(b,s),gcd(q-b,s))>q:continue
                if any(min(i*b%s,(q-i*b)%s)<b for i in units):continue
                cst=ax[a]+ax[b]+ax[a-b]+scale//10
                if cst+scale*Dvalue(q)/6<14*scale//100:continue
                if tests is None:tests=[(m,n,[scale*c.numerator*(h.denominator-h.numerator)//(c.denominator*h.denominator) for h in H]) for m,n,c in modes(22)]
                for m,n,T in tests:
                    cst-=T[(a*m+b*n)%s]+T[(m*b-(m+n)*a)%s]+T[(m*a-(m+n)*b)%s]
                    if cst<scale//25:break
                else:
                    yield s,a,b

def oriented():
    out=set()
    for s,a,b in finite():
        for k,l,m in permutations((0,a,b)):
            u=min(((l-k)*i%s,(m-k)*i%s)for i in range(1,s+1) if gcd(i,s)==1)
            out.add((s,u))
    return sorted(out)

def test(s,u,x,y,D):
    # x,y evaluate corners
    m=10*D+1
    den=m*s*D
    J=np.zeros_like(x)
    w=weights(s)
    # upper estimate max den^2*3*sum(w)*m *2*3
    assert den**2*18*sum(w)*m<2**62
    assert x.dtype==y.dtype==np.dtype('int64')
    t=np.arange(m,dtype=np.int64)[None,:]
    f=t*s*D
    a=s*x[:,None]*t
    b=s*(x+y)[:,None]*t
    for j,h in enumerate(w):
       A=(a+(j*u[0]%s)*m*D)%den
       B=(b+(j*u[1]%s)*m*D)%den
       F=np.maximum(0,np.minimum(A,B)-f)**2+np.maximum(0,abs(A-B)-f)**2+np.maximum(0,den-np.maximum(A,B)-f)**2
       J+=h*(2*F.sum(1)-F[:,0])
    return 3*J,2*sum(w)*m*den**2
def retain(s,u,x,y,D):
    a,b=u
    ok=(x<=y+1)
    if not a:ok&=(x+1>=D)
    if not b:ok&=(x+y+2>=D)
    if a==b:ok&=(y+1>=D)
    return x[ok],y[ok]
def broad(s,u):
    x,y=np.indices((16,16),dtype=np.int64).reshape(2,-1)
    # first D=2
    for D in (2,4,8,16,32):
       x,y=retain(s,u,x,y,D)
       if not len(x):return []
       xy=np.stack([x+1000*y,x+1+1000*y,x+1000*(y+1),x+1+1000*(y+1)])
       v,i=np.unique(xy,return_inverse=True)
       n,d=test(s,u,v%1000,v//1000,D)
       q=n[i.reshape(xy.shape)].min(axis=0)
       # Python integer comparison
       m=10*D+1
       mask=[(int(z)*1000-260*d)*D*D*m*m<=1000*d*m*m+500*d*(3*D*D+(a+1)**2+(b+1)**2+(a+b+2)**2) for a,b,z in zip(x.tolist(),y.tolist(),q.tolist())]
       x,y=x[mask],y[mask]
       if D==32:return list(zip(x.tolist(),y.tolist()))
       z=np.repeat(2*x,4)+np.tile([0,0,1,1],len(x))
       y=np.repeat(2*y,4)+np.tile([0,1,0,1],len(y))
       x=z
def integ(L,p,q):
    if p<=0 and q<=0:return 0
    if p<0:return L*q**3/(q-p)
    if q<0:return L*p**3/(p-q)
    return L*(p*p+p*q+q*q)

@lru_cache(None)
def cost(s,u,a,b):
    w=weights(s)
    score=0
    for j,r in enumerate(w):
        p=Q(j*u[0]%s,s)
        q=Q(j*u[1]%s,s)
        ts={Q(0),Q(1)}
        for base,speed in [(p,a),(q,a+b),(q-p,b)]:
            if not speed:continue
            for z in range(base//1+1,(base+speed)//1+1):
                ts.add((z-base)/speed)
        t=sorted(ts)
        for lo,hi in zip(t,t[1:]):
            m=(lo+hi)/2
            y=p-(p+a*m)//1
            z=q-(q+(a+b)*m)//1
            g=[(0,0),(y,a),(z,a+b),(1,0)]
            if y+a*m>z+(a+b)*m:g[1],g[2]=g[2],g[1]
            for (P,U),(R,V) in zip(g,g[1:]):
                score+=r*integ(hi-lo,R-P+(V-U-1)*lo,R-P+(V-U-1)*hi)
    return score/sum(w)

def narrow(s,u,boxes,target):
    D=32
    inside=0
    while boxes:
        assert D<=2**24
        next_boxes=[]
        for x,y in boxes:
            if s==2 and u==(1,0) and 14177*D<=10000*(x+y) and 10000*(x+y+2)<=14179*D and 11035*D<=10000*y and 10000*(y+1)<=11037*D:
                inside+=1
                continue
            if min(cost(s,u,Q(x+i,D),Q(y+j,D)) for i in (0,1) for j in (0,1))>target+Q(1,D*D):
                continue
            next_boxes.extend((2*x+i,2*y+j) for i in (0,1) for j in (0,1))
        D*=2
        boxes=next_boxes
    print("Fine",s,u,"depth",D.bit_length()-2,"inside box",inside)
    return inside

def main():
    axis_checks()
    large_s()
    large_drift()
    x=oriented()
    print("Oriented candidates",len(x),"largest s",max(s for s,u in x))
    B=Q(110355811,10**8)
    A=Q(141776957,10**8)
    target=cost(2,(1,0),A-B,B)
    print("Rational trial",target)
    assert target<Q(26,100)
    total=0
    for s,u in x:
        boxes=broad(s,u)
        if boxes:
            print("Dyadic survivors",s,u,len(boxes))
            total+=narrow(s,u,boxes,target)
    assert total>0
    print("PASS. Every layout outside the proposed family is excluded up to relabeling and symmetry.")

if __name__=="__main__":main()
