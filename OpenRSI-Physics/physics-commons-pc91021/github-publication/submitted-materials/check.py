"""PC-91021 fixed-design exclusion. Python-flint, NumPy and Numba."""
from flint import fmpq_mpoly_ctx, fmpq, arb, ctx
import numpy as np
N=1000000
J=1000
LIM=3800
def support():
    ctx.prec=128
    x,y,A,a,c=[fmpq(v,N) for v in (339500,321000,298000,654000,3794880)]
    P=1/(A*x)-c
    Q=2/(A*y)-c
    D=1/(A*A*x*y)
    h,j,w=fmpq_mpoly_ctx.get(('h','j','w')).gens()
    R=(P**2+h-w**2)*Q-2*P*w*(w+j)-2*D*P
    I=-(P**2+h-w**2)*(w+j)-2*P*Q*w+2*D*w
    H=[[arb(0) for _ in range(4)] for _ in range(3)]
    for (i,k,l),v in R.resultant(I,'w').to_dict().items():
        assert l==k%2==0
        H[k//2][i]=arb(v)*(arb.pi()*a/x)**(2*i)*(arb.pi()*(1/(2*x)+1/y)/a)**k
    t=np.arange(LIM+1)/J
    p=np.array([[float(v) for v in r] for r in H])@np.array([t**(2*i) for i in range(4)])
    g,b,d=p
    u=(-b+np.sqrt(b*b-4*d*g))/(2*d)
    l=g/(d*u)
    u=np.floor(N*np.sqrt(np.minimum(u[:-1],u[1:]))).astype(int)-10
    l=np.maximum(l[:-1],l[1:])
    l=np.where(l<0,-1,np.ceil(N*np.sqrt(np.maximum(0.,l))).astype(int)+10)
    # Certify whole boxes in X-squared by degree-three Bernstein coefficients.
    for i in range(LIM):
        x0=arb(i*i)/J**2
        x1=arb((i+1)**2)/J**2
        lo=(arb(int(max(l[i],0)))/N)**2
        hi=(arb(u[i].item())/N)**2
        assert hi>lo
        for k in range(4):
            z=[arb(1),((3-k)*x0+k*x1)/3,((3-k)*(2-k)*x0**2+2*(3-k)*k*x0*x1+k*(k-1)*x1**2)/6,x0**(3-k)*x1**k]
            c0,c1,c2=[sum(v*a for v,a in zip(row,z)) for row in H]
            assert c2>0
            assert c0+lo*(c1+c2*lo)<0 and c0+hi*(c1+c2*hi)<0,(i,k)
    m=u.argmin()
    L=np.maximum.accumulate(l)
    U=np.r_[np.minimum.accumulate(u[:m+1]),np.minimum.accumulate(u[:m:-1])[::-1]]
    assert len(U)==len(L)==LIM and min(U)>0 and max(U)<1300000
    assert np.all(U<=u) and np.all(L>=l)
    assert np.all(np.diff(U[:m+1])<=0) and np.all(np.diff(U[m:])>=0)
    assert np.all(np.diff(L)>=0)
    return L,U,m

    
from numba import njit
@njit
def inc(x,X,y,Y,L,U,p):
    a=max(x,-X,0)//1000
    b=max(X,-x)//1000
    return b<LIM and max(y,-Y,0)>L[b] and max(Y,-y)<U[max(a,min(b,p))]

@njit
def prod(a,b,c,d):
    return min(a*c,a*d,b*c,b*d),max(a*c,a*d,b*c,b*d)
@njit
def exclude(box,tests,L,U,p,k,m,n,w):
    a,A,b,B,c,C,d,D,e,E,f,F=box
    q,Q=prod(b,B,c,C)
    h,H=a*d-Q,A*D-q
    R,T=prod(d,D,e,E)
    g,G=prod(c,C,f,F)
    R,T=R-G,T-g
    V,W=prod(a,A,f,F)
    g,G=prod(b,B,e,E)
    V,W=V-G,W-g
    if 2*max(R,-T,V,-W)>H:
        return True
    if w*h-m*T-max(n*V,n*W)>k*N*N or w*H-m*R-min(n*V,n*W)<k*984000*N:
        return True
    for i,j,l in tests:
        x=min(i*a,i*A)+min(j*c,j*C)+l*e
        X=max(i*a,i*A)+max(j*c,j*C)+l*E
        y=min(i*b,i*B)+min(j*d,j*D)+l*f
        Y=max(i*b,i*B)+max(j*d,j*D)+l*F
        if inc(x,X,y,Y,L,U,p):
            return True
    return False

@njit
def cover(k,m,n,w,L,U,p,limit):
    arr=np.empty((800,3),np.int64)
    num=0
    for l in range(6):
        for j in range(-1-l//2,2+l//2):
            if l==0 and j!=1:continue
            for i in range(-5-l,6+l):
                if abs(i*m+j*n+l*w)<k:
                    arr[num,:]=i,j,l
                    num+=1
    arr=arr[:num]
    st=np.empty((160,12),np.int64)
    st[0]=np.array([997000,1008000,-43000,43000,180000,750000,950000,1040000,-880000,880000,-550000,550000])
    top,count=1,0
    scale=np.array([5,15,2,13,1,3],np.int64)
    while top:
        top-=1
        box=st[top]
        count+=1
        if exclude(box,arr,L,U,p,k,m,n,w):
            continue
        best=0
        idx=-1
        for q in range(6):
            b=(box[2*q+1]-box[2*q])*scale[q]
            if b>best:
                best,idx=b,2*q
        if best<=15 or count>limit:
            print('issue',k,m,n,w,box,count)
            return -count
        mid=(box[idx]+box[idx+1])//2
        st[top+1]=box
        st[top+1,idx]=mid
        st[top,idx+1]=mid
        top+=2
    return count
@njit
def total(K,L,U,p,lim):
    for k in range(1,K+1):
        q=0
        count=0
        for m in range(k):
            for n in range(-k+1,k):
                for w in range(k,1+k*10//9+(m+abs(n)+1)//2):
                    if (m==n==0 and w>1):continue
                    val=cover(k,m,n,w,L,U,p,lim)
                    if val<0:
                        raise ValueError("still open")
                    q+=val
                    count+=1
        print(k,count,q)

def cylinders(L,U,p):
    # Integer bin bounds on the upper profile at each left endpoint.
    for a,b,d in [(1008000,992100,160),(997000,1003100,150),(992000,992000,157)]:
        for i in range(a//1000):
            f=b*((4000+d)*a*a-4*d*(i*1000)**2)
            # Compare to f / (4000*a*a)
            if a==1008000:
                assert int(U[i])*(4000*a*a)>f and L[i]<43000
                if i<997:assert L[i]<0
            elif a==997000:
                assert L[i]<0
                if int(U[i])*(4000*a*a)<=f:
                    assert i>=180 and i<750 and U[i]>950000 and f<=1040000*(4000*a*a)
            else: assert L[i]<0 and int(U[i])*(4000*a*a)>f
    assert inc(-880000,880000,-550000,550000,L,U,p)
    assert 1008000*992100>N*N and 997000*1003100>N*N
    assert 992000**2>984000*N
if __name__=="__main__":
    if not __debug__:raise RuntimeError("assertions required")
    L,U,p=support()
    cylinders(L,U,p)
    total(20,L,U,p,2000000)
