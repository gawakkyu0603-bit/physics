"""Contact estimates. CPython, python-flint 0.9.0."""
from flint import arb as A, arb_mat as M, ctx
from collections import Counter
ctx.prec=94
one=A(1)
zero=A(0)
stats=Counter()

def avg(x):
    t=x.sqrt()
    return (1-x*x).sqrt()*(t.atanh()/t-1)/(x*t)

def good(r):
    s=1-r
    X,Y=(1-r*r).sqrt(),(1-s*s).sqrt()
    a,b=r*r.sqrt(),s*s.sqrt()
    K=2*a*b
    F=M([[r/s+s/r,a,b],[a,1,-K],[b,-K,1]])
    U=M([[avg(r),avg(s)],[X/3,0],[0,Y/3]])
    try:
        B=F.solve(U)
    except (ValueError,ZeroDivisionError):return False
    bound=2*U.transpose()*B
    for i,x in enumerate([r,s]):
        y=1-x
        j=1-i
        N=max(8,int(10/float(y.mid())))
        stats['terms']+=N
        g=(1-x*x).sqrt()
        ax=x*x.sqrt()
        ay=y*y.sqrt()
        # residuals on block i are x^(n-1)*(p/(2n+1)+q+(n+1)*h) - 1_{n=1} b.
        p=[zero,zero]
        p[i]=g
        q=[-ax*B[0,k] for k in [0,1]]
        h=[ax*ay*B[1+j,k] for k in [0,1]]
        # Bound the l1 and weighted l1 tails beyond N, entrywise.
        XN=x**N
        tails=[];weights=[]
        for k in [0,1]:
            A0=abs(p[k])/(2*N+3)+abs(q[k])+(N+2)*abs(h[k])
            T=XN*(A0/y+abs(h[k])*x/(y*y))
            W=XN*(A0/(y*y)+abs(h[k])*2*x/(y*y*y))
            tails.append(T.abs_upper())
            weights.append(W.abs_upper())
        g00=tails[0]**2+y*tails[0]*weights[0]
        g11=tails[1]**2+y*tails[1]*weights[1]
        g01=tails[0]*tails[1]+y*tails[0]*weights[1]
        c,d,e=A(0,g00.abs_upper()),A(0,g11.abs_upper()),A(0,g01.abs_upper())
        t,u=A(0,tails[0]),A(0,tails[1])
        w=one
        v=[]
        for n in range(1,N+1):
            v.append(w)
            w=w*x
        for n in range(N,0,-1):
            z=v[n-1]
            f=z*(p[0]/(2*n+1)+q[0]+(n+1)*h[0])
            l=z*(p[1]/(2*n+1)+q[1]+(n+1)*h[1])
            if n==1:
                f-=B[1+i,0]
                l-=B[1+i,1]
            t+=f
            u+=l
            c+=f*f+y*t*t/n
            d+=l*l+y*u*u/n
            e+=f*l+y*t*u/n
        c+=t*t
        d+=u*u
        e+=t*u
        bound+=4*M([[c,e],[e,d]])
        bound[i,i]-=g*g*sum((z/(2*n+1))**2 for n,z in enumerate(v[:8],1))
    m=2*one/3-bound[0,0]
    n=2*one/3-bound[1,1]
    h=bound[0,1]
    return m>0 and n>0 and m*n>h*h

def cover(i,k):
    stats['boxes']+=1
    stats['depth']=max(stats['depth'],k)
    x=A(2*i+1,1)/(2<<k)
    if good(x):return
    if k>=27:raise ArithmeticError(x)
    cover(2*i,k+1)
    cover(2*i+1,k+1)

if __name__=='__main__':
    for k in range(2,7):
        cover(1,k)
        print(k,dict(stats),flush=True)
    print('PASS')
