"""Ball certificate for quantile curvature. Python 3.9+ and python-flint 0.9."""
from flint import arb as A, ctx
from math import factorial
from functools import lru_cache
ctx.prec=90
one=A(1)
pi=A.pi()
unit=A(0,1)
def box(a,b):
    return A(a).union(A(b))
def err(v):
    return A(0,v)
def par(y):
    # r,p,p',p'' and lambda,lambda',lambda''
    if y < 2.6:
        u=y*y
        f,g,h,j=0,0,0,0
        for a,b,c,d in coeff:
            f,g,h,j=f*u+a,g*u+b,h*u+c,j*u+d
        f,g,h,j=y+y*y/2+y*u*f+er,1+y+u*g+er,1+y*h+er,j+er
        return f,g,h,j,f-u,g-2*y,h-2
    v=(-y).exp()
    l=y*y*v/(1-v)
    a=2/y-1/(1-v)
    b=-2/y**2+v/(1-v)**2
    c=4/y**3-v*(1+v)/(1-v)**3
    lp=l*a
    lpp=l*(a*a+b)
    return y*y+l,2*y+lp,2+lpp,l*(a**3+3*a*b+c),l,lp,lpp

er=err('1e-13')
coeff=[]
for n in range(36,0,-1):
    a=A.bernoulli(2*n)/factorial(2*n)
    b=a*(2*n+1)
    c=b*(2*n)
    coeff.append((a,b,c,c*(2*n-1)))
S=[A((-1)**n)/factorial(2*n+1) for n in range(24,-1,-1)]
W=[2*A((-1)**n)/factorial(2*n+2) for n in range(24,-1,-1)]
def dd(c,v,z):
    h,i,j,k,m=0,0,0,0,0
    for a in c:
        h,i,j,k,m=v*h+a,z*i+h,z*j+i,z*k+j,z*m+k
    return [v+er for v in (h,i,j,k,m)]
def prod(a,b):
    return a[0]*b[0],a[1]*b[0]+a[0]*b[1],a[2]*b[0]+2*a[1]*b[1]+a[0]*b[2]
def add(*aa):
    return tuple(map(sum,zip(*aa)))
def neg(a):
    return tuple(-x for x in a)
def scale(a,b):
    return tuple(x*b for x in a)
def div(a,b):
    f=a[0]/b[0]
    g=(a[1]-f*b[1])/b[0]
    return f,g,(a[2]-f*b[2]-2*g*b[1])/b[0]
def kernel(y,u):
    r,p,h,j,l,m,n=par(y)
    R=(r,p,h)
    P=(p,h,j)
    I=(one,0,0)
    Y=(y*y,2*y,2)
    if u is None or u>2 or y>2:
        if u is None:
            # u>=16
            v=box(0,1)/16
            s=unit*v
            w=box(0,4)*v*v
            X=(v*v,0,0)
            d=add(I,scale(prod(R,add(I,prod(R,X))),w))
            t=add(I,prod(Y,X))
            return scale(add(div(scale(P,s),d),neg(div(I,t))),2*v*v/pi)
        v=u*u
        s=u.sinc()
        w=(u/2).sinc()**2
        d=add((v,0,0),scale(prod(R,add((v,0,0),R)),w))
        return scale(add(div(scale(P,s),d),neg(div(I,add((v,0,0),Y)))),2/pi)
    def at(c,b):
        return c[b],-2*y*b*c[b+1],-2*b*c[b+1]+4*y*y*b*(b+1)*c[b+2]
    v=u*u
    z=-y*y
    s=dd(S,v,z)
    w=dd(W,v,z)
    a=prod(R,(l,m,n))
    D=add(I,scale(R,w[0]),prod(a,at(w,1)))
    T=add(prod(P,at(s,1)),neg(prod(R,at(w,1))),neg(prod(a,at(w,2))))
    return scale(div(T,D),2/pi)
def partition(fn,x1,x2,y1,y2,ratio=1,dep=0):
    if fn(box(x1,x2),box(y1,y2)):
        return 1
    if dep>=40:
        raise ValueError(fn.__name__,x1,x2,y1,y2)
    if (x2-x1)*ratio>=y2-y1:
        x=(x1+x2)/2
        return partition(fn,x1,x,y1,y2,ratio,dep+1)+partition(fn,x,x2,y1,y2,ratio,dep+1)
    y=(y1+y2)/2
    return partition(fn,x1,x2,y1,y,ratio,dep+1)+partition(fn,x1,x2,y,y2,ratio,dep+1)
def bound(y,u):
    if u is not None and not (u>2 or y>2 or (u<2.2 and y<2.2)):
        return False
    f,g,h=kernel(y,u)
    return abs(f)<A('0.13') and abs(g)<A('0.13') and abs(h)<A('0.4')
def tails(y,_):
    return bound(y,None)
if __name__=='__main__':
    print('kernel tail',partition(tails,0,4,0,0),flush=True)
    print('kernel',partition(bound,0,4,0,16,1.5),flush=True)

