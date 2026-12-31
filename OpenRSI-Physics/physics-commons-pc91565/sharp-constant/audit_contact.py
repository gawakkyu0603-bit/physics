"""Independent contact certificate. Requires python-flint 0.9.0."""
from flint import arb as A, arb_mat as Matrix, ctx
from collections import Counter
from math import atanh, sqrt
ctx.prec = 119
stats = Counter()

def trial(x):
    # The proof permits ANY finite real matrix. Only use these floats to pick dyadics.
    y = 1-x
    a,b = x**1.5,y**1.5
    q = 2*a*b
    D = x/y+y/x-(a*a+b*b+2*a*b*q)/(1-q*q)
    cols = []
    for i,z in enumerate((x,y)):
        f = sqrt(1-z*z)
        v = f*(atanh(sqrt(z))/sqrt(z)-1)/z**1.5
        w = f/3 if i==0 else 0
        u = f/3 if i==1 else 0
        c = (v-((a+b*q)*w+(b+a*q)*u)/(1-q*q))/D
        l = (w-a*c+q*(u-b*c))/(1-q*q)
        r = u-b*c+q*l
        cols.append([A(round(t*(1<<30)))/(1<<30) for t in (c,l,r)])
    return Matrix(cols).transpose()

def part(x,i,B):
    # Residual Gram on one block by forward summation using H_min(n,m).
    y = 1-x
    J = (1-x*x).sqrt()
    v = x*x.sqrt()
    a = [J if j==i else A(0) for j in (0,1)]
    b = [-v*B[0,j] for j in (0,1)]
    h = [v*y*y.sqrt()*B[2-i,j] for j in (0,1)]
    N = max(9,int(13/float(y.mid())))
    stats["terms"] += N
    g = A(1)
    z = A(1)
    m = A(0)
    f = [A(0),A(0)]
    d,e,o = A(0),A(0),A(0)
    for n in range(1,N+1):
        if n<=9:
            m += (J*z/(2*n+1))**2
        r,s = [z*(a[j]/(2*n+1)+b[j]+(n+1)*h[j]) for j in (0,1)]
        if n==1:
            r-=B[1+i,0]
            s-=B[1+i,1]
        g+=y/n
        d+=(1+g)*r*r+2*f[0]*r
        e+=(1+g)*s*s+2*f[1]*s
        o+=(1+g)*s*r+f[1]*r+f[0]*s
        f[0]+=g*r
        f[1]+=g*s
        z*=x
    # At this point z=x^N and g=1+y H_N.
    U = []
    W = []
    for j in (0,1):
        t = abs(a[j])/(2*N+3)+abs(b[j])+(N+2)*abs(h[j])
        u = z*(t+abs(h[j])*x/y)/y
        w = z*(t+2*abs(h[j])*x/y)/(y*y)
        U.append(u.abs_upper())
        W.append(w.abs_upper())

    def error(i,j):
        q = U[i]*abs(f[j])+U[j]*abs(f[i])+(1+g)*U[i]*U[j]+y*W[i]*U[j]
        return A(0,q.abs_upper())
    d += error(0,0)
    e += error(1,1)
    o += error(0,1)
    D = 4*Matrix([[d,o],[o,e]])
    D[i,i] -= m
    return D

def check(r):
    B = trial(float(r.mid()))
    s = 1-r
    a,b = r*r.sqrt(),s*s.sqrt()
    k = 2*a*b
    F = Matrix([[r/s+s/r,a,b],[a,1,-k],[b,-k,1]])
    def row(x):
        t=x.sqrt()
        w=(1-x*x).sqrt()
        return [w*(t.atanh()-t)/(x*x),w/3]
    u,p=row(r)
    v,q=row(s)
    J = Matrix([[u,v],[p,0],[0,q]])
    D = 2*(J.transpose()*B+B.transpose()*(J-F*B))
    D += part(r,0,B)+part(s,1,B)
    A0,A1,C0 = D[0,0],D[1,1],D[1,0]
    limit = A(4)/3-(A0+A1)
    return limit>0 and limit**2>(A0-A1)**2+4*C0**2

def cover(i,n):
    stats['boxes']+=1
    stats['depth']=max(stats['depth'],n)
    if check(A(2*i+1,1)/(2<<n)):
        return
    if n>=25:
        raise ArithmeticError((i,n))
    cover(2*i,n+1)
    cover(2*i+1,n+1)

if __name__=='__main__':
    for j in range(1,32):
        cover(j,6)
    print(dict(stats))
    print('Independent forward Gram bound passed.')
