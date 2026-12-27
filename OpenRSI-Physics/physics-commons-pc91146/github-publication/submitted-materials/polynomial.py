"""Interval checks of the polynomial sweep. Run python -B polynomial.py."""
from flint import acb, arb, ctx
from math import comb

ctx.prec = 100
R, beta = arb(107)/100, arb(228917)/100000
A = [100000,13337,-58638,-9031,-14399,-17463,853,-6855]
B = [100000,291515,3104,99299,24893,-85978,33922,750]
M = 256
N = 8192
unit = arb(0,1)
cost_max = arb(1008)/1000
mean_max = arb(1216)/1000


def poly(coefs, x):
    y = coefs[-1]
    for v in reversed(coefs[:-1]):
        y = x*y+v
    return y/100000


def box(j,n):
    return (2*j+1+unit)/(2*n)


def data(t,r):
    z = r*acb(t.cos_pi(),t.sin_pi())
    x = z*z
    y = 1/z
    U = poly(A,x)**2
    V = poly(B,1-x)
    q = 1-1/x
    return y, q*U, V/q, abs(V*U/(z*z))


def rad(p,d):
    return (beta+d*p[0])**2-p[1]


def HH(p,d):
    return p[2]*rad(p,d).sqrt()


def geometry():
    # Disk stability of the clock, in z^2 / R^2
    c = [(-R*R)**k*sum(comb(i,k)*B[i] for i in range(k,len(B)))
         for k in range(len(B))]
    while len(c) > 1:
        assert abs(c[0]) > abs(c[-1])
        c = [c[0]*c[i]-c[-1]*c[-1-i] for i in range(len(c)-1)]
    for i in range(128):
        x = box(i,128)
        v = poly(A,x)
        assert v>0 and v<arb('1.2')
        # bound V(x) <= 1 + 0.2 x
        assert poly(A[1:],x)<arb('0.2')
        assert poly(B,1-x)>0
        z = 1+x*(R-1)
        assert (beta*z-1)**2-(z*z-1)*poly(A,z*z)**2 > 0
    print("Disk, physical interval and real diameter checked")
    rho = arb(501)/500
    assert R*rho < arb('1.073') and R/rho > arb('1.067')
    n = 1024
    avg = arb(0)
    def visit(i,n,r,k):
        p = data(box(i,n),(1067+6*box(r,k))/1000)
        top = arb(0)
        for j in range(64):
            W = rad(p,box(j,64))
            if not (W.real>0 and abs(p[2])*abs(W).sqrt()<2000 and abs(W)>arb('.025')):
                assert n < 65536
                return sum(visit(2*i+a,2*n,2*r,2*k) for a in (0,1)).max(
                      sum(visit(2*i+a,2*n,2*r+1,2*k) for a in (0,1)))
            l = abs(W).lower()
            top = top.max(p[3].upper()/(l*l.sqrt()))
        return top.upper()/n
    for i in range(n):
        avg += visit(i,n,0,1).upper()
    print("Annulus and mean second derivative", avg)
    return 4000/(rho**N-1)+avg/(8*M*M)


def means(err):
    grid = [data(arb(2*i)/N,R) for i in range(N//2+1)]
    rows = []
    for j in range(M+1):
        d = arb(j)/M
        a = [HH(p,d).real for p in grid]
        m = (2*sum(a)-a[0]-a[-1])/N
        assert m+err < mean_max and m-err>1, (j,m,err)
        rows.append((m-err).lower())
    print("All means checked, error",err)
    return rows


def crossing(rows):
    for j in range(-M,M):
        if j == -M or j == -232:
            n = 16384 if j == -M else 4096
            grid = [data(box(i,n),R) for i in range(n//2)]
        d = box(j,M)
        v = [HH(p,d).real for p in grid]
        u = n//2
        while u and v[u-1]>0:
            u-=1
        assert u<n//2
        level = (d+min(rows[abs(j)],rows[abs(j+1)]))/2
        m = arb(0)
        for i in range(u):
            m += v[i].upper()/n
            assert level > m, (i,j,m,level)
    print("Crossing on both halves checked")


def derivatives(coefs, x):
    a,b,c = arb(coefs[-1]),arb(0),arb(0)
    for z in reversed(coefs[:-1]):
        a,b,c = x*a+z, x*b+a, x*c+2*b
    return a/100000,b/100000,c/100000


def cost():
    n = 2048
    for i in range(128):
        x = 2*box(i,128)-1
        X = x*x
        u = 1-X
        a,ax,axx = derivatives(A,X)
        b,bx,bxx = derivatives(B,u)
        V,V1,V2 = a*a,4*x*a*ax,4*a*ax+8*X*(ax*ax+a*axx)
        H1,H2 = -2*x*bx,-2*bx+4*X*bxx
        p,p1,p2 = b*V/4,(H1*V+b*V1)/4,(H2*V+2*H1*V1+b*V2)/4
        for j in range(64):
            w = box(j,64)+beta*x
            D = u*V+w*w
            D1 = u*V1-2*x*V+2*beta*w
            D2 = u*V2-4*x*V1-2*V+2*beta**2
            assert D > 0
            fxx = p2/D-(2*p1*D1+p*D2)/(D**2)+2*p*D1**2/D**3
            fdd = p*(8*w*w-2*D)/D**3
            assert abs(fxx)<1000 and abs(fdd)<100, (i,j,fxx,fdd)
    err = arb(1000)/(3*n*n)+arb(200)/(8*M*M)
    grid = []
    for i in range(n):
        x = arb(2*i+1)/n-1
        u = 1-x*x
        V = poly(A,x*x)**2
        grid.append((poly(B,u)*V/4,u*V,beta*x))
    for j in range(M+1):
        d = arb(j)/M
        m = sum(p/(v+(z+d)**2) for p,v,z in grid)*2/n
        assert m+err<cost_max
    print("Cost checked, error",err)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    err = geometry()
    rows = means(err)
    crossing(rows)
    cost()
    upper = cost_max/(arb.pi()*(beta-mean_max))
    assert upper < arb('0.299')
    print("Certified upper coefficient", upper)
