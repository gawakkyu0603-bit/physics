"""PC-91098 numerical supplement. Python 3.10+ and python-flint."""
from flint import arb as A, acb as C, arb_poly, acb_poly, ctx, fmpz_poly
from math import comb, factorial

ctx.prec=128
coeff = [
    52781095, 14336439, 9148922, 8609414, 6378938, 4925387, 4476532, 3879427,
    3251545, 2941206, 2672706, 2332126, 2099971, 1940114, 1735181, 1554132,
    1436305, 1304819, 1158239, 1052517, 974808, 900005, 814722, 669096,
    485734, 427456, 559326, 684660, 594066, 338892, 116842, 19043,
]
p = [A(0)] + [A(n)*99992/10**12 for n in coeff]
P=acb_poly(p)
P1=P.derivative()
D1=arb_poly(p).derivative()
D2=D1.derivative()
a=P(C(-3,4)/5).imag


def require(b):
    if not b:
        raise ArithmeticError("certificate failed")


def box(x,y,r):
    if x+r<=A(1)/65536 and abs(y-1)+r<=A(1)/65536:
        return True
    z=C(x+2,y)
    h=1-4/z
    v=P(h).imag-a
    den=(x+2-r)**2+(y-r)**2
    # Upper bound for |h| and hence |F'|, |F''| inside the square
    R=(1-8*(x-r)/((x+2+r)**2+(y+r)**2)).sqrt()
    slope=D1(R)*4/den
    rad=2*r
    if v+slope*rad<0:
        return True
    slope2=D2(R)*(4/den)**2+2*slope/den.sqrt()
    derivative=P1(h)*4/(z*z)
    xlo=x-r
    ylo=y-r
    mlo=(xlo*xlo+max(A(0),abs(y-1)-r)**2).sqrt()*(xlo*xlo+(ylo+1)**2).sqrt()
    mhi=((x+r)**2+(abs(y-1)+r)**2).sqrt()*((x+r)**2+(y+r+1)**2).sqrt()
    up=v+rad*slope
    if up>0 and up*(4*(x+r)*(y+r)+up)<2*ylo*ylo*mlo/(1+(x+r)**2+(y+r)**2+mlo):
        return True
    if not (mlo>0):
        return False
    m=((x*x+(y-1)**2)*(x*x+(y+1)**2)).sqrt()
    g=v*(4*x*y+v)-2*y*y*m/(1+x*x+y*y+m)
    X=A(x,r)
    Y=A(y,r)
    M=A((mlo+mhi)/2,(mhi-mlo)/2)
    U=A(v,rad*slope)
    dx=A(derivative.imag,rad*slope2)
    dy=A(derivative.real,rad*slope2)
    Z=1+X*X+Y*Y
    W=M*(Z+M)**2
    gx=4*Y*U+(4*X*Y+2*U)*dx-16*X*Y**4/W
    gy=4*X*U+(4*X*Y+2*U)*dy-4*Y*M/(Z+M)-8*Y**3*(2*Y*Y-Z)/W
    return g+r*(abs(gx)+abs(gy))<0


def interior():
    require(D1(1)<75 and a>A(324805)/100000)
    print("a",a.str(22),flush=True)
    stack=[(A(64),A(64),A(64),0)]
    count=depth=0
    while stack:
        x,y,r,k=stack.pop()
        if box(x,y,r):
            count+=1
            depth=max(k,depth)
            continue
        if k>28:
            print(x,y,r,k)
            raise ArithmeticError("box did not pass")
        h=r/2
        for u in (x-h,x+h):
            for v in (y-h,y+h):
                stack.append((u,v,h,k+1))
    print('leaves and depth',count,depth,flush=True)


def positive(q):
    n=q.degree()
    initial=[sum(int(q[j])*comb(k,j)*factorial(j)*factorial(n-j)
                 for j in range(k+1)) for k in range(n+1)]
    leaves=depth=0
    stack=[(initial,0)]
    while stack:
        b,k=stack.pop()
        if min(b)>0:
            leaves+=1
            depth=max(k,depth)
            continue
        require(k<32)
        left,right=[],[]
        while b:
            left.append(b[0]<<(len(b)-1))
            right.append(b[-1]<<(len(b)-1))
            b=[x+y for x,y in zip(b,b[1:])]
        stack.extend([(left,k+1),(right[::-1],k+1)])
    print('positive polynomial degree, leaves, depth',n,leaves,depth)


def axes():
    t=fmpz_poly([0,1])
    s=2*t-1
    derivative=fmpz_poly()
    u,v=fmpz_poly(),fmpz_poly([1])
    q=fmpz_poly()
    for k,b in enumerate(coeff,1):
        derivative+=k*b*s**(k-1)
        q+=k*b*v
        u,v=v,2*s*v-u
    positive(derivative)
    positive(2*10**12-99992*(1-t)**2*q)


def upper():
    pi=A.pi()
    rho=A(17)/20
    u=A(13)/16
    c=(rho*pi/2).cos()/(rho*u).sin()
    a=(rho*pi/2).sin()/(rho*u).sin()
    h=(2*u).cos()
    def f(y,analytic):
        x2=(c*(rho*y).sinh())**2
        v=a*(rho*y).cosh()
        m=((x2+(v-1)**2)*(x2+(v+1)**2)).sqrt(analytic=analytic)
        disc=v*v*(4*x2+2*m/(1+x2+v*v+m))
        return disc.sqrt(analytic=analytic)/((2*y).cosh()+h)
    Y=64
    integral=C.integral(f,0,Y,abs_tol=A('1e-17'),rel_tol=A('1e-17')).real
    tail=4*(1+1/(rho*u).sin()**2)*(-2*(1-rho)*Y).exp()/(2*(1-rho))
    out=2*(2*u).sin()/(pi-2*u)*(integral+tail)
    require(out<A(3252472)/10**6)
    print('integral, tail bound, upper bound',integral,tail,out)


if __name__=='__main__':
    axes()
    interior()
    upper()
