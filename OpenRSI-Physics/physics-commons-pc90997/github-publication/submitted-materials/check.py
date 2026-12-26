"""Ball-arithmetic checks for PC-90997. Run with python-flint 0.9.0."""
from math import comb, factorial
from flint import arb as A, arb_poly as P, ctx

ctx.prec = 224
z = P([0, 1])
eps = A("1e-18")
pi = A.pi()
scale = 4000
# Quartic trial coefficients, in millionths from sampled iterations.
rows = [
    (140,1139594,-424647,41984),
    (165,1136459,-390305,32354),
    (180,1134236,-366753,26522),
    (190,1132597,-349801,22743),
    (200,1130825,-331838,19145),
    (210,1128909,-312858,15825),
    (220,1126839,-292857,12897),
    (230,1124606,-271838,10498),
    (240,1122198,-249808,8790),
    (250,1119598,-226781,7967),
]

def require(b):
    if not b:
        raise ArithmeticError('failed certificate')

def reference(x):
    for u,v in zip(rows, rows[1:]):
        if 1000*x < v[0]+A("1e-30"):
            r=(1000*x-u[0])/(v[0]-u[0])
            a,b,c=[(i+r*(j-i))/10**6 for i,j in zip(u[1:],v[1:])]
            require(a+b>0 and b<0<c and a+c<2)
            return a+b*z**2+c*z**4
    raise ArithmeticError('grid')

def integ(f, end=1):
    return f.integral()(end)

def products(g, h, lower, upper):
    # Integrate g(z-r) h(r) in r from lower(z) to upper(z).
    a=P([])
    for j,c in enumerate(g.coeffs()):
        if c==0:
            continue
        for k in range(j+1):
            t=(z**k*h).integral()
            a+=c*comb(j,k)*(-1)**k*z**(j-k)*(t(upper)-t(lower))
    return a

def sample(x):
    g=reference(x)
    w=sum((-1)**j*(pi*x*z)**(2*j)*(A(1)/factorial(2*j)) for j in range(13))
    h=products(g,g,z-1,1)*A("0.5")
    m=integ(g*g)
    N=integ(g*g*w)+A(0,eps)*m
    require(A(".99")<N<A("1.01"))
    J0=integ(h*h,2)/N**2
    J=integ(w*h*h,2)/N**2+A(0,eps)*J0
    t=1-w+eps
    L=1-t*A("0.5")-t*t*(A(1)/6)
    U=1+t+t**2+t**3+t**4+t**5*(A(10)/7)
    mu=integ(g*L)/N.sqrt()
    d0=integ((m+h(2*z))*U)/(2*N)-J0
    d2=integ((m+(w(2*z)+eps)*h(2*z))*U)/(2*N)-J
    q=products(g,w*h,0,1+z)
    B=(q+q(-z))*A("0.5")
    res=B-J*N*w*g
    R=(integ(res*res)*10/(7*N**3)).sqrt()+20*eps
    return J,mu,d0,d2,R

def geometry(x):
    J,mu,d0,d2,R=sample(x)
    e=A("0.0008")
    require(A("0.699")<J<A("0.732"))
    require(A("0.991")<mu<1)
    require(0<d0<A(".084") and 0<d2<A(".118"))
    require(R<A(".00016"))
    a=mu*(J-e).sqrt()-((1-mu**2)*(1-J+e)).sqrt()
    require(a>A(".75"))
    q=(1-a*a).sqrt()/a
    D=(2*d0+d2)/3+e
    B=(d0*J).sqrt()+e*(1+(d0/J).sqrt())
    require(2*(J-e)-6*D-4*q*B>A(".11"))
    require(2*(J-e)-6*D-4*A(".04")*B>A(".77"))
    return J+6*R**2

def cover(k, left, right, c):
    # The deficit of 1 - c cos(pi x) - 2 x L(x) below
    # its chord is bounded by the upper second derivative times h^2/8.
    require(left < right)
    for j,y in [(k,left),(k+1,right)]:
        x=A(j)/scale
        require(1-c*x.cos_pi()-2*x*y>c*pi**2/(8*scale**2))

def signs():
    for d,k in [(4,1000),(5,800),(6,667),(7,571)]:
        x=A(1)/d
        y=A(k)/scale
        require(abs(x-y)<A(1)/8000)
        g=reference(y)
        for j in [d,d+1]:
            C=sum((-1)**i*(pi*x*j*z)**(2*i)*(A(1)/factorial(2*i)) for i in range(20))
            v=integ(g*C)
            require(v>A(".04")+2*eps if j==d else v<-A(".04")-2*eps)

def trial():
    d=182
    b=33
    roots=[0]+[11*i+u for i in range(16) for u in (6,11)]
    require(len(set(roots))==len(roots)==b)
    require({(-j)%d for j in roots}==set(roots))
    s=[(A(j)/d).sin_pi() for j in range(d)]
    c=[(A(j)/d).cos_pi() for j in range(d)]
    y=pi/d
    def product(j):
        a=A(1)
        for i in roots[1:]:
            a*=s[j-i] if j>=i else -s[i-j]
        return a
    R=[s[j]*product(j) for j in range(d)]
    q=y*product(0)*R[1]
    mass=2*q
    purity=2*q**2
    for k in range(1,d-1):
        r=R[k]*R[k+1]
        S=y*(c[k]/s[k]-c[k+1]/s[k+1])
        P=y**2*(1/s[k]**2+1/s[k+1]**2)-2*S
        mass+=S*r
        purity+=P*r**2
    require(mass>0)
    cost=(1-2*purity/mass**2)/c[b]
    require(A(".88383576060")<cost<A(".88383576061"))
    print("trial cost",cost.str(20))

def main():
    require((pi/2)**26/factorial(26)<eps)
    require((5*pi/4)**40/factorial(40)<eps)
    require((pi/4000).exp()-1<A(".0008"))
    require(A(".25").cos_pi()>A(".7"))
    trial()
    table={k:geometry(A(k)/scale) for k in range(560,1001)}
    print("reference nodes",len(table))
    for k in range(560,1000):
        target=A(".883836" if k<657 or k>=813 else ".882594")
        cover(k,table[k],table[k+1],target)
    print("verified 440 interpolation intervals")
    e=A(".252")
    require(1-2*e*table[1000]*(A(".25").cos_pi()/e.cos_pi())**2>A(".883836")*A(".25").cos_pi())
    print("verified upper edge")
    signs()
    print("verified reciprocal spacings 4 through 7")
    print("PASS")

if __name__=="__main__":
    main()
