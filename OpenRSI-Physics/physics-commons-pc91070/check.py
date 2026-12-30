"""Rigorous cell certificate for normalized inverse bandwidth up to four.
Requires python-flint 0.9.0, no external data."""
from flint import arb, acb, ctx
if not __debug__:
    raise RuntimeError("Run the interval certificate with assertions enabled.")
ctx.prec=620
from math import factorial
P=arb.pi()
C=2/P
N=12
S=10**11
def near(r):
    y=int((S*r).mid().floor().unique_fmpz())
    assert abs(S*r-y)<2
    return y
def up(r):return near(r)+2
def low(r):return near(r)-2

# Compare exact, outward-rounded endpoints even when the input balls overlap.
def lower_min(a,b):
    x,y=a.lower(),b.lower()
    assert x.is_finite() and y.is_finite() and x.is_exact() and y.is_exact()
    return x if x<y else y

def upper_max(a,b):
    x,y=a.upper(),b.upper()
    assert x.is_finite() and y.is_finite() and x.is_exact() and y.is_exact()
    return x if x>y else y

def build():
    # Cell grid, affine coefficient data scaled by S
    grids=[]
    for j in range(N+1):
        a=[arb(0)]
        while True:
            h=(arb('.054')+arb(0).max(a[-1]*max(1,j)-arb('.84'))/4)/max(1,j)
            t=a[-1]+h
            if t>P/2:
                a.append(P/2)
                break
            assert a[-1]<t<P/2
            a.append(t)
        if j:a=[-v for v in a[:0:-1]]+a
        cell=[]
        for i,u in enumerate(a):
            x=j*P+u
            s=arb(1) if not i and not j else (-1)**j*x.sinc()
            # residual response to d, then to the signed cosine coefficients
            A=[near(u.cos()-s-(1 if j else 0))]
            for k in range(1,N+1):
                y=(x-k*P).sinc()+(x+k*P).sinc()
                A.append(near((-1)**(j+k)*y-int(k==j)))
            # sum over untracked tail, excluding no indices in these cells
            R=2*x*abs(x.sin())/P**2
            W=sum(R/(k*k*(k*k-(x/P)**2)) for k in range(N+1,2*N+2))
            W+=R*2/(3*(2*N+1)**3)
            pad=upper_max(u-a[i-1] if i else arb(0),
                          a[i+1]-u if i<len(a)-1 else arb(0))
            cell.append((x,u,A,near(s),up(W),up(pad**2/4)))
        grids.append(cell)
    return grids

def HX(j,z,cell):
    # H_z and its x derivative around j*pi by H''=zH+C sinc.
    X=P*j
    if j==0:H,L=(C if not z else C*arb(z).sqrt().atan()/arb(z).sqrt()),arb(-1)
    elif z==0:
        L=C*(X.si()-P/2);H=C*(-1)**j+X*L
    else:
        e=arb(z).sqrt()
        U=acb(-e*X,-X).expint(1)*(-e*X).exp()
        V=acb(e*X,-X).expint(1)*(e*X).exp()
        H=(U-V).imag/(e*P);L=-(U+V).imag/P
    a=[H,L]
    v=arb(0)
    for i in range(60):
        c=arb(0) if i%2 else arb((-1)**(j+i//2))/factorial(i+1)
        v=((i and (arb(0) if not i%2 else arb((-1)**(j+(i-1)//2))/factorial(i))) -v)/X if j else c
        a.append((z*a[-2]+C*v)/((i+1)*(i+2)))
    for x,u,*_ in cell:
        Y=Z=arb(0)
        for k in range(len(a)-1,-1,-1): Z,Y=Z*u+Y,Y*u+a[k]
        # Bound order 62 and 61 remainders. |H|<=1, H'(0)=-1; see proof
        yield Y+arb(0,'1e-34'),Z+arb(0,'1e-33')

def series(z,j,cell):
    # normalized series in (z0-z)/(1+z0)
    out=[]
    for (x,u,*_),(f,g) in zip(cell,HX(j,z,cell)):
        b=[near(f)]
        U=C*x.cos();V=C*x.sin()
        for r in range(1,23):
            f,g=(((2*r-1)*f-x*g-U/(1+z))*(1+z)/(2*r*z) if z else
                 (U+(-x*x*f-x*V)/(2*r))/(2*r+1)),(-x*f*(1+z)-V)/(2*r)
            b.append(near(f))
        out.append(b)
    return out

def horner_step(U, V, a, b, k):
    """Enclose k + [U,V] * [a,b] / S, in integer units of 1/S."""
    assert U <= V and a <= b
    p, q, r, s = U*a, U*b, V*a, V*b
    # The ceiling of the largest product uses the smallest negated product.
    return k + min(p,q,r,s)//S, k - min(-p,-q,-r,-s)//S

def signbounds(z,j,cell,table,l,h):
    M=mass(l);m=mass(h)
    a=(z*S-h)//(z+1);b=-((l-z*S)//(z+1))
    assert -2*S<=5*a<=5*b<=2*S
    assert 2**23*S*5<5**23*450 # Horner truncation
    ans=[]
    for (x,u,A,f,W,pad),c in zip(cell,table):
        U=V=0
        for k in c[::-1]:
            U,V=horner_step(U,V,a,b,k)
        if not j%2: U,V=-V,-U
        U+=min(m*f,M*f)//S
        V-=min(-m*f,-M*f)//S
        ans.append((A,U-240,V+240,W,pad if j else 3*pad))
    return ans

def mass(z):
    if not z:return near(C)
    x=(arb(z)/S).sqrt()
    return near(C*x.atan()/x)

def verify(z,gs,table,l,h,verbose=False,accepted=None):
    # All computations below use exact integers.
    J=N+1
    L=mass(l)+2; H=mass(h)-2
    norm= (arb(1)+arb(l)/S)**2 if l<=S else 4*arb(l)/S
    B=up(arb('.19')/norm.sqrt())
    c=[signbounds(z,j,g,t,l,h) for j,(g,t) in enumerate(zip(gs,table))]
    lo=hi=[(L+H)*71//200]+[0]*N
    for it in range(25):
        u=[];v=[]
        lower=True
        for j,cell in enumerate(c):
            minn=S*S; best=-S*S; worst=-S*S
            for A,p,q,W,pad in cell:
                left=p*S-W*B;right=q*S+W*B
                for i,r in enumerate(A):
                    if r>0:left+=lo[i]*r;right+=hi[i]*r
                    else:left+=hi[i]*r;right+=lo[i]*r
                best=max(best,left)
                worst=max(worst,right+pad*S)
                minn=min(minn,left-pad*S)
            if j==0:u.append(best//S-25);v.append(worst//S+25)
            else:u.append(-worst//S-25);v.append(-best//S+25)
            if minn//S+(lo[0]+lo[j] if j else 0)<=-lo[0]+25:lower=False
        if all(x<=y<=z0<=t for x,y,z0,t in zip(lo,u,v,hi)):break
        lo=[a-(b-a)//20-100 for a,b in zip(u,v)]
        hi=[b+(b-a)//20+100 for a,b in zip(u,v)]
    else:
        if verbose:print("No inclusion",l/S,lo[0]/S,hi[0]/S)
        return False
    vals=[max(-lo[k],hi[k]) for k in range(1,N+1)]
    surplus=H-hi[0]-2*sum(vals)-2*B//N-3
    # Aggregate bounds outside the tracked cells
    f=arb(J)-arb('0.5')
    Q=arb(L-lo[0])/S
    for i,x in enumerate(vals,1):
        Q+=2*arb(x)/S*f**2/(f**2-i*i)
    Q+=2*arb(B)/S*(arb(1)/N+arb("2.1")*(1+arb(2*J).log())/J)
    W=Q+C/norm.sqrt()
    d=arb(lo[0])/S
    U=arb(B)/S
    # Signed tail discrepancy
    K=W/(P-P/(2*J))+U/(2*P*J**2-P*J/2)
    R=d*arb(".48")-U/(6*J**2)
    ok= (0<d<1 and surplus>0 and lower and d > arb(".15")
         and R>0 and K*K<4*(U+arb(".02")/(1+arb(h)/S)**2)*R and K/J<(d*4/P**2-U/(6*J**2))/2 and
         2*C/norm/(P**2)<U and W/(P*f)+2*U/J**2<d)
    if verbose: print("bounds",l/S,h/S,it,round(float(d),5),surplus/S,lower,round(float(U),4),round(float(K*K/(4*R)),4))
    if ok and accepted is not None:
        accepted.append((z,l,h,lo[0],surplus))
    return ok

def cover():
    accepted=[]
    gs=build()
    for z,start,end in [(0,0,35),(1,35,175),(3,175,440),(7,440,1010),(15,1010,1600)]:
        t=[series(z,j,q) for j,q in enumerate(gs)]
        def visit(l,h):
            if verify(z,gs,t,l,h,accepted=accepted):return 1
            if h-l<S//1000:
                verify(z,gs,t,l,h,True)
                raise AssertionError
            b=(l+h)//2
            return visit(l,b)+visit(b,h)
        print('z centre',z,'certified subintervals',visit(start*S//100,end*S//100))
    return accepted

def narrow():
    ctx.prec=120
    # epsilon*A(epsilon)*(1-0.51*A(epsilon)) > 2/pi here.
    for n in range(16,80):
        e=arb(n+1)/4
        m=arb(1)
        for j in range(320):
            x=arb(j)/200;y=arb(j+1)/200
            m=lower_min(m,(1-x.cos()+(-e*y).exp())/(1+y*y/3))
        assert 0<m<arb('.24') and n*m*(1-arb('.51')*m)/4>C
    print('narrow-band subintervals',64)
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bins', action='store_true', help='list each accepted box in exact scaled integers')
    args=parser.parse_args()
    bins=cover()
    narrow()
    if args.bins:
        print('z0 l*S h*S d_minus*S surplus')
        for row in bins:
            print(*row)
