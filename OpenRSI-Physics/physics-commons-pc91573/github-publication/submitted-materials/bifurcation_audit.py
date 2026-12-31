"""Independent analytic diagnostics for bifurcation.md using python-flint 0.9.0.
Taylor-expand the physical residual on a mirror and check relabeling on a
nonsymmetric shape. No use of the scalar mirror equation or its Taylor code.
"""
from flint import arb as A, arb_series as S, ctx

ctx.prec = 200
ctx.cap = 5
ac = A(31203685628585,5)/10**13
phi = (1+A(5).sqrt())/2


def need(z):
    if not z:
        raise ArithmeticError("failed diagnostic")


def sub(a,b):
    return a[0]-b[0],a[1]-b[1]


def sq(a):
    return a[0]*a[0]+a[1]*a[1]


def wedge(a,b):
    return a[0]*b[1]-a[1]*b[0]


def close(x,y,tolerance="1e-45"):
    for j in range(5):
        need(abs(x[j]-y[j]) < A(tolerance))


def residual(q,p):
    # Solve the two-term mass ratios iteratively starting with m[0]=1.
    diag=[sub(q[(i+2)%5],q[i]) for i in range(5)]
    delta=[1-(sq(e).log()*(-p/2)).exp() for e in diag]
    turn=[wedge(diag[i],diag[(i+2)%5]) for i in range(5)]
    m=[S([1])]+[None]*4
    for i in range(4):
        m[i+1]=m[i]*delta[i]*turn[i]/(delta[(i+4)%5]*turn[(i+2)%5])
    total=sum(m)
    m=[k/total for k in m]
    need(all(k[0]>0 for k in m))
    H=[]
    for i in range(5):
        H.append(tuple(m[(i+2)%5]*delta[i]*diag[i][j]-m[i-2]*delta[i-2]*diag[i-2][j]
                       for j in (0,1)))
    W=[wedge(sub(q[(i+1)%5],q[i]),sub(H[(i+1)%5],H[i])) for i in range(5)]
    G=[sq(diag[i-1]) for i in range(5)]
    angles=[(4*i*A.pi()/5).sin_cos() for i in range(5)]
    Z=(sum(G[i]*angles[i-3][1] for i in range(5)),
       sum(G[i]*angles[i-3][0] for i in range(5)))
    U=(sum(W[i]*angles[i][0] for i in range(5)),
       -sum(W[i]*angles[i][1] for i in range(5)))
    return Z,U,m


def critical():
    h=S([A(1)/2])
    x=S([phi/2,1])
    y=(1-(x-h)*(x-h)).sqrt()
    w=(1-x*x).sqrt()
    zero=S([0])
    q=[(-h,zero),(h,zero),(x,y),(zero,y+w),(-x,y)]
    Z,U,m=residual(q,ac)
    close(Z[1],zero,"1e-10")
    close(U[1],zero,"1e-8")
    P,H=Z[0],U[0]
    # At criticality u1=0. On the real axis H=u3 P^3+u4 P^4+O(t^5).
    need(P[1]>16)
    need(H[1].contains(0) and H[2].contains(0))
    u3=H[3]/(P[1]**3)
    u4=(H[4]-3*P[2]*H[3]/P[1])/(P[1]**4)
    need(u3>0 or u3<0)
    need(u4>0 or u4<0)
    print("normalized physical residual",u3,u4)


def covariance():
    # Build a nearby, asymmetric convex unit cycle in complementary coordinates.
    r=A(161)/100
    y,x=(-A(39)*A.pi()/100).sin_cos()
    h=(1-r*r/4).sqrt()
    f=(1/(1+r*r-2*r*x)-A(1)/4).sqrt()
    v=[(-r/2,0),(r/2,0),(x-r/2,y),(0,h),(x/2-y*f,y/2+(x-r)*f)]
    q=[tuple(S([x]) for x in v[(3*i)%5]) for i in range(5)]
    for i in range(5):
        close(sq(sub(q[i],q[i-1])),S([1]))
    p=A(311)/100
    Z,U,m=residual(q,p)
    for pair in Z,U:
        need(abs(pair[1][0])>A("1e-10"))
    for k in range(5):
        si,co=(-4*k*A.pi()/5).sin_cos()
        for sign in (1,-1):
            order=[(i+k if sign==1 else 1-i-k)%5 for i in range(5)]
            points=[(sign*q[j][0],q[j][1]) for j in order]
            Z1,U1,m1=residual(points,p)
            for i in range(5):
                close(m1[i],m[order[i]])
            for new,base in ((Z1,Z),(U1,U)):
                close(new[0],base[0]*co-base[1]*sign*si)
                close(new[1],base[1]*sign*co+base[0]*si)
    print("ten dihedral actions: masses, coordinate and residual checked")


if __name__=="__main__":
    critical()
    covariance()

