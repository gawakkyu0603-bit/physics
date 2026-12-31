"""Large-time ball certificate."""
from tail import *
def final(tinv,Y,f,g,h,j,lam,lp,lpp,N,V,M,U,W):
    # multiply sign test by N; discard W if positive
    part=N*(U-h/g*M)+2*M*V
    if W>0:
        return part>0
    return N>0 and part+tinv*M*M*W/N>0

def test(k,x):
    y=k*x
    if y>4: return True
    if not y<4.1: return False
    r,p,h,j,l,m,n=par(y)
    g=(-x*x).exp()/pi.sqrt()
    e=x.erf()+1
    c=k*k*g*pi/4
    u=x*x+1.5
    R=err('.13')
    S=err('.13')
    T=err('.4')
    A=g+x*e+c*R
    B=e+c*(k*S-2*x*R)
    C=2*g+c*(k*k*T-4*k*x*S+(4*x*x-2)*R)
    D=-g/2-c*u*R
    E=g*u/2+c*(u*u+1.5)*R
    J=x*g+c*(-k*u*S+2*x*(u+1)*R)
    if not A>0 or not p>0: return False
    N=l-k*k*D/A
    M=-m+k*B/A-k*k*h/p
    U=-n+C/A-(B/A)**2-k*k*(j/p-(h/p)**2)
    V=-m+k*(J/A-D*B/A**2)
    W=E/A-D*D/(A*A)
    return final(k*k,y,r,p,h,j,l,m,n,N,V,M,U,W)

def far(y,d):
    # x>=6, d=1/x, q scaled by y
    k=d*y
    if k>1: return True
    r,p,h,j,l,m,n=par(y)
    Z=err('1e-10')
    A=2+Z
    B=2+Z
    C=D=E=J=Z
    N=l-k*k*D/A
    M=-m+d*d*y*B/A-k*k*h/p
    U=-n+d*d*(C/A-(B/A)**2)-k*k*(j/p-(h/p)**2)
    V=-m+d*d*y*(J/A-D*B/A**2)
    W=E/A-D*D/(A*A)
    # N >= y*(y/(exp(y)-1)-k*d*err...), so k^2/N <= 20
    return N*(U-h/p*M)+2*M*V+20*M*M*W>0
def pole(y,e):
    # y in [4,20], e=1/t, z>=y+20
    if e*(y+20)>y*y: return True
    w=(-y).exp()
    c=1-(1+y/2)*w
    d1=2/(1-w)-(1+y)/(2*c)
    d2=-2/(1-w)**2+y/(2*c)+(1+y)**2*w/(4*c*c)
    a=2/y-1/(1-w)
    b=-2/y**2+w/(1-w)**2
    Z=err('.001')
    M=-a+d1*e*(1-w)/(y*y)+Z
    N=1+Z
    V=-a+Z
    U=-a*a-b+d2*e*(1-w)/(y*y)+Z
    return U-(1/y-d1*w)*M+2*V*M/N+Z*(M/N)**2>0
if __name__=="__main__":
    print("small x",partition(test,0,0.5,0,6,5),flush=True)
    print("large x",partition(far,0,4,0,0.167,0.2),flush=True)
    print("pole",partition(pole,4,20,0,10,1),flush=True)

