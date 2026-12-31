"""Finite-length certificates, CPython 3.10+ and python-flint 0.9.
All decisions use Arb enclosures. No floating-point optimization is performed.
"""
from flint import arb as A, ctx
from functools import lru_cache
from time import perf_counter
from sys import argv
ctx.prec=105
pi=A.pi()
k=2*pi
one=A(1)
zero=A(0)
def sym(r):return A(0,abs(r).upper())
def req(test,*details):
    if not test: raise ArithmeticError(*details)
def pos(r):return r.upper().max(0)
def dot(u,v):return sum((x*y for x,y in zip(u,v)),zero)
def norm(v):return dot(v,v).upper().sqrt()

@lru_cache(None)
def frequency(j):
    y=pi*j
    if j%2==0:return y
    # Unique zero of x+2 atan(2/x)-j*pi on ((j-1)pi,j*pi).
    for _ in range(20):
        y=j*pi-2*(2/y).atan()
    x=y.mid()
    e=A('1e-23')
    lo,hi=x-e,x+e
    req((j-1)*pi<lo and hi<j*pi)
    req(lo+2*(2/lo).atan()<j*pi and hi+2*(2/hi).atan()>j*pi,j)
    return x+sym(e)

class Test:
    def __init__(self,l,N):
        self.l=l
        self.il=1/l
        self.N=N
        self.e=(-self.il).exp()
        self.l0=l.mid()
        self.e0=(-1/self.l0).exp()
        self.modes=[]
        req(l>A('0.14') and N>=48)
        self.tail=3*self.il**2/(27*(5*A(N-1)**5).sqrt())
        self.dt=3*self.il**2/(9*(3*A(N-1)**3).sqrt())
        for j in range(3,N+1):
            n=frequency(j)
            p=(-1)**j
            r=(p-1)/n
            alpha=n/((n*n-k*k)*(1+(l*n)**2))
            self.modes.append((n,p,r,alpha))
    def balance(self,t):
        q=self.l0
        y=(1-(-t/q).exp())*(1+((t-1)/q).exp())*q/(1+self.e0)
        return y+sym(self.l.rad()*self.int_der(t,1))-(k*t).sin()/k
    def int_der(self,t,p):
        x=(-self.il*t).exp()
        y=((t-1)*self.il).exp()
        co=1+p*self.e
        return ((1-x-t*self.il*x)*(1+p*y)/co+
            (1-x)*p*self.il*((1-t)*y*co-self.e*(1+p*y))/co**2)
    def basis(self,t):
        x=(-self.il*t).exp()
        y=(self.il*(t-1)).exp()
        x0=(-t/self.l0).exp()
        y0=((t-1)/self.l0).exp()
        err=sym(self.l.rad()*t*(1-t)*self.il**3)
        P=(x0+y0)/(1+self.e0)+err
        M=(x0-y0)/(1-self.e0)+err
        dP=(y-x)*self.il/(1+self.e)
        dM=(-x-y)*self.il/(1-self.e)
        f=P-(k*t).cos()
        df=dP+k*(k*t).sin()
        return P,M,dP,dM,f,df
    def vals(self,t):
        P,M,dP,dM,f,df=self.basis(t)
        G=[]; Gd=[]
        for n,p,r,alpha in self.modes:
            sn,co=(n*t).sin_cos()
            G.append(alpha*(co+r*sn-(P if p==1 else M)))
            Gd.append(alpha*(n*(r*co-sn)-(dP if p==1 else dM)))
        return G,Gd,f,df
    def ints(self,t):
        # Integrals on [0,t].
        x=(-t/self.l0).exp()
        y=((t-1)/self.l0).exp()
        P=self.l0*(1-x)*(1+y)/(1+self.e0)+sym(self.l.rad()*self.int_der(t,1))
        M=self.l0*(1-x)*(1-y)/(1-self.e0)+sym(self.l.rad()*self.int_der(t,-1))
        vals=[]
        for n,p,r,alpha in self.modes:
            sn,co=(n*t).sin_cos()
            vals.append(alpha*((sn+r*(1-co))/n-(P if p==1 else M)))
        return vals
    def pair(self,a,c):
        return [x+(-1)**j*y for j,(x,y) in enumerate(zip(self.ints(a),self.ints(c)),3)]
    def reflect(self,V):return [(-1)**j*x for j,x in enumerate(V,3)]
    def data(self,a,c):
        # Center evaluation plus mean-value bound for the moving cuts.
        V=self.pair(a.mid(),c.mid())
        G,_,f,_=self.vals(a)
        H,_,q,_=self.vals(c)
        u=[v+sym(abs(g)*a.rad()+abs(h)*c.rad()) for v,g,h in zip(V,G,H)]
        return u,G,f,self.reflect(H),q
    def locate(self,a,c,h,r):
        signs=[]
        for s in [-1,1]:
            x=a+h*s
            z=c+h*s*r
            d=h/8
            req(self.balance(x)+self.balance(z-d)<0 and
                self.balance(x)+self.balance(z+d)>0,'balance bracket',s)
            u,G,f,H,q=self.data(x,z)
            t=(x+z)*self.tail**2
            w=(dot(u,G)+sym(t))*q-(dot(u,H)+sym(t))*f
            u,G,f,H,q=self.data(x,z+sym(d))
            D=self.reflect(self.vals(z+sym(d))[1])
            ut=(x+z+d)*self.tail
            dw=((dot(H,G)+sym(self.tail**2))*q+
               (dot(u,G)+sym(ut*self.tail))*self.basis(z+sym(d))[5]-
               (dot(H,H)+dot(u,D)+sym(self.tail**2+ut*self.dt))*f)
            w+=sym(dw*d)
            req(w>0 or w<0,'root',s,w)
            signs.append(w>0)
        req(signs[0]!=signs[1],'cross',signs)
        a=a+sym(h)
        c=c+sym(h*(r+one/8))
        req(0<a and a<c and c<one/2)
        req(self.basis(a)[4]<0 and self.basis(c)[4]>0,'monotone')
        # The balance derivatives in c and a have opposite signs.
        return a,c
    def prepare(self,a,c):
        self.a=a
        self.c=c
        self.U,G,f,H,q=self.data(a,c)
        self.Ur=self.reflect(self.U)
        self.ut=(a+c).upper()*self.tail
        self.J=dot(self.U,self.U)+sym(self.ut**2)
        self.L=(dot(self.U,H)+sym(self.ut*self.tail))/q
        req(self.J>0 and self.L>0,'J, lambda',self.J,self.L)
        self.sJ=self.J.sqrt()
        # Bounds for ||G''||, |h''| and |f''|.
        self.G2=zero
        self.h2=zero
        for u,(n,p,r,alpha) in zip(self.U,self.modes):
            v=alpha*(n*n*(1+r*r).sqrt()+self.il**2)
            self.G2+=v**2
            self.h2+=abs(u)*v
        tail2=3*self.il**2/(3*A(self.N-1).sqrt())
        self.G2=(self.G2+tail2**2).upper().sqrt()
        self.f2=(k*k+self.il**2).upper()
        self.raw2=(self.h2+self.ut*tail2).upper()
        self.h2=(self.raw2+self.L*self.f2).upper()

    def check(self,eta,n=180):
        Ue=[(a+b)/2 for a,b in zip(self.U,self.Ur)]
        costs=[zero]*5
        coeff=zero
        for side,root,u in [(0,self.a,self.U),(1,self.c,self.Ur)]:
            # Work from the clamp to the middle on each side.
            m=root.mid()
            zmax=zero
            minrise=A(100)
            a=m*A("0.91")
            b=m*A("1.09")
            req(a<root and root<b and b<one/2)
            xs=[(zero,a,n,1),(a,b,n//4,0)]
            t=b
            while True:
                proposed=t*(2 if t is b else A('1.6'))
                last=not proposed<one/2
                t2=one/2 if last else proposed
                req(t2>t)
                xs.append((t,t2,n if t is b else n//5,-1))
                if last:break
                t=t2
            req(t2==one/2)
            for lo,hi,steps,sign in xs:
                delta=(hi-lo)/(2*steps)
                for i in range(steps):
                    t=lo+(2*i+1)*delta
                    G,D,f,df=self.vals(t)
                    d2=delta**2/2
                    dG=norm(D)+self.dt+self.G2*delta
                    f=f+sym(abs(df)*delta+self.f2*d2)
                    dp=dot(u,G)+sym(self.ut*self.tail)
                    dd=dot(u,D)+sym(self.ut*self.dt)
                    raw=dp+sym(abs(dd)*delta+self.raw2*d2)
                    # h = u.G - lambda f
                    h=raw-self.L*f
                    hd=dd-self.L*df+sym(self.h2*delta)
                    normsq=dot(G,G)+self.tail**2
                    z=pos(normsq-dp**2/self.J).sqrt()+dG*delta
                    if sign==0:
                        req(hd<0,'cut derivative',side,t,hd)
                        minrise=minrise.min((-hd).lower())
                        zmax=zmax.max(z.upper())
                    elif i==0 and lo.is_zero():
                        req(hd>0 and dG*self.sJ < 7*hd,'endpoint',side,t,hd,dG*self.sJ)
                    else:
                        req(sign*h>0 and self.sJ*z<7*sign*h,'outside',side,t,h,self.sJ*z)
                    # dual bounds, valid even in cells that straddle a cut
                    e0=dot(Ue,G)+sym(self.ut*self.tail)
                    e1=dot(Ue,D)+sym(self.ut*self.dt)
                    er=e0+sym(abs(e1)*delta+self.h2*d2)
                    costs[0]+=pos(-er-eta*self.L*f)*(2*delta)
                    cf=self.L*f/5
                    correction=cf if h>0 else -cf if h<0 else abs(cf)
                    for j,q in enumerate((one/2,one,2*one,5*one),1):
                        costs[j]+=pos(self.sJ*z-q*abs(h)+(correction if j==1 else zero))*(2*delta)
            coeff+=zmax**2/minrise
        ratios=[v/self.J for v in costs]
        print('A',coeff,'costs',*(float(v.upper()) for v in ratios))
        req(coeff<one*30/100,'small-loss coefficient',coeff)
        for v,w in zip(ratios,(4,46,23,12,5)):
            req(v<w*one/100,'cost',v,w)

def certify(l,rad,N,a,c,h,r,eta,n,lower,upper):
    now=perf_counter()
    l=A(l)+sym(A(rad))
    a,c,h,r,eta=map(A,(a,c,h,r,eta))
    print('testing',l,N)
    seed=Test(l,800)
    a,c=seed.locate(a,c,h,r)
    trial=Test(l,N)
    trial.prepare(a,c)
    print('cuts',a,c,'J',trial.J,'multiplier',trial.L)
    req(trial.J*lower**2<1 and trial.J*upper**2>1,'threshold',trial.J)
    print('threshold',1/trial.sJ)
    trial.check(eta,n)
    print('passed',round(perf_counter()-now,2),'seconds')

if __name__=='__main__':
    if len(argv)==1 or '2' in argv:
        certify('0.2','3e-5',72,'0.13321772670148','0.3207384567445','5e-4','0.221','0.04',150,105,107)
    if len(argv)==1 or '1' in argv:
        certify('1','1e-5',180,'0.01974353250591','0.0382331224708','1e-5','0.106','0',250,481000,483000)
