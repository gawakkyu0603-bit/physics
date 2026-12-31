"""Three-cut cases of the finite comparison. Requires finite.py and python-flint 0.9."""
from pathlib import Path
from sys import path
path.insert(0,str(Path(__file__).resolve().parent))
from flint import arb_mat,arb as A
from finite import Test, one, zero, sym, dot, k, req, norm, pos, frequency

class Detached(Test):
    def __init__(self,l,N):
        self.l=l
        self.il=1/l
        self.N=N
        self.e=(-self.il).exp()
        self.l0=l.mid()
        self.e0=(-1/self.l0).exp()
        self.modes=[]
        req(l>A('0.075') and N>=80)
        self.tail=3*self.il**2/(27*(5*A(N-1)**5).sqrt())
        self.dt=3*self.il**2/(9*(3*A(N-1)**3).sqrt())
        for j in range(3,N+1):
            n=frequency(j)
            p=(-1)**j
            r=(p-1)/n
            alpha=n/((n*n-k*k)*(1+(l*n)**2))
            self.modes.append((n,p,r,alpha))
    def basis(self,t):
        x=(-self.il*t).exp()
        y=(self.il*(t-1)).exp()
        P=(x+y)/(1+self.e)
        M=(x-y)/(1-self.e)
        f=P-(k*t).cos()
        dP=(y-x)*self.il/(1+self.e)
        dM=(-x-y)*self.il/(1-self.e)
        return P,M,dP,dM,f,dP+k*(k*t).sin()
    def coefficients(self,v):
        G=[self.vals(t)[0] for t in v[:3]]
        I=[self.ints(t.mid()) for t in v[:3]]
        return [a-b+c+sym(abs(i)*v[0].rad()+abs(j)*v[1].rad()+abs(k1)*v[2].rad())
                for (a,b,c),(i,j,k1) in zip(zip(*I),zip(*G))]
    def locate(self,v,radii):
        box=[x+sym(r) for x,r in zip(v,radii)]
        U=self.coefficients(v)
        X=self.coefficients(box)
        ys=[self.vals(t) for t in box[:3]]
        F=[]
        Jac=[]
        signs=[1,-1,1]
        for i,(G,Gd,f,df) in enumerate(ys):
            g,_,b,_=self.vals(v[i])
            F.append([dot(U,g)-v[3]*b+sym(self.tail**2)])
            row=[s*(dot(G,gs[0])+sym(self.tail**2)) for s,gs in zip(signs,ys)]
            row[i]+=dot(X,Gd)-box[3]*df+sym(self.tail*self.dt)
            Jac.append(row+[-f])
        F.append([sum(s*self.balance(t) for s,t in zip(signs,v))])
        Jac.append([s*g[2] for s,g in zip(signs,ys)]+[zero])
        J=arb_mat(Jac)
        R=arb_mat([[a.mid() for a in row] for row in Jac]).inv()
        eye=arb_mat([[int(i==j) for j in range(4)] for i in range(4)])
        err=(eye-R*J)*arb_mat([[sym(r)] for r in radii])-R*arb_mat(F)
        for i,r in enumerate(radii):
            req(abs(err[i,0])<r,'inclusion',i,err[i,0],r)
        req(0<box[0] and box[0]<box[1] and box[1]<box[2] and box[2]<1)
        self.U=self.coefficients(box)
        self.L=box[3]
        self.J=dot(self.U,self.U)+sym(self.tail**2)
        self.sJ=self.J.sqrt()
        # Uniform second-derivative bounds, including omitted tail.
        a=[al*(n*n*(1+r*r).sqrt()+self.il**2) for n,p,r,al in self.modes]
        tail2=self.il**2/A(self.N-1).sqrt()
        self.G2=(norm(a)+tail2).upper()
        self.raw2=(dot(list(map(abs,self.U)),a)+self.tail*tail2).upper()
        self.f2=(k*k+self.il**2).upper()
        self.h2=(self.raw2+abs(self.L)*self.f2).upper()
        self.cuts=box[:3]
        print("cuts",self.cuts,"threshold",1/self.sJ)
    def check(self,eta,n):
        costs=[zero]*5
        coeff=zero
        Ue=[(a+b)/2 for a,b in zip(self.U,self.reflect(self.U))]
        endpoints=[zero]
        for i,cut in enumerate(self.cuts):
            d=A('0.011') if i!=2 else A('0.008')
            req(cut.mid()-d<cut and cut<cut.mid()+d)
            endpoints.extend((cut.mid()-d,cut.mid()+d))
        endpoints.append(one)
        for j,(lo,hi) in enumerate(zip(endpoints,endpoints[1:])):
            req(lo<hi)
            steps=n if j%2==0 else n//6
            delta=(hi-lo)/(2*steps)
            Z=zero
            slope=A(100)
            sign=(-1)**(j//2)
            for i in range(steps):
                t=lo+(2*i+1)*delta
                G,D,f,df=self.vals(t)
                d2=delta**2/2
                dG=norm(D)+self.dt+self.G2*delta
                dp=dot(self.U,G)+sym(self.tail**2)
                dd=dot(self.U,D)+sym(self.tail*self.dt)
                h=dp-self.L*f+sym(abs(dd-self.L*df)*delta+self.h2*d2)
                f=f+sym(abs(df)*delta+self.f2*d2)
                hd=dd-self.L*df+sym(self.h2*delta)
                z=pos(dot(G,G)+self.tail**2-dp**2/self.J).sqrt()+dG*delta
                if j%2:
                    req(sign*hd<0,'slope',t,hd)
                    slope=slope.min((-sign*hd).lower())
                    Z=Z.max(z.upper())
                elif (i==0 and j==0) or (i==steps-1 and j==6):
                    req(hd>0 and dG*self.sJ<7*hd,'clamp',t,hd)
                else:
                    req(sign*h>0 and self.sJ*z<7*sign*h,'outside',t,h,self.sJ*z)
                er=(dot(Ue,G)+sym(self.tail**2)
                    +sym((abs(dot(Ue,D))+self.tail*self.dt)*delta+self.raw2*d2))
                costs[0]+=pos(-er-eta*self.L*f)*(2*delta)
                cf=self.L*f/5
                correction=cf if h>0 else -cf if h<0 else abs(cf)
                for i1,q in enumerate((one/2,one,2*one,5*one),1):
                    costs[i1]+=pos(self.sJ*z-q*abs(h)+(correction if i1==1 else zero))*(2*delta)
            if j%2:coeff+=Z**2/slope
        ratios=[v/self.J for v in costs]
        print('A',coeff,'costs',*(float(v.upper()) for v in ratios))
        req(coeff<one*30/100,'coefficient',coeff)
        for v,w in zip(ratios,(4,46,23,12,5)):
            req(v<w*one/100,'cost',v,w)

def run(length,rad,v,eta,steps=200):
    test=Detached(A(length)+sym(A(rad)),108)
    test.locate(list(map(A,v)),list(map(A,['0.0001','0.0001','0.0001','0.000005'])))
    test.check(A(eta),steps)
    return test
if __name__=='__main__':
    x=run('0.08','1e-5',['0.15798880631','0.54801116062','0.90880052474','0.00197212781'],'0.15')
    req(27<1/x.sJ and 1/x.sJ<28)
    x=run('0.1','1e-5',['0.15297108485','0.56268447761','0.93831034072','0.00184137154'],'0.13')
    req(33<1/x.sJ and 1/x.sJ<34)
    x=run('0.12','5e-6',['0.14827972106','0.58053747112','0.97427351189','0.00167567544'],'0.10')
    req(41<1/x.sJ and 1/x.sJ<42)
    print("PASS")
