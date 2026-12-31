"""Alternative coefficient and direction checks for the exponent band.
Run python -I -B band_audit.py path/to/band.py with audit.py beside this script.
"""
from collections import Counter
from itertools import product
from math import factorial
from pathlib import Path
import runpy
import sys
from flint import arb as A, ctx

support = runpy.run_path(str(Path(__file__).with_name("audit.py")))
need, dot, wedge, sub, rot90, scale = (support[n] for n in
                                       ("need","dot","wedge","sub","rot90","scale"))
det, dyadic = support['det'], support['dyadic']


def coefficients(z, slope, p, n):
    # Individual powers before multiplication, computed by closed-form derivatives.
    logz = z.log()
    c = [z**(-p)*(-logz)**j/factorial(j) for j in range(n+1)]
    dc = [-(p*c[j]+(c[j-1] if j else 0))*slope/z for j in range(n+1)]
    c[0] -= 1
    return c, dc


def direct(r,t,sign,dr,dt,p,n):
    # Solve the defining circles and implicitly differentiate both of them.
    y,x = (t*A.pi()).sin_cos()
    a,b,c,d,e = support["chart"](r,t)
    if sign==-1:
        e = sub((x,y),e)  # b+c=(x,y).
    da,db=(-dr/2,A(0)),(dr/2,A(0))
    dc=(da[0]-y*A.pi()*dt,x*A.pi()*dt)
    dd=(A(0),-r*dr/(4*d[1]))
    g,h=sub(e,b),sub(e,c)
    de=scale(sub(scale(rot90(g),dot(h,dc)),scale(rot90(h),dot(g,db))),1/wedge(g,h))
    P=(a,b,c,d,e)
    V=(da,db,dc,dd,de)
    E=[sub(P[(i+1)%5],P[i]) for i in range(5)]
    dE=[sub(V[(i+1)%5],V[i]) for i in range(5)]
    C=[]
    for z,dz in zip(E,dE):
        m=dot(z,z).sqrt()
        C.append(coefficients(m,dot(z,dz)/m,p,n))
    # Assemble the unscaled line system for each coefficient separately.
    L=[(wedge(u,v),*v) for u,v in zip(P,E)]
    dL=[(wedge(du,v)+wedge(u,dv),*dv) for u,v,du,dv in zip(P,E,V,dE)]
    for k in range(n+1):
        mat=[]
        dmat=[]
        for i in range(5):
            f,df=C[i-1]
            g,dg=C[(i+1)%5]
            u,v=(i+2)%5,(i+3)%5
            den=wedge(E[u],E[v])
            dden=wedge(dE[u],E[v])+wedge(E[u],dE[v])
            w=sum(f[j]*g[k-j] for j in range(k+1))/den
            dw=(sum(df[j]*g[k-j]+f[j]*dg[k-j] for j in range(k+1))-dden*w)/den
            mat.append((*L[i],w))
            dmat.append((*dL[i],dw))
        for j in (2,3):
            ind=[0,1,4,j]
            val=det([mat[i] for i in ind])
            der=sum(det([dmat[i] if i==q else mat[i] for i in ind]) for q in ind)
            # Divide by determinant of the first three incidence rows.
            D=[(*L[i],A(0)) for i in ind[:3]]+[(A(0),A(0),A(0),A(1))]
            dD=[(*dL[i],A(0)) for i in ind[:3]]
            b0=det(D)
            b1=sum(det([dD[i] if i==q else D[i] for i in range(4)]) for q in range(3))
            yield k,j-2,val/b0,(der-b1*val/b0)/b0


def probe(mod):
    AD = mod["AD"]
    z,o=A(0),A(1)
    total=0
    for r0,t0 in [(524267901,-97228651),(618033989,200000000),
                   (1618033989,-400000000),(850000000,110000000),
                   (1030000000,-300000000),(310000000,70000000)]:
        r,t = A(r0)/10**9,A(t0)/10**9
        Y,X=(t*A.pi()).sin_cos()
        a1=(1+r*r-2*r*X).sqrt()
        for sign in (-1,1):
            for dr,dt in [(z,o),(o,z),(o,-(1+(a1-X)/r)/(A.pi()*Y))]:
                R=AD(r,r,dr,z)
                if dr==1 and dt!=0:
                    a=AD(a1,a1,-o,z)
                    x=(1+R*R-a*a)/(2*R)
                    b=(1-x*x).sqrt()
                    y=b if Y>0 else -b
                else:
                    T=AD(t,t,dt,z)
                    y,x=(T*A.pi()).sin_cos()
                    a=(1+R*R-2*R*x).sqrt()
                pol=list(mod['series'](R,x,y,a,sign))
                for k,j,v,dv in direct(r,t,sign,dr,dt,mod['M'],mod['N']):
                    coeff=pol[k][j]
                    need(v.overlaps(coeff.u) and v.overlaps(coeff.v) and dv.overlaps(coeff.dr))
                    total+=1
    print("comparisons of coefficients and their directional derivatives",total)


def replay(mod):
    c=Counter()
    maxdepth=0
    for s in (-1,1):
        stack=[(0,0,0)]
        mass=0
        while stack:
            i,j,d=stack.pop()
            r,t=dyadic(i,j,d)
            tag=mod['test'](r,t,s)
            c[tag]+=1
            maxdepth=max(maxdepth,d)
            if tag=='maybe':
                need(d<35)
                stack.extend((2*i+a,2*j+b,d+1) for a,b in product((0,1),repeat=2))
            else:
                need(tag in ('r1','r4','r23','sign1','sign','det','jet','multi'))
                mass+=4**(35-d)
        need(mass==4**35)
    print("direct endpoint replay",sum(c.values()),"maximum depth",maxdepth)
    print(sorted(c.items()))


def main():
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/"pentagon"/"band.py"
    mod=runpy.run_path(str(path))
    ctx.prec=127
    mod["test"].__globals__["p"]=A.pi()
    probe(mod)
    replay(mod)
    print("PASS")


if __name__=="__main__":
    main()

