"""Additional dyadic coverage and independent local determinant checks.
Usage: python -I -B audit.py [path/to/check.py], with python-flint installed.
"""
from pathlib import Path
from itertools import permutations, product
from collections import Counter
import runpy
import sys
from flint import arb as A, ctx


def need(condition):
    if not condition:
        raise ArithmeticError("audit check failed")


def add(p, q):
    return p[0]+q[0], p[1]+q[1]


def sub(p, q):
    return p[0]-q[0], p[1]-q[1]


def dot(p, q):
    return p[0]*q[0] + p[1]*q[1]


def wedge(p, q):
    return p[0]*q[1] - p[1]*q[0]


def rot90(p):
    return -p[1], p[0]


def scale(p, a):
    return p[0]*a, p[1]*a


def patch(k):
    a, b = ((524267901,-97228651),(618033989,200000000),(1618033989,-400000000))[k]
    return A(a,100)/10**9, A(b,100)/10**9


def chart(r, t):
    y, x = (A.pi()*t).sin_cos()
    h = (1-r*r/4).sqrt()
    p0 = (-r/2, A(0))
    p1 = (r/2, A(0))
    p2 = add(p0, (x,y))
    p3 = (A(0), h)
    e = sub(p2,p1)
    f = (1/dot(e,e)-A(1)/4).sqrt()
    p4 = add(p1, add(scale(e,A(1)/2),scale(rot90(e),f)))
    return p0, p1, p2, p3, p4


def independent_patch(r, t):
    for i in range(3):
        R,T = patch(i)
        if not (R.contains(r) and T.contains(t)):
            continue
        a,b,c,d,e = chart(r,t)
        # Normalize the relabeling c,b,a,e,d. Its new first edge is b-c.
        u = sub(b,c)
        if not wedge(u,sub(e,c)) < 0:
            continue
        if not wedge(sub(a,b),sub(d,b)) < 0:
            continue
        q = sub(a,c)
        x = dot(u,q)
        if x>0:
            new_t = (-wedge(u,q)/x).atan()/A.pi()
            if R.contains(dot(u,u).sqrt()) and T.contains(new_t):
                return 'patch'+str(i)
    return None


def tangent_rows(r, t, dr, dt, exponent):
    # Direct shape derivative of the unscaled four-column incidence matrix.
    pts = chart(r,t)
    a,b,c,d,e = pts
    u = sub(c,a)
    da, db = (-dr/2,A(0)), (dr/2,A(0))
    dc = add(da, scale(rot90(u), A.pi()*dt))
    dd = A(0), -r*dr/(4*d[1])
    # de follows by differentiating the two circle equations for e.
    s, w = sub(e,b), sub(e,c)
    h = wedge(s,w)
    need(h>0 or h<0)
    de = scale(sub(scale(rot90(s),dot(w,dc)),scale(rot90(w),dot(s,db))),1/h)
    speed = da, db, dc, dd, de
    E = [sub(pts[i],pts[i-1]) for i in range(1,5)] + [sub(a,e)]
    dE = [sub(speed[i],speed[i-1]) for i in range(1,5)] + [sub(da,de)]
    D = [wedge(E[i],E[(i+1)%5]) for i in range(5)]
    dD = [wedge(dE[i],E[(i+1)%5])+wedge(E[i],dE[(i+1)%5]) for i in range(5)]
    d = [dot(v,v)**(-exponent/2)-1 for v in E]
    deriv = [-exponent*(z+1)*dot(v,dv)/dot(v,v) for v,dv,z in zip(E,dE,d)]
    mat, dmat = [], []
    for i in range(5):
        j,k = (i+1)%5, (i+2)%5
        need(D[k]>0 or D[k]<0)
        g = d[i-1]*d[j]/D[k]
        dg = (deriv[i-1]*d[j]+d[i-1]*deriv[j]-g*dD[k])/D[k]
        mat.append((wedge(pts[i],E[i]),*E[i],g))
        dmat.append((wedge(speed[i],E[i])+wedge(pts[i],dE[i]),*dE[i],dg))
    return mat, dmat


def det(rows):
    total = A(0)
    for p in permutations(range(4)):
        sign = (-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))
        term = A(sign)
        for row,j in zip(rows,p):
            term *= row[j]
        total += term
    return total


def partial(r,t,dr,dt,exponent):
    mat,dmat = tangent_rows(r,t,dr,dt,exponent)
    out = []
    for j in (2,3):
        indices = [0,1,4,j]
        out.append(sum(det([dmat[i] if i==k else mat[i] for i in indices]) for k in indices))
    return out


def local(k, exponent):
    r,t = patch(k)
    dr = partial(r,t,A(1),A(0),exponent)
    dt = partial(r,t,A(0),A(1),exponent)
    delta = wedge(dr,dt)
    print("direct 4-row determinants, patch",k,delta)
    need(delta>0 or delta<0)


def dyadic(i,j,d):
    def hull(x,y):
        w = x.union(y)
        need(w.contains(x) and w.contains(y))
        return w
    return hull(A(13*i)/(8<<d),A(13*(i+1))/(8<<d)), hull(A(2*j)/(1<<d)-1,A(2*(j+1))/(1<<d)-1)


def visit(exclude):
    count = Counter()
    maxdepth = 0
    for sign in (1,-1):
        todo=[(0,0,0)]
        mass=0
        while todo:
            i,j,d=todo.pop()
            r,t = dyadic(i,j,d)
            tag = exclude(r,t,sign)
            if tag=='maybe' and d>=17 and sign==1:
                tag = independent_patch(r,t) or 'maybe'
            if tag=='maybe':
                need(d<35)
                todo.extend((i*2+x,j*2+y,d+1) for x,y in product((0,1), repeat=2))
            else:
                need(tag in {'r1','r4','r23','sign','sign1','ad','patch0','patch1','patch2'}
                     or tag in {'det'+str(k) for k in range(5)})
                mass += 4**(35-d)
            count[tag]+=1
            maxdepth = max(maxdepth,d)
        need(mass==4**35)
    print("replay cells",sum(count.values()),"depth",maxdepth,"subdivided",count['maybe'])
    print("independently accepted local cells", [count['patch'+str(i)] for i in range(3)])


def main():
    path = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/"pentagon"/"check.py"
    mod = runpy.run_path(str(path))
    ctx.prec = 127
    for i in range(3):
        local(i,A(3))
    test = mod["test"]
    test.__globals__["p"] = A.pi()
    visit(test)
    print("PASS")


if __name__=="__main__":
    main()

