"""Integer audit. Only Python 3 standard library is required.
Run python elementary.py without optimization, next to centers.json and planes.txt.
"""
import json
from itertools import combinations,permutations
from pathlib import Path

base=Path(__file__).resolve().parent
D=2**160
sites=[
    (-1,-1,0,-2),(3,1,-1,0),(-2,3,3,3),(-3,-2,1,-2),(-3,1,0,2),
    (3,3,-2,-3),(1,-1,0,1),(-2,3,1,1),(0,-1,2,1),(-3,1,-3,-3),(0,-3,-1,2)
]
bounds=[342229264141114291185678805868,342201610970707662612856074848,
        350690877498236033793422152833]
winner=((7,8),(0,3,10),(1,2,9),(4,5,6))   # zero based
def norm2(x,y):return x*x+y*y

def upper(x,case):
    assert len(x)==269 and all(type(v) is int for v in x)
    u,v,a,b,R=x[-5:]
    # G strictly above 3/2 by Gershgorin.
    assert 2*(min(u,v)-abs(a)-abs(b))>3*D and R>0
    assert 10**60*R < (bounds[case]+1)**2*D-10**20*D
    X=[]; Y=[]; E=[]
    for i,site in enumerate(sites):
        row=[tuple(x[24*i+j:24*i+j+2]) for j in range(0,24,2)]
        X.append(row[:4]);Y.append(row[4:])
        err=[]
        for t in (0,1):
            h,k=site[2*t:2*t+2]
            for j,(r,s) in enumerate(row[:4]):
                y,z=row[4+4*t+j]
                err.append((y-h*r+k*s,z-h*s-k*r))
        E.append(err)
    sets=[((0,3,10),(7,8),(1,2,4,5,6,9),(1,2,4,5,6,9)),
          tuple((7,8) if j==1 else (0,1,2,3,4,5,6,9,10) for j in range(4)),winner][case]
    for i in range(11):
        for j in range(4):
            if i not in sets[j]:assert X[i][j]==(0,0)
    for M in [X,Y,[row[:4] for row in E],[row[4:] for row in E]]:
        for i in range(len(M[0])):
            loss=0
            for j in range(len(M[0])):
                r=s=0
                for row in M:
                    h,k=row[i];m,n=row[j]
                    r+=h*m+k*n
                    s+=h*n-k*m
                if M is Y and i%4==j%4:
                    if i==j:r-=D*(u if i<4 else v)
                    else:r-=D*a;s-=D*(b if i<j else -b)
                elif M is not Y and i==j:
                    r-=D*(D if M is X else R)
                loss+=abs(r)+abs(s)
            assert loss*10**42<D*D
    print('case',case,'upper bound',f'0.{bounds[case]+1}')

def scores(plane):
    a,b,c,d,s,t=plane
    assert s>0 and t>0 and s>a
    det=(s-a)*(t-b)-c*c-d*d
    assert det>0
    # Lower score rounded down to an integer in the units of this plane.
    out=[]
    for x,y,u,v in sites:
        A=norm2(x,y);B=norm2(u,v)
        cross=c*(x*u+y*v)-d*(x*v-y*u)
        z=(s*A+t*B)*det-((t-b)*s*s*A+(s-a)*t*t*B+2*s*t*cross)
        out.append(z//det)
    return out
def balanced(planes):
    assert len(planes)==4
    assert all(sum(v)==0 for v in list(zip(*planes))[:4])
    return sum(s+t for a,b,c,d,s,t in planes)

def lower(w):
    # Read a rational set of scalar multipliers for the winning partition.
    def pos(n,i,j,b=0):
        return i*(2*n-i)+(0 if i==j else 2*(j-i)-1+b)
    assert len(w)==112 and all(type(t) is int for t in w)
    planes=[]
    for i in range(4):
        h=[-2*w[16+pos(8,i,i)], -2*w[16+pos(8,i+4,i+4)],
           -w[16+pos(8,i,i+4)], w[16+pos(8,i,i+4,1)]]
        if i==3:h=[-sum(v) for v in list(zip(*planes))[:4]]
        planes.append(h+[2*w[80+pos(4,i,i)],2*w[96+pos(4,i,i)]])
    W=balanced(planes)
    l=sum(min(scores(p)[j] for j in I) for p,I in zip(planes,winner))
    assert l*10**60>W*bounds[2]**2
    print('winning partition lower bound',f'0.{bounds[2]}')

def partitions(sizes,ids=tuple(range(11))):
    if len(sizes)==1:yield (ids,);return
    for p in combinations(ids,sizes[0]):
        for r in partitions(sizes[1:],tuple(i for i in ids if i not in p)):
            if sizes[0]!=sizes[1] or p<r[0]:yield (p,)+r
def separate():
    for a,b,c,d in sites:
        vals=sorted(norm2(c*x-d*y-a*u+b*v, c*y+d*x-a*v-b*u) for x,y,u,v in sites)
        assert vals[3]*125**2 > 8*44**2*(norm2(a,b)+norm2(c,d))
    def mask(group):return sum(1<<i for i in group)
    ps=[tuple(map(mask,p)) for sizes in [(2,2,2,5),(2,2,3,4),(2,3,3,3)]
        for p in partitions(sizes)]
    assert len(ps)==56980
    orders=list(permutations(range(4)))
    for line in (base/'planes.txt').read_text().splitlines():
        nums=list(map(int,line.split()))
        assert len(nums)==24
        modes=[nums[i:i+6] for i in range(0,24,6)]
        threshold=balanced(modes)*44**2
        tables=[]
        for v in modes:
            cc=scores(v)
            t=[max(cc)]
            for u in cc:t+=[min(m,u) for m in t]
            tables.append(t)
        def keep(p):
            return all((a[p[i]]+b[p[j]]+c[p[k]]+d[p[l]])*125**2<=threshold
                       for i,j,k,l in orders)
        a,b,c,d=tables
        ps=[p for p in ps if keep(p)]
    assert ps==[tuple(map(mask,winner))]
    print('singleton supports and all 56,979 other partitions excluded through 0.352')

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Use Python without -O or -OO')
    rows=json.loads((base/'centers.json').read_text())
    assert len(rows)==3
    for i,(x,w) in enumerate(rows):upper(x,i)
    lower(rows[2][1])
    separate()
