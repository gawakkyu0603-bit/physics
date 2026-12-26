"""Exact rational estimates and all-target certificates for PC-90995."""
from fractions import Fraction as Q
from functools import cache
from math import factorial

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def constants():
    t = Q(1,10**7)
    p = [1] + [2*factorial(k)*5**k for k in (1,2,3)]
    for k, bound in enumerate((2,14,160,2400)):
        assert Q(6,5)*p[k] + k*p[k-1] <= bound
    assert factorial(8)*2**8*t**2 < 1
    assert 28*t + 2 < Q(10**7,72)
    assert 28+480+2400*t+2+3*(14*t+160*t*t)+3*14*t < 1000
    assert (1-t)**2*(1-2*t)**2 > Q(1,2)
    assert 1+1/(1-t)+4/(1-t) < 11
    assert Q(10**7,144) > 11070
    print("Separated-spectrum estimates OK. Convexity margin / (delta S) >=",Q(10**7,144)-11070)


# All logs are enclosed using exact rational series remainders.
SCALE = 10**32


def short_log(u):
    x = (u-1)/(u+1)
    assert 0 <= x <= Q(1,3)
    lo = 2*sum(x**j/j for j in range(1,81,2))
    return lo, lo + 2*x**81/(81*(1-x*x))


@cache
def log_int(u):
    e = u.bit_length()-1
    a,b = short_log(Q(u,2**e))
    c,d = short_log(Q(2))
    return (a+e*c)*SCALE//1, -(-(b+e*d)*SCALE//1)


def certificate(rates, strengths, limit=15):
    n=len(rates)
    assert len(strengths)==n>=3 and min(strengths)>0
    assert min(rates)>0 and rates==sorted(set(rates))
    weights=[Q(1,5)]+[Q(x,sum(strengths)) for x in strengths]
    lam=[0]+rates
    # Noncumulative modal basis with baseline atom 0.
    def vec(i):
        return weights[1:] if i==0 else [Q(int(j==i)) for j in range(1,n+1)]
    points=list(map(vec,range(n+1)))
    # Raw kernel (minus log). Each entry in these matrices is scaled by SCALE.
    def gram(i,j):
        terms=[(x*y, log_int(a+b)) for x,a in zip(points[i],rates)
               for y,b in zip(points[j],rates) if x*y]
        return tuple(-sum(x*bound[k] for x,bound in terms) for k in (1,0))
    G=[[gram(i,j) for i in range(n+1)] for j in range(n+1)]
    pairs=[(lam[i]+lam[j],i,j,weights[i]*weights[j])
           for i in range(n+1) for j in range(n+1)]
    sums=sorted({s for s,i,j,q in pairs},reverse=True)
    # Endpoint values omitting the common target norm and multiplying by D(target).
    rows=[]
    for t in sums:
        total=sum(q for s,i,j,q in pairs)
        row=[]
        for k,weight in enumerate(weights):
            row.append(tuple(weight*sum(q*(G[i][j][b]-G[i][k][1-b]-G[j][k][1-b])
                           for s,i,j,q in pairs)/total for b in range(2)))
        rows.append(row)
        pairs=[(s,i,j,q*(t-s)) for s,i,j,q in pairs if s<t]
    coeffs=[[(int((x[0]-y[1])//1),int(-((y[0]-x[1])//1)))
             for x,y in zip(b,a)] for a,b in zip(rows,rows[1:])]

    def max_changes(i,depth):
        # Homogenize to the largest degree to avoid division on dyadic boxes.
        lo_powers=[(i**k) << (depth*(max(lam)-k)) for k in lam]
        hi_powers=[((i+1)**k) << (depth*(max(lam)-k)) for k in lam]
        # First derivative is negative at w=0. Last difference is positive.
        signs=[-1]
        for row in coeffs[1:-1]:
            lo=sum(a*(x if a>=0 else y) for (a,b),x,y in zip(row,lo_powers,hi_powers))
            hi=sum(b*(y if b>=0 else x) for (a,b),x,y in zip(row,lo_powers,hi_powers))
            assert lo<=hi
            signs.append(1 if lo>0 else -1 if hi<0 else 0)
        signs.append(1)
        pos,neg=-100000,0
        for s in signs[1:]:
            pos,neg=(max(pos,neg+1) if s>=0 else -100000,
                     max(neg,pos+1) if s<=0 else -100000)
        return max(pos,neg)

    def cover(i,depth):
        v=max_changes(i,depth)
        if v<=5 or depth>=limit:
            return 1,depth,v
        a,b,c=cover(i*2,depth+1)
        d,e,f=cover(i*2+1,depth+1)
        return a+d,max(b,e),max(c,f)

    cells,depth,v=cover(0,0)
    print("rates",rates,"weights proportional to",strengths,
          "pair sums",len(sums),"cells",cells,"depth",depth,"sign changes <=",v)
    assert v <= 5 <= 2*n-1


constants()
certificate([1,14,100],[2,69,129])
certificate([1,14,100,400],[2,69,129,23])
certificate([1,3,9,27,81],[1]*5)
certificate([1,3,9,27,81,243,729],[1]*7)
certificate([1,4,16,64,256,1024],[4,3,7,1,4,2])
