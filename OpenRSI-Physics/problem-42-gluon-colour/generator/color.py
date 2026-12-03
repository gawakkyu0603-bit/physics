"""Six-gluon DDM color matrix and the physical NMHV sector reduction."""
from functools import cache, reduce
from fractions import Fraction
from itertools import combinations, permutations
from math import gcd, lcm

LEGS=tuple(range(1,7))
ORDERS=tuple((1,*p,6) for p in permutations((2,3,4,5)))


def commutator_words(word):
    expansion = {word[:1]: 1}
    for leg in word[1:-1]:
        expansion = {**{(*w, leg): c for w,c in expansion.items()},
                     **{(leg, *w): -c for w,c in expansion.items()}}
    return {w + word[-1:]:c for w,c in expansion.items()}


@cache
def loops(a, b):
    start = dict(zip(a, a[1:]+a[:1]))
    end = dict(zip(b, b[-1:]+b[:-1]))
    f = {i:start[end[i]] for i in a}
    available = set(a)
    count = 0
    while available:
        i = next(iter(available)); count += 1
        while i in available:
            available.remove(i); i = f[i]
    return count


@cache
def colour_entry(permutation):
    left, right = map(commutator_words, (ORDERS[0], (1,*permutation,6)))
    return sum(e*f*3**loops(a,b) for a,e in left.items() for b,f in right.items())


def colour_matrix():
    def relative(a,b):
        d = dict(zip(a,LEGS))
        return tuple(d[x] for x in b[1:-1])
    return [[colour_entry(relative(a,b)) for b in ORDERS] for a in ORDERS]


def transfer(c,sq,basis,omit):
    weights=[]
    for word in basis:
        a,b,d=word[1:4]
        first=sq(1,a)
        second=c.plus(sq(1,b),sq(a,b))
        third=c.plus(sq(1,d),c.plus(sq(a,d),sq(b,d)))
        weights.append(c.chain((first,second,third)))
    def det(a,b):return c.sub(c.mul(a[0],b[1]),c.mul(a[1],b[0]))
    u,v=omit
    D=det(weights[u],weights[v])
    chosen=tuple(i for i in range(6) if i not in omit)
    out={}
    for i in chosen:
        out[i]=(c.div(det(weights[v],weights[i]),D),c.div(det(weights[i],weights[u]),D))
    return chosen,out


def fourier(c,cols,matrix,orders,joined=False):
    group=((2,3,4,5),(3,2,5,4),(4,5,2,3),(5,4,3,2))
    reps=set(w[1:5] for w in orders);parts=[];lookup={w[1:5]:i for i,w in enumerate(orders)}
    while reps:
        w=min(reps); orbit=[tuple(g[i-2] for i in w) for g in group]
        reps.difference_update(orbit);parts.append([lookup[s] for s in orbit])
    fs=[]
    for part in parts:
        for signs in ((1,1,1,1),(1,-1,1,-1),(1,1,-1,-1),(1,-1,-1,1)):
            fs.append(dict(zip(part,signs)))
    def walsh(vec):
        w=[]
        for part in parts:
            x,y,z,t=[vec[i] for i in part]
            a,b=c.add(x,y),c.sub(x,y)
            d,e=c.add(z,t),c.sub(z,t)
            w.extend([c.add(a,d),c.add(b,e),c.sub(a,d),c.sub(b,e)])
        return w
    X=[walsh(v) for v in cols]
    B=[[Fraction(sum(s*t*matrix[i][j] for i,s in u.items() for j,t in v.items()),432*16)
        for v in fs] for u in fs]
    blocks=[];remaining=set(range(24))
    while remaining:
        found={min(remaining)}
        while True:
            bigger=found|{j for i in found for j in remaining if B[i][j]}
            if bigger==found:break
            found=bigger
        remaining-=found;blocks.append(sorted(found))

    def lin(row,vals):
        groups={}
        for a,x in zip(row,vals):
            if a and x!='0':groups.setdefault(abs(a),[[],[]])[int(a<0)].append(x)
        return c.total(c.mul(str(k),c.sub(c.total(plus),c.total(minus)))
                       for k,(plus,minus) in groups.items())
    # Extract a sum of squares with rational LDL elimination and primitive integer rows.
    L=[];D=[]
    for block in blocks:
        active=list(block)
        while active:
            def cost(i):
                r=[B[i][j]/B[i][i] for j in active]
                return (sum(a!=0 for a in r),sum(a.denominator>1 for a in r),
                        sum(a.denominator+a.numerator.bit_length() for a in r))
            i=min(active,key=cost)
            v=[B[i][j] for j in active];common=reduce(lcm,[a.denominator for a in v],1)
            v=[int(a*common) for a in v];h=reduce(gcd,v);v=[x//h for x in v]
            d=B[i][i]/v[active.index(i)]**2
            col=[lin(v,[x[k] for k in active]) for x in X]
            L.append(col);D.append(d)
            for j,k in combinations(active,2):
                B[k][j]=B[j][k]=B[j][k]-d*v[active.index(j)]*v[active.index(k)]
            for j,x in zip(active,v):B[j][j]-=d*x*x
            active.remove(i)

    metric={}
    for i in range(len(cols)):
        for j in range(i,len(cols)):
            terms={}
            for d,components in zip(D,L):
                terms.setdefault(d,[]).append(c.mul(components[i],components[j]))
            metric[i,j]=c.total(c.mul(str(d*(1 if i==j else 2)),c.total(xs)) for d,xs in terms.items())
    return metric


def reduced_metric(c,sij,matrix,orders,basis,seed):
    @cache
    def insertion(v,path):
        cumulative=sij(1,v)
        terms=[]
        for i in range(len(path)+1):
            if i:cumulative=c.add(cumulative,sij(v,path[i-1]))
            terms.append((cumulative,(1,*path[:i],v,*path[i:],6)))
        terms[-1]=(c.neg(sij(v,6)),terms[-1][1])
        return terms

    @cache
    def coeff(word,term):
        pos=word.index(5)
        if pos==4:
            return seed[basis.index(word),term]
        if pos==3:
            moving=word[-2]; others=word[1:-2]
            known=c.total(c.mul(a,coeff(w,term)) for a,w in insertion(moving,others)[:-1])
            return c.div(known,sij(moving,6))
        if pos==2:
            lead,_,i,j=word[1:5]
            def known(m,f):
                return c.total(c.mul(a,coeff(w,term)) for a,w in insertion(m,(lead,5,f))[:2])
            p,q,t=sij(j,6),sij(i,6),sij(i,j)
            top=c.sub(c.mul(c.add(p,t),known(i,j)),c.mul(q,known(j,i)))
            return c.div(top,c.mul(t,c.add(t,c.add(p,q))))
        others=word[2:-1]
        known=c.total(c.mul(a,coeff(w,term)) for a,w in insertion(5,others)[1:])
        return c.div(known,c.neg(sij(1,5)))

    # Constant color coefficients share an overall 432; the generator restores it once.
    cols=[[coeff(w,b) for w in orders] for b in range(4)]
    return fourier(c,cols,matrix,orders,joined=True)
