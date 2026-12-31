"""Independent normalized Fock checks of the higher-cutoff phase extension.
Uses only Python 3.9+ standard library. Run python -I -B check.py.
"""
from math import comb, isqrt
from itertools import combinations_with_replacement

if not __debug__:
    raise RuntimeError("Enable assertions for the exact checks.")

p, D, w = 4324321, 360360, 4039866
assert all(p % a for a in range(2, isqrt(p)+1))
assert D == 2**3 * 3**2 * 5 * 7 * 11 * 13
assert pow(w,D,p) == 1
assert all(pow(w,D//q,p) != 1 for q in (2,3,5,7,11,13))

def words(m,n):
    if m == 0:
        yield ()
        return
    for k in range(n+1):
        for tail in words(m-1,n-k):
            yield (k,) + tail

def generators(m,I):
    yield [(1,())]
    for i in range(1,m+1):
        yield [(1,(-i,i))]
        for j in range(1,i):
            for a in (1,I):
                yield [(a,(-i,j)),(pow(a,-1,p),(-j,i))]
        for a in (1,I):
            yield [(a,(i,)),(pow(a,-1,p),(-i,))]
            for j in range(1,i+1):
                yield [(a,(i,j)),(pow(a,-1,p),(-j,-i))]

def check(m,L,order,scale=(1,0,1),complex_passive=False):
    inputs = list(words(m,L))
    J = len(inputs)
    assert J == comb(m+L,L) and D%order == 0
    columns = [dict() for _ in range(m*m if complex_passive else 2*m*m+3*m+1)]
    for s in ((1,) if complex_passive else (1,-1)):
        def root(n):
            return pow(w,s*(D//n),p)
        def twice_cos(n):
            return (root(n)+pow(root(n),-1,p))%p
        a,b = twice_cos(8),twice_cos(12)
        sq = [0,1,a,b,2,(1+2*twice_cos(5))%p,a*b%p]
        assert all(x*x%p == k for k,x in enumerate(sq))
        basis = ([[(1,(-i,j))] for i in range(1,m+1) for j in range(1,m+1)]
                 if complex_passive else list(generators(m,root(4))))
        re,im,den=scale
        z=root(order)*(re+root(4)*im)*pow(den,-1,p)%p
        assert z!=0
        assert len(columns) == len(basis)
        for col,terms in zip(columns,basis):
            for t,occ in enumerate(inputs,1):
                if complex_passive and sum(occ)>3:
                    continue
                for coef,ops in terms:
                    a = coef*pow(z,t,p)%p
                    out = list(occ)
                    for op in ops:
                        k = abs(op)-1
                        a = a*sq[out[k]+int(op>0)]%p
                        if not a:
                            break
                        out[k] += 1 if op>0 else -1
                    if a:
                        key = (s,tuple(out))
                        col[key] = (col.get(key,0)+a)%p
    pivots = {}
    for x in columns:
        while x:
            key = min(x)
            if not x[key]:
                del x[key]
            elif key not in pivots:
                r = pow(x[key],-1,p)
                pivots[key] = {k:a*r%p for k,a in x.items() if a}
                break
            else:
                r = x[key]
                for k,a in pivots[key].items():
                    x[k] = (x.get(k,0)-a*r)%p
    return len(pivots)


def independent_index_check():
    count=0
    for m in range(1,9):
        for L in range(3,9):
            # Different enumeration from the one used for the matrices.
            basis=sorted(tuple(indices.count(j) for j in range(m)) for n in range(L+1)
                         for indices in combinations_with_replacement(range(m),n))
            assert len(basis)==comb(m+L,L)
            for index,n in enumerate(basis):
                if sum(n)>3:
                    continue
                labels=sorted((m-j for j,z in enumerate(n) for _ in range(z)), reverse=True)
                raw=sum(comb(k+L-r-1,L-r) for r,k in enumerate(labels))
                assert index==raw
                reduced=raw-sum(comb(k+L-2,L-1) for k in labels)
                v=comb(labels[0]+L-2,L) if labels else 0
                w=-comb(labels[-1]+L-3,L-1) if len(labels)==3 else 0
                assert reduced==v+w
                count+=1
    print("one-, two-, three-photon and vacuum indices:",count,"in 48 complete lists")

if __name__=="__main__":
    independent_index_check()
    count=0
    for L in (3,4):
        for m in range(1,7):
            target=2*m*m+3*m+1
            orders=(1,2,3,4,5,8,12,24)
            ranks=[check(m,L,r) for r in orders]
            assert ranks==[target]*len(orders)
            print("L",L,"m",m,"rank",target,"all eight orders")
            count+=len(orders)
    print("full rank cases:",count)
    for scale in [(2,0,1),(1,0,2),(1,1,1)]:
        for L in (3,4):
            for m in range(1,5):
                assert check(m,L,1,scale)==2*m*m+3*m+1
    print("full rank off the unit circle:",24)
    count=0
    for scale in [(1,0,1),(2,0,1),(1,1,1)]:
        for L in (3,4,5):
            for m in range(1,7):
                assert check(m,L,1,scale,True)==m*m
                count+=1
    print("complex passive rank m^2 from degrees 1-3:",count)
    for m in range(1,7):
        target=2*m*m+3*m+1
        loss=(m-1)*(m-2)//2
        measured=check(m,2,1)
        assert measured==target-loss
        print("L 2, phase 1, m",m,"observed rank loss",target-measured)
    print("PASS")
