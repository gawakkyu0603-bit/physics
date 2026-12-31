"""Independent consistency checks. Python 3 with NumPy."""
from fractions import Fraction as F
from itertools import product, permutations
from collections import Counter
import numpy as np


def check(p):
    if not p:
        raise ArithmeticError("independent check failed")


def fourth():
    # For the Wick pairing pi impose index identifications explicitly.
    count = Counter()
    for pi in permutations(range(4)):
        classes = [{i} for i in range(12)]
        for i in range(4):
            for a, b in [(i, (pi[i]+1) % 4),
                         (4+(i+1) % 4, 4+pi[i]), (8+i, 8+pi[i])]:
                p = next(q for q in classes if a in q)
                q = next(q for q in classes if b in q)
                if p != q:
                    classes.remove(q)
                    p.update(q)
        r = sum(min(c) >= 8 for c in classes)
        d = len(classes)-r
        check(d+max(0,r-2) <= 6)
        count[r, d] += 1
    print("Fourth moment exponents (r,d), multiplicities", sorted(count.items()))
    e_low, e_high = F(27,10), F(11,4)
    bound = (F(5,6))**9+(2/e_low)**9+F(1,4)+(17**6/e_low**50)**3
    check(e_high/4 < F(5,6)**2 and bound < 1)
    check(8**2*96 < 80**2 and 160*(6+256) < 42000)


def convention():
    n = 0
    for d, s, j in product(range(3,31), range(2,31), range(101)):
        t=F(j,200)
        p=max(0,(s*t-1)/(s-t))
        q=max(0,t-F(1,s))
        check(0 <= q <= p <= t and p <= F(4,3)*q)
        if p>0 and s<d:
            u=(d*p+1)/(d+p)
            check(p <= u < t and (1-d*u)/(d-u)==-p)
        if p>0:
            m=t if s>=d else u
            check(min(d*d,d/m+d+1) <= F(4*d*d)/max(1,d*p))
        r=max(1,-(-2*d*p//1))
        check(r<=d and r>=max(1,d*p) and 160*(2*r+256*d*p)<=42000*max(1,d*p))
        n+=1
    print("Parameter triples", n)


def filters():
    rng = np.random.default_rng(613)
    def rnd(shape):
        return rng.standard_normal(shape)+1j*rng.standard_normal(shape)

    dims = (2,3,2)
    basis = list(product(*[range(s) for s in dims]))
    rank = len(basis)
    nn = 0
    for d, n, r in [(3,3,1),(3,5,2),(4,7,4)]:
        G = rnd((d*d,r))/np.sqrt(2)
        P = np.zeros((d,n,d,n),complex)
        P[:,:d,:,:d] = (G @ G.conj().T).reshape(d,d,d,d)
        R = P.transpose(0,3,2,1).reshape(d*n,d*n)
        P = P.reshape(d*n,d*n)
        for _ in range(4):
            A,B=rnd((d,rank)),rnd((n,rank))
            Z=np.kron(A,B)
            D0=np.linalg.norm(Z)**2
            for mask in product([0,1],repeat=len(dims)):
                # Direct input flips, grouped versus complementary coordinates.
                keys=[tuple(x for x,b in zip(i,mask) if b) for i in basis]
                rest=[tuple(x for x,b in zip(i,mask) if not b) for i in basis]
                i_of={(a,b):j for j,(a,b) in enumerate(zip(keys,rest))}
                swap=[rank*i_of[keys[j],rest[i]]+i_of[keys[i],rest[j]]
                      for i,j in product(range(rank),repeat=2)]
                X=Z[:,swap]@Z.conj().T
                Y=np.zeros_like(X)
                for a,b in product(sorted(set(rest)), repeat=2):
                    vec=sum(np.kron(A[:,i_of[k,a]],B[:,i_of[k,b]].conj())
                            for k in sorted(set(keys)))
                    Y+=np.outer(vec,vec.conj())
                check(np.allclose(X.reshape(d,n,d,n).transpose(0,3,2,1).reshape(d*n,d*n), Y))
                q=np.trace(R@X)
                check(np.allclose(q,np.trace(P@Y)))
                check(-1.e-7<=q.real<=128*d*D0)
                nn+=1
    print("Complex multipartite filter identities",nn)


if __name__ == "__main__":
    fourth()
    convention()
    filters()
