# SPDX-License-Identifier: Apache-2.0
"""Independent small-group checks for the digit-transfer review."""
from itertools import combinations,product

def check(p,e,s,k):
    m=p**e
    def val(x):
        a=0
        while a<e and x%p==0:
            a+=1
            x//=p
        return a
    def digits(x):
        return [x//(p**i)%p for i in range(e)]
    def shift(x,j):
        return [0]*j+x[:e-j]
    def lift(x,y,*z):
        a=min(val(x),val(y))
        flip=val(x)>val(y)
        if flip:x,y=y,x
        if a==e:return [[0]*(2*e)+list(z)]
        u=x//p**a
        b=y//p**a*pow(u,-1,p**(e-a))%p**(e-a)
        A=shift(digits(u),a)
        B=[sum(A[i]*digits(b)[j-i] for i in range(j+1))%p for j in range(e)]
        if flip:A,B=B,A
        return [shift(A,j)+shift(B,j)+(list(z) if j==0 else [0]*s)for j in range(e)]
    def rank(rows):
        basis={}
        for r in rows:
            for i in range(len(r)):
                if not r[i]:continue
                if i not in basis:
                    basis[i]=[a*pow(r[i],-1,p)%p for a in r]
                    break
                r=[(a-r[i]*b)%p for a,b in zip(r,basis[i])]
        return len(basis)
    mod=[m,m]+[p]*s
    elems=list(product(*(range(t)for t in mod)))
    lifts={v:lift(*v)for v in elems}
    mult={v:[tuple(c*x%t for x,t in zip(v,mod))for c in range(m)]for v in elems}
    n=0
    for c in combinations(elems,k):
        lhs={tuple(sum(coords)%t for coords,t in zip(zip(*vs),mod)) for vs in product(*(mult[v]for v in c))}
        rhs=rank([x for v in c for x in lifts[v]])
        assert len(lhs)==p**rhs
        n+=1
    print(p,e,s,k,n)
for args in ((2,2,2,3),(2,3,1,2),(3,2,1,2)):
    check(*args)
