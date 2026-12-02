"""Stationary polynomial-generator check for the fixed-end HCME chain (no Gaussian ansatz)."""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement as monomials

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


def solve_rational(matrix, rhs):
    """Exact Gauss–Jordan solve used only for the two-site test."""
    n = len(rhs)
    rows = [[Fraction(int(x)) for x in row]+[Fraction(b)] for row,b in zip(matrix.toarray(),rhs)]
    for i in range(n):
        pivot = next(j for j in range(i,n) if rows[j][i])
        rows[i],rows[pivot] = rows[pivot],rows[i]
        lead = rows[i][i]
        rows[i] = [x/lead for x in rows[i]]
        for j in range(n):
            factor = rows[j][i] if j!=i else 0
            if factor:
                rows[j] = [a-factor*b for a,b in zip(rows[j],rows[i])]
    return [row[-1] for row in rows]


def moments(n,k,friction,gamma,tl,tr,exact):
    """Apply L to monomials of degrees 2 and 4, then impose E[Lf]=0."""
    values = {(): 1}
    for degree in (2,4):
        keys=list(monomials(range(2*n),degree))
        column={key:i for i,key in enumerate(keys)}
        rr,cc,vv,rhs=[],[],[],[]
        for row,key in enumerate(keys):
            same=Counter()
            forcing=0
            for i,mult in Counter(key).items():
                rest=list(key)
                rest.remove(i)
                def contribute(j,coefficient):
                    same[tuple(sorted(rest+[j]))] += coefficient*mult
                if i<n:
                    contribute(i+n,1)
                else:
                    site=i-n
                    contribute(site,-2*k)
                    for neighbor in (site-1,site+1):
                        if 0<=neighbor<n:
                            contribute(neighbor,k)
                    if site in (0,n-1):
                        contribute(i,-friction)
                        if mult>=2:
                            lower=rest.copy()
                            lower.remove(i)
                            temp=tl if site==0 else tr
                            forcing+=friction*temp*mult*(mult-1)*values[tuple(lower)]
            for a in range(n,2*n-1):
                swapped=tuple(sorted(a+1 if t==a else a if t==a+1 else t for t in key))
                same[swapped]+=gamma
                same[key]-=gamma
            for col,entry in same.items():
                if entry:
                    rr.append(row); cc.append(column[col]); vv.append(entry)
            rhs.append(-forcing)
        system=coo_matrix((vv,(rr,cc)),shape=(len(keys),len(keys))).tocsr()
        solved=solve_rational(system,rhs) if exact else spsolve(system,np.array(rhs,dtype=float))
        values.update(zip(keys,solved))
    return values


def calculate(n,k,friction,gamma,tl,tr,exact):
    values=moments(n,k,friction,gamma,tl,tr,exact)
    half=Fraction(1,2) if exact else 0.5
    # The paper indexes e_i by p_i and the right-hand bond from i to i+1.
    bonds=[{i:-1, **({i+1:1} if i+1<n else {})} for i in range(n)]
    energies=[]
    def moment(*indices):
        return values[tuple(sorted(indices))]
    for site, b in enumerate(bonds):
        terms=Counter({(n+site,n+site): half})
        for i,wi in b.items():
            for j,wj in b.items():
                terms[tuple(sorted((i,j)))]+=k*half*wi*wj
        energies.append(terms)
    means=[sum(coef*moment(*ij) for ij,coef in e.items()) for e in energies]
    cov={}; stretch={}; kinetic={}
    for i in range(n):
        for j in range(i):
            cov[i,j]=sum(a*b*moment(*ij,*kl) for ij,a in energies[i].items()
                         for kl,b in energies[j].items())-means[i]*means[j]
            stretch[i,j]=k*sum(a*b*moment(l,m) for l,a in bonds[i].items() for m,b in bonds[j].items())
            kinetic[i,j]=half**2*(moment(n+i,n+i,n+j,n+j)-moment(n+i,n+i)*moment(n+j,n+j))
    return cov,stretch,kinetic


def check(n,k,friction,gamma):
    exact=(n==2)
    rat=Fraction if exact else lambda a,b: a/b
    out={(l,r):calculate(n,k,friction,gamma,l,r,exact) for l,r in [(3,1),(1,3),(2,2),(5,2),(1,4),(8,7)]}
    max_error=0
    max_kinetic=0
    transfer_error=0
    mirror_error=0
    for key in out[3,1][0]:
        # A temperature-independent fourth-order coefficient and a two-point response.
        theta=rat(1,2)*(out[3,1][0][key]+out[1,3][0][key])
        theta=(theta-out[2,2][0][key])*rat(1,4)
        b=(out[3,1][1][key]-out[1,3][1][key])*rat(1,4)
        kin=out[3,1][2][key]*rat(1,4)
        if sum(key)+2==n:
            mirror_error=max(mirror_error,abs(b))
        for (l,r),(cov,_,pk) in out.items():
            avg=(l+r)*rat(1,2); dt=l-r
            predicted=avg**2*rat(1,2*(n+1)**2)-avg*dt*b*rat(1,n+1)+dt**2*theta
            max_error=max(max_error,abs(cov[key]-predicted))
            max_kinetic=max(max_kinetic,abs(pk[key]-dt**2*kin))
            if dt:
                theta_delta=avg*rat(1,dt)-1  # reference (3,1) has theta*=1
                translated=(out[3,1][0][key]*rat(1,4)
                            -theta_delta*out[3,1][1][key]*rat(1,2*(n+1))
                            +theta_delta**2*rat(1,2*(n+1)**2))
                transfer_error=max(transfer_error,abs(cov[key]*rat(1,dt**2)-translated))
    if exact:
        assert max_error==max_kinetic==transfer_error==mirror_error==0
    else:
        assert max(max_error,max_kinetic,transfer_error,mirror_error)<1e-11
    print(f"N={n}, K={k}, lambda={friction}, gamma={gamma}, exact={exact}, "
          f"energy={max_error}, kinetic={max_kinetic}, transfer={transfer_error}, mirror={mirror_error}")


if __name__=="__main__":
    for args in [(2,1,2,3),(3,4,1,2),(4,2,3,1),(5,3,2,4)]:
        check(*args)
