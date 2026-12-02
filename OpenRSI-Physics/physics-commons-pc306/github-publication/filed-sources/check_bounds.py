# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Yohtaro Soga
"""Check the two converses using direct complementary density matrices (NumPy)."""
from itertools import combinations
import numpy as np


def entropy(rho):
    eigen = np.linalg.eigvalsh(rho)
    pos = eigen[eigen > 5e-15]
    return -np.sum(pos*np.log2(pos))


def missing(base, direction):
    eigen, vec = np.linalg.eigh(base)
    inside = vec[:, eigen > 2e-12]
    return np.trace(direction).real-np.trace(inside.conj().T@direction@inside).real


def branches(n, p):
    d = 2**n
    index = np.arange(d).reshape((2,)*n)
    for s in range(n+1):
        tags = np.ones((1, 1))
        for _ in range(s):
            tags = np.kron(tags, [[np.sqrt(1-p), np.sqrt(p)],
                                   [np.sqrt(1-p), -np.sqrt(p)]])
        for surv in combinations(range(n),s):
            lost = [j for j in range(n) if j not in surv]
            order = index.transpose((*surv,*lost)).reshape(2**s,-1)
            # V[b,environment,x] in an orthonormal environment product basis.
            v = np.zeros((len(tags),d,d))
            for b, words in enumerate(order):
                for e, x in enumerate(words):
                    v[b,e*len(tags):(e+1)*len(tags),x] = tags[b]
            yield s, v


def marginals(v,rho):
    b = np.einsum('bex,xy,cey->bc',v,rho,v,optimize=True)
    e = np.einsum('bex,xy,bfy->ef',v,rho,v,optimize=True)
    return b,e


def sample(rng,d,rank,ns):
    support=rng.choice(d,ns,replace=False)
    data=np.zeros((d,rank),complex)
    data[support]=rng.normal(size=(ns,rank))+1j*rng.normal(size=(ns,rank))
    rho=data@data.conj().T
    return rho/np.trace(rho)


def main():
    rng=np.random.default_rng(7306)
    totals=0
    residuals=[]
    sharp_residuals=[]
    for n in (1,2,3,4):
        d=2**n
        for p in (0.15,0.3):
            c=1-2*p
            g=c*c/(1+c*c)
            flags=list(branches(n,p))
            first=np.zeros((d,d))
            first[0,0]=1
            last=np.zeros((d,d))
            last[-1,-1]=1
            word_slopes=[]
            for k,v in flags:
                b,e=marginals(v,first)
                bb,ee=marginals(v,last)
                word_slopes.append([k,missing(e,ee)-missing(b,bb)])
            word_slopes=np.array(word_slopes)
            for q in (g,g+.001,.5,.83,1.):
                weights=(1-q)**word_slopes[:,0]*q**(n-word_slopes[:,0])
                exact=q**n-((1-q)*c*c)**n
                sharp_residuals.append(abs(weights@word_slopes[:,1]-exact))
            for _ in range(12):
                base=sample(rng,d,int(rng.integers(1,min(4,d)+1)),int(rng.integers(1,d+1)))
                direction=sample(rng,d,int(rng.integers(1,min(4,d)+1)),int(rng.integers(1,d+1)))
                diag=np.diag(np.diag(base))
                cz=entropy(diag)-entropy(base)
                leak=missing(base,direction)
                scores=[]
                for k,v in flags:
                    b,e=marginals(v,base)
                    bd,ed=marginals(v,diag)
                    bb,ee=marginals(v,direction)
                    scores.append([k,missing(e,ee)-missing(b,bb),
                                   entropy(b)-entropy(e),entropy(bd)-entropy(ed)])
                scores=np.array(scores)
                for q in (g, g+.001, .5, .83, 1.):
                    w=(1-q)**scores[:,0]*q**(n-scores[:,0])
                    dl,ic,icd=w@scores[:,1:]
                    best_constant=q**n-((1-q)*c*c)**n
                    slack=[dl-best_constant*leak, q*cz-(ic-icd), -icd]
                    residuals.append(slack)
                    totals+=1
    minima=np.min(residuals,axis=0)
    print('96 independently generated pairs, each tested at 5 probabilities')
    print('observations =', totals)
    for tag,num in zip(['leakage bound', 'coherence bound', 'diagonal sign'],minima):
        print(f'minimum slack {tag} = {num:.10g}')
    assert min(minima)>-2e-10
    print('opposite-word equality tests =',len(sharp_residuals))
    print(f'maximum absolute sharpness error = {max(sharp_residuals):.10g}')
    assert max(sharp_residuals)<2e-10
    print('PASS; numerical tolerance 2e-10')


if __name__=='__main__':
    main()
