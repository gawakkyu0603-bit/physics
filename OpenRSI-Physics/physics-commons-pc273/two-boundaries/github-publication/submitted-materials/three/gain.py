"""Check the four sign choices for PC-273. Run separately from verify.py."""
import json
from fractions import Fraction as Q
import numpy as np
from verify import (ROOT,n,p,diag,i,j,SITES,gram,rows,dot,times,adj,pd,real,
                    linear,coeff,check,polynomial)

def inputs():
    data = json.loads((ROOT/'gain.json').read_text(encoding='ascii'))
    arrays = [np.array(data[key],dtype=object) for key in ('W','Y','L','U','D','T','Z','F','G')]
    W,Y,L,U,D,T,Z,F,G = arrays
    check([a.shape for a in arrays]==[(2,37,11,3),(2,37,4,3,3),(37,4),
                                      (2,37,11,6),(2,2,3,3),(2,2,3,3),
                                      (2,2,3,3),(2,2,11,3),(2,2,11,3)])
    check(all(type(x) is int for a in arrays for x in a.flat))
    for a in (Y,D,T):
        check(np.array_equal(a,adj(a)))
    s,f,r2 = (data[key] for key in ('scale','factor','r2'))
    check(all(type(v) is int and v>0 for v in (s,f,r2)))
    sigma = np.array(data['sigma'],dtype=object)
    check(sigma.shape==(37,) and all(type(t) is int for t in sigma))
    check(Q(r2,s)==Q('0.11610')**2)
    X,V = W[:,0],W[:,1:]
    I6,I = [np.eye(k,dtype=object) for k in (6,n)]
    pd(10*real(times(adj(X),X))-9*s*s*I6)
    pd(16*I*s**4-25*gram(times(adj(X),V)))
    pd(100*gram(Y[:,1:])-s*s*I)
    pd(16*s*s*I-25*gram(Y[:,1:]))
    pd(4*s*s*I-9*gram(Y[:,1:,2:]))
    check(1600*gram(Y[:,:1])[0,0] < s*s)
    for k in (0,1):
        d,t = real(D[:,k]),real(T[:,k])
        pd(5*d-6*s*I6)
        pd(np.block([[20*d-7*s*I6,20*s*I6],[20*s*I6,20*t]]))
        for j0 in range(11):
            check(not (np.any(F[:,k,j0]) and np.any(G[:,k,j0])))
    print("Frame, inverse bounds and splitting supports passed.")
    return (W,Y,L,U,D,T,s,f,r2),(Z,F,G,sigma)

def correction(base,aux,M,den):
    W,Y,L,U,D,T,s,f,r2 = base
    Z,F,G,sigma = aux
    # P in this routine is scaled by 2s^2 and is the unshifted gradient.
    a,b,c,d = np.array(SITES,dtype=object).T
    def left(x,y):
        return np.stack([x[:,None]*W[0]-y[:,None]*W[1],
                         x[:,None]*W[1]+y[:,None]*W[0]])
    A,B = left(a,b),left(c,d)
    R = Y[:,:,2]+np.stack([-Y[1,:,3],Y[0,:,3]])
    P = np.concatenate([2*coeff(A,Y[:,:,0])+coeff(B,adj(R)),
                        2*coeff(B,Y[:,:,1])+coeff(A,R)],axis=-1)
    K = np.zeros((2,37,6,6),dtype=object)
    K[:,0,:3,:3], K[:,0,3:,3:] = 2*D[:,0], 2*D[:,1]
    K[:,:,:3,3:], K[:,:,3:,:3] = R, adj(R)
    J = P-coeff(U,K)
    unit = diag.astype(object)
    pole = np.zeros(p,dtype=object)
    pole[0] = pole[n] = 1
    def add(H, q):
        b = q*den
        check(b.denominator==1)
        M[:] += H*b.numerator
    # Remove the north-pole margin used in verify.polynomial.
    add(4*np.outer(unit,unit)-np.outer(pole,pole),Q(3,2*10**6))
    add(np.outer(unit,unit),Q(-1,10**6))
    sig2 = sigma[i]*sigma[j]
    sig2[~diag] *= 2
    sig2[diag] += sigma[0]**2
    for k in (0,1):
        f0 = F[:,k:k+1]
        m = times(f0,adj(Z[:,k:k+1]))
        offset = rows(m).reshape(-1)
        u = linear(U[:,:,:,3*k:3*k+3])
        jt = times(J[:,:,:,3*k:3*k+3],T[:,k])
        add(np.outer(rows(u)@offset, sig2),Q(2,s**5))
        add(np.outer(rows(jt)@offset, sig2),Q(1,s**7))
        add(np.outer(sig2,sig2),Q(-dot(times(m,T[:,k]),m)[0,0],s**9))
        add(np.outer(sig2,unit),Q(-gram(f0)[0,0],s**4))
        b = times(W,Z[:,k])
        b[:,0] += s*G[:,k]
        product = b[:,i]*sigma[j,None,None]
        product[:,~diag] += b[:,j[~diag]]*sigma[i[~diag],None,None]
        product[:,diag] += b[:,0:1]*sigma[0]
        add(gram(product),Q(-r2,s**7))

def verify():
    base,aux = inputs()
    M,den = polynomial(base)
    M *= base[-3]**4
    den *= base[-3]**4
    correction(base,aux,M,den)
    f = base[-2]
    L = np.zeros((p,p),dtype=np.int64)
    lines = (ROOT/'gain.csv').read_text(encoding='ascii').splitlines()
    check(len(lines)==p)
    for k,line in enumerate(lines):
        values = list(map(int,line.split(',')))
        check(len(values)==k+1 and sum(x*x for x in values)<2**63)
        L[k,:k+1] = values
    H = M*f*f-den*(L@L.T).astype(object)
    pairs = list(zip(i.tolist(),j.tolist()))
    terms = {}
    for a,row in zip(pairs,H):
        for b,t in zip(pairs,row):
            key = tuple(sorted(a+b))
            terms[key] = terms.get(key,0)+t
    for key in list(terms):
        if key[:2]==(0,0):
            t = terms.pop(key)
            for k in range(1,n+1):
                terms[tuple(sorted(key[2:]+(k,k)))] += t
    resid = Q(sum(t*t for t in terms.values()),(den*f*f)**2)
    print("Monomials",len(terms))
    print("Squared coefficient norm, upper bound in 10^-20 units",1+int(10**20*resid))
    check(16*resid*10**12<1)
    print("Strict positivity certified on the closed radius 0.11610.")

if __name__=='__main__':
    verify()


