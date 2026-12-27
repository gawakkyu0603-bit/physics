"""Verify a 36-variable PC-273 boundary certificate in integer arithmetic."""
from fractions import Fraction as F
from math import isqrt
from contact import contact, normals, moments, GROUP, INDEX, SITES
from pathlib import Path
import json
import numpy as np

ROOT = Path(__file__).resolve().parent
n = 36
p = n*(n+3)//2
i, j = np.triu_indices(n+1)
i, j = i[1:], j[1:]
diag = i == j
def check(test):
    if not test:
        raise ValueError("certificate failed")

def adj(M):
    return np.stack((M[0].swapaxes(-1,-2), -M[1].swapaxes(-1,-2)))

def times(A, B):
    return np.stack((A[0]@B[0]-A[1]@B[1], A[1]@B[0]+A[0]@B[1]))

def real(M):
    R, S = M
    return np.block([[R,-S],[S,R]])

def pd(A):
    """Bareiss elimination on real symmetric integer matrices."""
    check(np.array_equal(A, A.T))
    den = 1
    for k in range(len(A)):
        pivot = A[0,0]
        check(pivot > 0)
        A = (A[1:,1:]*pivot - A[1:,:1]*A[:1,1:])//den
        den = pivot

def coeff(A, B):
    """Coefficients of the product of affine matrix pencils."""
    C = times(A[:,i], B[:,j])
    C[:,~diag] += times(A[:,j[~diag]], B[:,i[~diag]])
    C[:,diag] += times(A[:,0:1], B[:,0:1])
    return C

def linear(A):
    C = np.zeros((2,p)+A.shape[2:], dtype=object)
    C[:, :n] = A[:, 1:]
    C[:, diag] = A[:, :1]
    return C

def rows(A):
    return A.swapaxes(0,1).reshape(A.shape[1], -1)

def dot(A, B):
    return rows(A)@rows(B).T

def gram(A):
    return dot(A,A)

def anchor_bounds(data, s, W, Y, L, U, D, r2):
    """Test the values at u=e1 against the certified contact box."""
    z = contact()
    R = np.array(data['R'],dtype=object)
    alpha = data['alpha']
    phase = data['phase']
    check(R.shape==(2,3,3) and len(phase)==10)
    check(all(type(x) is int for x in [*R.flat,alpha,*phase]))
    check(0<alpha<50*s and sum(t*t for t in R.flat)<9*s*s)
    pd(4*real(times(adj(R),R))-s*s*np.eye(6,dtype=object))
    # Replace the square roots by lower approximations with error <10^-50.
    X = np.zeros((2,11,3),dtype=object)
    for k, (j,g) in enumerate(zip(INDEX,GROUP)):
        root = F(isqrt(int(z[15+k]*10**100)),10**50)
        t = phase[k]
        X[0,j,g] = root*F(s*s-t*t,s*s+t*t)
        X[1,j,g] = root*F(2*s*t,s*s+t*t)
    R = R*F(1,s)
    alpha = F(alpha,s)
    ws = times(X,R)
    us = np.zeros((2,11,6),dtype=object)
    lam = [0]*4
    for k, j0 in enumerate(INDEX):
        C = z[28+4*k:32+4*k]
        if GROUP[k]==0:
            for b,v in enumerate(moments(*C)):
                lam[b] += z[15+k]*v
        for m in [0,1]:
            a = SITES[j0][2*m]-C[2*m]
            b = SITES[j0][2*m+1]-C[2*m+1]
            us[0,j0,3*m:3*m+3] = a*ws[0,j0]-b*ws[1,j0]
            us[1,j0,3*m:3*m+3] = a*ws[1,j0]+b*ws[0,j0]
    lam[0] -= z[14]
    lam[1] -= z[14]
    m = np.array(normals(z),dtype=object)
    t = np.array(z[8:14],dtype=object).reshape(3,2)
    def diagonals(M):
        K = M.T[:,:,None]*np.eye(3,dtype=object)
        return np.stack([K,np.zeros_like(K)])
    def at(A):
        return (A[:,0]+A[:,1])*F(1,s)
    def conjugate(A):
        return times(times(R,A),adj(R))
    def tiny(A):
        check(sum(x*x for x in A.flat)*10**26<4)
    tiny(at(W)-ws)
    tiny(at(U)-us)
    tiny((L[0]+L[1])*F(1,s)-np.array(lam,dtype=object))
    tiny(conjugate(at(Y))+alpha*diagonals(m))
    tiny(conjugate(D*F(1,s))-alpha*diagonals(t-m[:,:2]))
    check(abs(F(r2,s)-z[14])*10**13<1)
    print("North-pole interpolation bounds passed.")

def input_data():
    data = json.loads((ROOT/'frame.json').read_text(encoding='ascii'))
    arrays = [np.array(data[key],dtype=object) for key in ('W','Y','L','U','D','T')]
    W,Y,L,U,D,T = arrays
    check([a.shape for a in arrays]==[(2,37,11,3),(2,37,4,3,3),(37,4),
                                      (2,37,11,6),(2,2,3,3),(2,2,3,3)])
    check(all(type(x) is int for a in arrays for x in a.flat))
    for a in (Y,D,T):
        check(np.array_equal(a,adj(a)))
    s, f, r2 = (data[key] for key in ('scale','factor','r2'))
    check(all(type(v) is int and v>0 for v in (s,f,r2)))
    check(20*r2<s)
    anchor_bounds(data,s,W,Y,L,U,D,r2)
    X,V = W[:,0],W[:,1:]
    I6, I = [np.eye(k,dtype=object) for k in (6,n)]
    pd(10*real(times(adj(X),X))-9*s*s*I6)
    pd(I*s**4-2*gram(times(adj(X),V)))
    pd(100*gram(Y[:,1:])-s*s*I)
    for Z,a,b in [(W,2,2),(Y,F(1,40),F(4,5)),(U,F(1,4),F(3,4)),
                  (L[None],9,6)]:
        check(gram(Z[:,:1])[0,0] < (a*s)**2)
        b=F(b)
        pd((b.numerator*s)**2*I-b.denominator**2*gram(Z[:,1:]))
    for k in (0,1):
        d, t = real(D[:,k]), real(T[:,k])
        pd(d-2*s*I6)
        pd(5*s*I6-d)
        pd(s*I6-t)
        pd(np.block([[2*d-s*I6,2*s*I6],[2*s*I6,2*t]]))
    print("Affine frame and matrix bounds passed.")
    return W,Y,L,U,D,T,s,f,r2

def polynomial(data):
    W,Y,L,U,D,T,s,f,r2 = data
    a,b,c,d = np.array(SITES,dtype=object).T
    h = (a*a+b*b,c*c+d*d,a*c+b*d,a*d-b*c)
    Q = coeff(adj(W),W)
    K = np.stack([coeff(adj(W),W*g[:,None]) for g in h],axis=2)
    Y0 = linear(Y)
    LY = np.zeros_like(Q)
    for k in range(4):
        LY += coeff(Y[:,:,k], np.stack([L[:,k,None,None]*np.eye(3,dtype=object),
                                         np.zeros((37,3,3),dtype=object)]))
    def left(x,y):
        return np.stack([x[:,None]*W[0]-y[:,None]*W[1],
                         x[:,None]*W[1]+y[:,None]*W[0]])
    AW, BW = left(a,b), left(c,d)
    R = Y[:,:,2]+np.stack([-Y[1,:,3],Y[0,:,3]])
    P = np.concatenate([2*coeff(AW,Y[:,:,0])+coeff(BW,adj(R)),
                        2*coeff(BW,Y[:,:,1])+coeff(AW,R)],axis=-1)
    # P stores twice the pencil of gradients. G stores twice the multiplier.
    G = np.zeros((2,37,6,6),dtype=object)
    G[:,0,:3,:3], G[:,0,3:,3:] = 2*D[:,0], 2*D[:,1]
    G[:,:,:3,3:], G[:,:,3:,:3] = R, adj(R)
    J = P-coeff(U,G)
    # Accumulate an integer Gram matrix with common positive denominator.
    den = 4*s**5*10**6
    M = np.zeros((p,p),dtype=object)
    def add(matrix, multiplier):
        t = F(multiplier)*den
        check(t.denominator==1)
        M[:] += matrix*t.numerator
    add(dot(K,Y0),F(1,s**3))
    add(dot(Q,LY),F(-1,s**4))
    add(dot(P+J,linear(U)),F(-1,2*s**3))
    for k in range(2):
        part = J[:,:,:,3*k:3*k+3]
        add(dot(times(part,T[:,k]),part),F(-1,4*s**5))
    trace = rows(Q)@D.sum(axis=1).reshape(-1)
    add(trace[:,None]*diag[None,:],F(-r2,s**4))
    # On the sphere 2 - (u_1+u_1^2)^2/2 equals the squared length of
    # the normalized monomial vector after projection off the north pole.
    unit = diag.astype(object)
    pole = np.zeros(p,dtype=object)
    pole[0] = pole[n] = 1
    add(4*np.outer(unit,unit)-np.outer(pole,pole),F(-3,2*10**6))
    return M,den

def factor():
    lines = (ROOT/'gram.csv').read_text(encoding='ascii').splitlines()
    check(len(lines)==p-1)
    L = np.zeros((p,p-1),dtype=object)
    for k,line in enumerate(lines):
        w = list(map(int,line.split(',')))
        check(len(w)==k+1)
        L[k+1,:k+1] = w
    L[0] = -L[n]
    # Cauchy-Schwarz bounds the absolute partial sums of every dot product.
    base = 10**7
    hi,lo = L//base,L%base
    for A in (hi,lo):
        check(max((A*A).sum(1))<2**63)
    hi,lo = hi.astype(np.int64),lo.astype(np.int64)
    a = (hi@hi.T).astype(object)
    b = (hi@lo.T).astype(object)
    c = (lo@lo.T).astype(object)
    return (a*base+b+b.T)*base+c

def verify():
    data = input_data()
    f = data[-2]
    G,den = polynomial(data)
    H = f*f*G-den*factor()
    accum = {}
    pairs = list(zip(i.tolist(),j.tolist()))
    for left,row in zip(pairs,H):
        for right,t in zip(pairs,row):
            key = tuple(sorted(left+right))
            accum[key] = accum.get(key,0)+t
    for key in list(accum):
        if key[:2]==(0,0):
            t = accum.pop(key)
            for k in range(1,n+1):
                accum[tuple(sorted(key[2:]+(k,k)))] += t
    norm2 = F(sum(t*t for t in accum.values()),(den*f*f)**2)
    print("Squared coefficient norm, upper bound in 10^-30 units",1+int(10**30*norm2))
    print("Monomials",len(accum))
    check(norm2*10**22<1)
    print("Rational polynomial certificate passed.")

if __name__ == '__main__':
    verify()
