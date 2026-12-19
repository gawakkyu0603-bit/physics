"""Independent PC-273 polynomial audit by exact discrete polarization.

Run with python -B interpolate.py [directory-containing-frame.json].
Python 3.10+ and NumPy. All computations are integers or fractions.
SPDX-License-Identifier: Apache-2.0
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
import json
from math import lcm, factorial, prod, isqrt
from pathlib import Path
import sys
import numpy as np

sites = ((-1,-1,0,-2),(3,1,-1,0),(-2,3,3,3),(-3,-2,1,-2),(-3,1,0,2),
         (3,3,-2,-3),(1,-1,0,1),(-2,3,1,1),(0,-1,2,1),(-3,1,-3,-3),
         (0,-3,-1,2))
n = 32
D = 10**12
R, v, jx, jz = map(F, ('.46', '.28', '14.55', '5.08'))
eps, delta, alpha, beta = F('1e-8'), F('0.07868'), F('1.37'), F('5.6')
q = F(500,207*293)
a = delta/(2*alpha)
u, w = np.triu_indices(n)
d = len(u)
eye = np.eye(n, dtype=int).astype(object)
assert all(type(i) is int for i in eye.flat)


def pair(x,y):
    return np.stack((x,y), axis=-1)


def dot(x,y):
    return (x*y).sum(axis=(-3,-2,-1))


def adj(x):
    y = np.swapaxes(x, -2, -3)
    return pair(y[...,0],-y[...,1])


def mat(x,y):
    r,i = x[...,0],x[...,1]
    s,j = y[...,0],y[...,1]
    return pair(r@s-i@j, i@s+r@j)


def tr(x):
    return np.trace(x[...,0], axis1=-2, axis2=-1)


def rows(x):
    return x.reshape(len(x),-1)


def gram(x,y=None):
    if y is None:
        y = x
    return rows(x)@rows(y).T


def spd(x):
    # Conservative Schur elimination using only integers. Rounding
    # each entry by less than one has norm below the current dimension.
    assert (x==x.T).all() and x.dtype==object
    m = x * 10**16
    while len(m):
        assert m[0,0]>0, len(m)
        v0 = m[1:,0]
        m = m[1:,1:]-np.outer(v0,v0)//m[0,0]
        m[np.diag_indices(len(m))] -= len(m)


def norm_bound(g, scale, bound):
    ratio = F(bound)**2 / scale
    spd(np.eye(len(g),dtype=int).astype(object)*ratio.numerator -
        ratio.denominator*g)


def tiny(x, scale, bound):
    assert sum(m*m for m in x.flat) * scale**2 < bound**2


def make(path):
    raw = json.loads((path/'frame.json').read_text())
    assert raw['D']==D
    for key in ('Yre','Yim','Vre','Vim','X','lam'):
        assert all(type(a) is int for a in np.array(raw[key],dtype=object).flat)
    X = np.array(raw['X'],dtype=object)
    X = pair(X,X*0)
    Y = pair(np.array(raw['Yre'],dtype=object),
             np.array(raw['Yim'],dtype=object)).reshape(n,4,3,3,2)
    V = pair(np.array(raw['Vre'],dtype=object),
             np.array(raw['Vim'],dtype=object)).reshape(n,11,3,2)
    assert (Y==adj(Y)).all() and (tr(Y)==0).all()
    I = np.eye(3,dtype=int).astype(object)
    x,y,b,c = np.array(sites,dtype=object).T
    H = np.array([x*x+y*y,b*b+c*c,x*b+y*c,x*c-y*b],dtype=object)
    B = (H*D-np.array(raw['lam'],dtype=object)[:,None])[:,:,None,None]
    assert max(abs(B.flat[k]) for k in range(B.size)) <= 24*D
    assert sum(t*t for t in X.flat) < 4*D*D

    def derivative(U,Y):
        def action(g,h,M):
            re,im = M[...,0], M[...,1]
            return pair(g[:,None]*re-h[:,None]*im,h[:,None]*re+g[:,None]*im)
        t = mat(U,Y[...,2,:,:,:])
        s = mat(U,Y[...,3,:,:,:])
        js = pair(-s[...,1],s[...,0])
        A = 2*action(x,y,mat(U,Y[...,0,:,:,:]))+action(b,c,t-js)
        J = 2*action(b,c,mat(U,Y[...,1,:,:,:]))+action(x,y,t+js)
        return A,J

    def physical(x,y=None):
        if y is None:
            y = x
        return 293*gram(x[0],y[0])+207*gram(x[1],y[1])

    def cross(x,y):
        return 293*dot(x[0],y[0])+207*dot(x[1],y[1])

    spd(gram(Y))
    norm_bound(gram(Y),F(1,D**2),R)
    spd(eye*(v.numerator*D*D)-gram(V)*v.denominator)
    tiny(mat(adj(X),X)-pair(I,I*0)*D**2,F(1,D**2),eps/2)
    tmp = mat(adj(X),V)
    tiny(tmp+adj(tmp), F(1,D**2), eps/2)
    tiny(mat(adj(X),X*B), F(1,D**3), eps)
    E4 = np.eye(4,dtype=int).astype(object)[:,:,None,None]*I
    E4 = pair(E4,E4*0)
    dX = derivative(X,E4)
    dV = derivative(V[:,None],E4[None])
    norm_bound(physical(dX),q/D**2,jx)
    norm_bound(physical(tuple(m.reshape(128,11,3,2) for m in dV)),q/D**2,jz)
    tiny(physical(dX,derivative(X,Y)),q/D**3,eps)
    print('PASS. Frame, basis and norm checks.',flush=True)

    # Recover all quadratic coefficients by evaluating at e_i and e_i+e_j.
    def points(m):
        return np.concatenate((m,m[u[u!=w]]+m[w[u!=w]]))

    def coeff(vals):
        out = vals[u]+0
        k = (u!=w)
        out[k] = vals[n:]-vals[u[k]]-vals[w[k]]
        return out

    Yp,Vp = points(Y),points(V)
    G = mat(adj(Vp),Vp)
    tf3 = 3*G-pair(I,I*0)*tr(G)[:,None,None,None]
    N = mat(adj(Vp[:,None]),B*Vp[:,None])
    M = mat(adj(X),B*Vp[:,None])
    L = M+adj(M)
    CY = (tr(L)[:,:,None,None,None]*Yp).sum(axis=1)
    low = derivative(X,Yp)
    high = derivative(Vp,Yp)
    k1 = cross(dX,tuple(t[:,None] for t in high))
    k1 += cross(derivative(Vp[:,None],E4),tuple(t[:,None] for t in low))
    lo = tuple(t[:n] for t in low)
    hi = tuple(coeff(t) for t in high)
    D6 = D**6
    weighted = ((jx+jz)**2+225+130)*R**2/9
    const = 3*a*alpha**2+F('2.13')*delta**2*F('1.281')*F('.465')+F('.00001')
    terms2 = [(-const,eye), (F(1,D**4),gram(Y,L[:n])),
              (-a*alpha**2/D**2,gram(V)),(-a*q/D**4,physical(lo))]
    terms3 = [(F(1,D**4),gram(Y,coeff(N))),(-2*a*q/D**4,physical(lo,hi))]
    terms4 = [
        (-(R*beta/6+a*weighted)/(9*D**4),gram(coeff(tf3))),
        (-R/(6*beta*D6),gram(coeff(tr(N)))),
        (-a*q*q/(225*D6),gram(coeff(k1))),
        (-a*(1+jz**2/130)*q/D**4,physical(hi))
    ]
    return terms2,terms3,terms4,gram(coeff(CY),coeff(G))


def residuals(path, tables, case):
    rho = [F('.304'),F('.333334')][case]
    L = np.loadtxt(path/f'factor{case}.csv',delimiter=',',dtype=np.int64)
    assert L.shape==(n+d,n+d)
    assert max(abs(int(L.min())),abs(int(L.max())))**2*(n+d)<2**63
    S = (L@L.T).astype(object)
    # Each monomial x_i x_j, for i<=j, occurs once.
    q2,q3,q4,cm = tables
    D2 = q2+[(F(-1,10**16),S[:n,:n])]
    D3 = q3+[(F(-2,10**16),S[:n,n:])]
    D4 = q4+[(-rho/D**6,cm),(F(-1,10**16),S[n:,n:])]
    scale = lcm(*(r.denominator for r,m in D2+D3+D4))
    def combine(terms):
        out = np.zeros_like(terms[0][1])
        for r,m in terms:
            out += (r.numerator*(scale//r.denominator))*m
        return out.tolist()
    C2,C3,C4 = map(combine,(D2,D3,D4))
    ids = {(int(a),int(b)):i for i,(a,b) in enumerate(zip(u,w))}

    @lru_cache(None)
    def eval_at(point):
        # point is an ordered list of selected basis vectors, with repetitions.
        # Sum over actual ordered pairs. The result already counts multiplicities.
        pp = [ids[a,b] for a in point for b in point if a<=b]
        sq = sum(a==b for a in point for b in point)
        val3 = sum(C3[a][b] for a in point for b in pp)
        val4 = (sq*sum(C2[a][b] for a in point for b in point)+
                sum(C4[a][b] for a in pp for b in pp))
        return val3,val4

    for deg in (3,4):
        count = 0
        err = 0
        for items in combinations_with_replacement(range(n),deg):
            # Exact multivariable forward differences of full order.
            q0 = sum((-1)**(deg-k)*sum(eval_at(seq)[deg-3]
                            for seq in combinations(items,k)) for k in range(deg+1))
            coeff0, rem = divmod(q0,prod(factorial(items.count(j)) for j in set(items)))
            assert rem==0
            err += coeff0*coeff0
            count += 1
        assert err*500000**2 < scale**2
        print('rho',rho,'degree',deg,'total coefficients',count,
              'l2 error units of 1e-12, rounded up',1+isqrt(err*10**24)//scale,
              flush=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O or -OO.')
    path = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
    tables = make(path)
    for k in range(2):
        residuals(path,tables,k)
    print('PASS. Each endpoint polynomial exceeds 0.00001 - 2/500000.')
