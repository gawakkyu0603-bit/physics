"""Explicit, rational obstructions to two proof tests, with a local code.
Python 3.10+ and NumPy. Run without -O or -OO.
SPDX-License-Identifier: Apache-2.0
"""
from fractions import Fraction as Q
import json
import numpy as np
from certificate import ROOT, load, sites, labels, mat, adj, mul_i, phys, trace, positive

D, X, lam, Y, V = load()
X, lam, Y, V = (g*Q(1,D) for g in (X, lam, Y, V))
data = json.loads((ROOT/'witness.json').read_text(encoding='ascii'))


def get(k, shape, denom=D):
    x = np.array(data[k], dtype=object)
    assert x.shape == shape and all(type(v) is int for v in x.flat)
    return x*Q(1, denom)


def dot(a, b):
    return (a*b).sum()


def norm2(a):
    return dot(a, a)


def eye(n):
    return np.eye(n, dtype=int).astype(object)


def real(x):
    return np.stack((x, 0*x), axis=-1)


def pd(m):
    # Turn an exact rational symmetric matrix into a conservative
    # integer one, then run the integer Schur test.
    assert np.array_equal(m, m.T)
    n = len(m)
    positive((m*10**25)//1-n*eye(n))


def frame(key):
    q = get(key, (31,), 10**9)
    r = norm2(q)
    u = np.array([*list(q*2), 1-r], dtype=object)*Q(1, 1+r)
    assert norm2(u) == 1
    return tuple((u @ z.reshape(32,-1)).reshape(z.shape[1:]) for z in (Y,V))


def polynomial():
    from certificate import weight, price, cross, q, v, eta, jx, jz, beta, tau, R
    from certificate import auxiliary, ii, jj
    z0 = get('pole0', (31,), 10**9)
    u0 = np.array([*list(2*z0), 1-norm2(z0)], dtype=object)*Q(1,1+norm2(z0))
    assert norm2(u0)==1
    y, z = frame('pole0')
    d, _, _, yi, zi = load()
    lift = auxiliary(zi,yi,d)
    dd = (u0[ii]*u0[jj])@lift.reshape(528,-1)*Q(1,6*d**3)
    m0 = mat(adj(z),z)
    m = (y*m0).sum(axis=(1,2,3))
    assert np.array_equal(u0@dd.reshape(32,4),m)
    h = (labels-lam).T[:,:,None,None]
    l = mat(adj(X),h*z)
    l = l+adj(l)
    n = mat(adj(z),h*z)
    def pair(p,w):
        return 1000*(dot(p[0],w[0])/weight+dot(p[1],w[1])/(1000-weight))
    px, pv = phys(X,y), phys(z,y)
    k = []
    for unit in eye(4):
        j = real(unit[:,None,None]*eye(3))
        k.append(pair(phys(X,j),pv)+pair(phys(z,j),px))
    gv = trace(n)-2*price*np.array(k,dtype=object)
    K = []
    for frame_i in V:
        K.append([pair(phys(frame_i, real(w[:, None, None]*eye(3))),pv) for w in eye(4)])
    K = np.array(K, dtype=object)
    r = Q('.09442174')
    value = dot(y,l+n)-Q('.263')*dot(trace(l),m)
    value -= price*pair(px+pv,px+pv)+price*norm2(tau*Q('.263')*dd.reshape(32,4)-K)/(2*tau)
    value -= r*r*(3+norm2(z))/(4*price)
    value -= cross*r*r/2*(q*(3+(2+v)*norm2(z)+6*eta)+norm2(y[2:])/q)
    value -= (beta/(6*R)+price*(jx+jz)**2/9)*norm2(dd)
    value -= R/(6*beta)*norm2(gv)
    assert value < -Q('1e-8')
    actual = value+(Q('.263')-1/norm2(X+z))*dot(trace(l),m)
    actual += price*(norm2(tau*Q('.263')*dd.reshape(32,4)-K)
                     -norm2(tau/norm2(X+z)*dd.reshape(32,4)-K))/(2*tau)
    assert actual > Q('0.000010')
    print('Endpoint test at',r,'and actual rho. Floors in 1e-9 units',value*10**9//1,actual*10**9//1)


def upper_bound(a, cap):
    g = mat(adj(a),a)
    m = real(eye(len(g)))*cap**2-g
    r, i = m[...,0], m[...,1]
    pd(np.block([[r,-i],[i,r]]))


def readout(m):
    assert np.array_equal(m,adj(m))
    i, j = np.triu_indices(3, 1)
    return np.concatenate([np.diagonal(m[...,0],axis1=-2,axis2=-1),
                           m[...,i,j,0],m[...,i,j,1]],axis=-1).reshape(*m.shape[:-4],36)


def physical():
    y, v = frame('u')
    w = X+v
    q = mat(adj(w),w)
    e, f = (get(k,(11,11,2)) for k in ('E','F'))
    for t in (e,f):
        upper_bound(t,Q('.10003784'))
    a = sites[:,:2,None].transpose(0,2,1)*eye(11)[:,:,None]+e
    b = sites[:,2:,None].transpose(0,2,1)*eye(11)[:,:,None]+f
    ab = mat(adj(a),b)
    products = np.stack((mat(adj(a),a),mat(adj(b),b),(ab+adj(ab))*Q(1,2),
                         mul_i(adj(ab)-ab)*Q(1,2)))
    k = mat(mat(adj(w),products),w)
    value = dot(y,k)-dot(trace(k),(y*q).sum(axis=(1,2,3)))/trace(q)
    assert value < -Q('0.00000001')
    print('Negative radial component inside 0.10003784. Floor in 1e-9 units',value*10**9//1)
    z = get('Z',(11,3,2))
    mu = get('lam',(4,))
    h = products-mu[:,None,None,None]*real(eye(11))
    assert all(norm2(t)<60**2 for t in h)
    assert norm2(mat(adj(z),z)-real(eye(3))) < Q('1e-8')**2
    hz = mat(h,z)
    assert norm2(readout(mat(adj(z),hz))) < Q('1e-9')**2
    cols = real(eye(33).reshape(33,11,3))
    base = np.concatenate([cols,mul_i(cols)])
    g = mat(adj(base)[:,None],hz)
    j = readout(g+adj(g)).T
    assert j.shape == (36,66)
    pd(j@j.T-Q('.01')**2*eye(36))
    assert 100*(Q('1e-9')+120*Q('1e-6')**2) < Q('1e-6')
    print('The same physical pair has a rank-three code by the local right-inverse test.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O or -OO.')
    polynomial()
    physical()
