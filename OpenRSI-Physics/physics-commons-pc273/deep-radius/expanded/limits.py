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


def transfer():
    # Each block is centered by its own normalized trace.
    for k in range(4):
        assert Q(3*k,2)-Q(k*k,3) <= Q(5,3)
    assert Q('1.826')**2 > Q(10,3)
    r0, r = Q('.07868'), Q('.07892')
    correction = Q('1.281')*Q('.465')*(Q('2.13')*r0**2-Q('1.826')*r**2)
    correction -= Q('1.37')*(r**2-r0**2)*Q('3.28')/(2*r0)
    assert correction > -Q('3e-7')
    assert 200+(r0*750+2*Q('.07894')**2*Q('1.37')**2/r0)/(2*Q('1.37')) < 300
    assert Q('1e-5')-Q('4e-6')-300*Q('1e-8')+correction > Q('2.7e-6')
    print('Closed radius 0.07892. Certified outward margin above 2.7e-6.')


def polynomial():
    y, v = frame('p')
    b = (labels-lam).T[:, :, None, None]
    h = mat(adj(X), b*v)
    l = h+adj(h)
    n = mat(adj(v), b*v)
    m = mat(adj(v),v)
    tf = m-real(eye(3))*trace(m)*Q(1,3)
    u = dot(y, l+n)-Q('.333334')*dot(trace(l), (y*m).sum(axis=(1,2,3)))
    u -= Q('.46')/6*(Q('5.6')*norm2(tf)+norm2(trace(n))/Q('5.6'))

    def pair(p,q):
        return dot(p[0],q[0])/Q('.414')+dot(p[1],q[1])/Q('.586')
    x1, v1 = phys(X,y), phys(v,y)
    k = []
    for z in eye(4):
        j = real(z[:, None, None]*eye(3))
        k.append(pair(phys(v,j),x1)+pair(phys(X,j),v1))
    phi = pair(x1+v1,x1+v1)+sum(u*u for u in k)/225
    phi += Q('5.08')**2*pair(v1,v1)/130
    phi += ((Q('14.55')+Q('5.08'))**2+355)*Q('.46')**2*norm2(tf)/9
    a, d0 = Q('1.37'), Q('.07868')
    for r in (Q('.07892'), Q('.07894')):
        value = u-d0*phi/(2*a)-a*r**2*(3+norm2(v))/(2*d0)-Q('1.826')*r**2*Q('1.281')*Q('.465')
        rho = 1/norm2(X+v)
        actual = value+(Q('.333334')-rho)*dot(trace(l),(y*m).sum(axis=(1,2,3)))
        if r == Q('.07892'):
            assert value > Q('.00004')
        else:
            assert value < -Q('.00004')
            assert actual > Q('.0026')
        print('Radius', r, 'polynomial at upper endpoint and actual rho, floors in 1e-9 units',
              value*10**9//1, actual*10**9//1)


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
        upper_bound(t,Q('.0931'))
    a = sites[:,:2,None].transpose(0,2,1)*eye(11)[:,:,None]+e
    b = sites[:,2:,None].transpose(0,2,1)*eye(11)[:,:,None]+f
    ab = mat(adj(a),b)
    products = np.stack((mat(adj(a),a),mat(adj(b),b),(ab+adj(ab))*Q(1,2),
                         mul_i(adj(ab)-ab)*Q(1,2)))
    k = mat(mat(adj(w),products),w)
    value = dot(y,k)-dot(trace(k),(y*q).sum(axis=(1,2,3)))/trace(q)
    assert value < -Q('0.00007')
    print('Negative radial component inside 0.0931. Floor in 1e-9 units',value*10**9//1)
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
    transfer()
    polynomial()
    physical()
