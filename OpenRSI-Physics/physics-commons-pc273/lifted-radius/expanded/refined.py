"""Audit refined PC-273 certificate by exact block algebra, polarization, and symmetric monomial division.
Run python -B refined.py . --pole-radius .09442174
SPDX-License-Identifier: Apache-2.0
"""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations_with_replacement
from collections import defaultdict
from math import lcm, isqrt
import argparse, sys, csv, json, hashlib
import numpy as np

if not __debug__:
    raise ValueError("Enable assertions.")
parser=argparse.ArgumentParser()
parser.add_argument('folder',type=Path)
parser.add_argument('--pole-radius',type=F)
parser.add_argument('--pole-index',type=int,choices=[0],default=0)
parser.add_argument('--witness-only',action='store_true')
args=parser.parse_args()
root=args.folder
def load(name):
    data = (root/name).read_bytes()
    print(name, hashlib.sha256(data).hexdigest(), flush=True)
    return data.decode('ascii')
def data(name):
    return np.array([list(map(int,row)) for row in csv.reader(load(name).splitlines())],dtype=object)
frame = json.loads(load('frame.json'))
den = 10**12
assert frame['D']==den
t, r, a, beta, q, tau, R, v, jx, jv, c, left = map(F,json.loads(load('parameters.json')))
print('Parameters', t, r, a, beta, q, tau, R, v, jx, jv, c, left)
e = F('1e-8')
right = F('.333334')
assert F('.35') < t < F('.65') and 0 < r < F('.1') and r*r/2 < a <= F('.04')
assert min(beta,q,tau,R,v,jx,jv)>0 and R<=F('.65') and v<=F('.8') and jx<=16 and jv<=10
assert F('.817')**2>F(2,3) and F('1.1')>=c>1 and 1+3*((F('.817')*v+e)/(3+v-2*e))**2 < c*c
assert F('.817')*(3-2*e)>e
assert min(t,1-t)*(1-e)>4*a*(1+v+e)*c*R and 2*(2+v)+e<6
assert 0 < left < 1/(3+v+2*e) and 1/(3-2*e) < right < F('.334')
assert 1/(3-2*e) <= F(1,3)+e
assert 144*F('1.001')**2*F('.65')**2/F('.35') < 14**2
assert 48+2*a*364<78 and F('.334')*F('.65')*270<59 and F('.65')*F('.8')*78<41
assert ((F('.52')+F('.65')*e)/(3-2*e))**2 < F('.52')**2/9+e and a*(jx+jv)**2<28
assert 2*a*right*R*jv*14<3
assert 2*a*(R*v+R*e)*right<1 and c*R<1

def arr(k,*shape):
    z = np.array(frame[k],dtype=object).reshape(shape)
    assert all(type(a) is int for a in z.flat)
    return z
def blk(x,y):
    return np.concatenate((np.concatenate((x,-y),-1),np.concatenate((y,x),-1)),-2)
def adj(x):
    return x.swapaxes(-2,-1)
def gram(x,y=None):
    if y is None: y=x
    return x.reshape(len(x),-1)@y.reshape(len(y),-1).T
def idn(n):
    return np.eye(n,dtype=int).astype(object)
def spd(x):
    assert (x==x.T).all()
    # Floating point search for integer change of basis. Only the exact
    # integer strict diagonal dominance test proves positivity.
    chol = np.linalg.cholesky(np.array(x,dtype=float))
    P = np.linalg.inv(chol)
    P = np.rint(P/abs(P).max()*10**12).astype(np.int64).astype(object)
    Q = P@x@P.T
    assert (2*np.diag(Q)>abs(Q).sum(1)).all()
def cap(x,m):
    spd(idn(len(x))*m.numerator-x*m.denominator)
def tiny(x,m):
    assert np.sum(x*x)<=m*m
n = 32
Xs = arr('X',11,3)
X = blk(Xs,0*Xs)
V = blk(arr('Vre',n,11,3),arr('Vim',n,11,3))
Y = blk(arr('Yre',n,4,3,3),arr('Yim',n,4,3,3))
assert (Y==adj(Y)).all() and not np.trace(Y,axis1=2,axis2=3).any()
sites = np.array([(-1,-1,0,-2),(3,1,-1,0),(-2,3,3,3),(-3,-2,1,-2),(-3,1,0,2),
                  (3,3,-2,-3),(1,-1,0,1),(-2,3,1,1),(0,-1,2,1),(-3,1,-3,-3),
                  (0,-3,-1,2)],dtype=object)
A = blk(*map(np.diag,sites.T[:2]))
B = blk(*map(np.diag,sites.T[2:]))
H = np.stack([A.T@A,B.T@B,np.kron(idn(2),(A.T@B)[:11,:11]),np.kron(idn(2),(A.T@B)[11:,:11])])
C = H*den-arr('lam',4,1,1)*idn(22)
assert abs(C).max()<=24*den and max(abs(H[:2]).flat)<=18
I = idn(6)
E = idn(4)[:,:,None,None]*I
J = blk(idn(3)*0,idn(3))
def deriv(U,Z):
    X1,X2,X3,X4 = np.moveaxis(Z,-3,0)
    return (A@(U@(2*X1))+B@(U@(X3-X4@J)))[...,:3],(B@(U@(2*X2))+A@(U@(X3+X4@J)))[...,:3]
nt=t.numerator
ot=t.denominator-nt
fac=F(t.denominator,nt*ot)
def phys(x,y=None):
    if y is None: y=x
    return ot*gram(x[0],y[0])+nt*gram(x[1],y[1])
def cross(x,y):
    return ot*np.sum(x[0]*y[0][:,None],axis=(-1,-2))+nt*np.sum(x[1]*y[1][:,None],axis=(-1,-2))
tiny((X.T@X-I*den**2)[:,:3],e*den**2/2)
tiny((X.T@V)[...,:3],e*den**2/4)
tiny((X.T@C@X)[...,:3],e*den**3)
spd(gram(Y))
cap(gram(Y),2*R**2*den**2)
cap(gram(V),2*v*den**2)
JX=deriv(X,E)
JV=deriv(V[:,None],E)
cap(phys(JX),jx**2*den**2/fac)
cap(phys(tuple(z.reshape(128,-1) for z in JV)),jv**2*den**2/fac)
tiny(phys(JX,deriv(X,Y)),e*den**3/fac)
print('Exact scalar, frame and Gram bounds passed.',flush=True)

pairs = list(combinations_with_replacement(range(n),2))
off = [(i,j) for i,j in pairs if i!=j]
oi,oj = map(list,zip(*off))
ii,jj = map(list,zip(*pairs))
def eval2(z):
    return np.concatenate((z,z[oi]+z[oj]))
def interp(z):
    vals = z[ii]
    vals[np.array(ii)!=jj]=z[n:]-z[oi]-z[oj]
    return vals
def trace(z):
    return np.trace(z[...,:3,:3],axis1=-2,axis2=-1)

Yp,Vp=eval2(Y),eval2(V)
M=interp(adj(Vp)@Vp)
N=interp(adj(Vp[:,None])@C@Vp[:,None])
L=X.T@C@Vp[:,None]
L=L+adj(L)
LK=interp((trace(L)[:,:,None,None]*Yp).sum(axis=1))
PX=deriv(X,Yp)
PV=deriv(Vp,Yp)
K1=interp(cross(JX,PV)+cross(deriv(Vp[:,None],E),PX))
PX=tuple(z[:n] for z in PX)
PV=tuple(interp(z) for z in PV)
af=2*a*fac
G=af.denominator*trace(N)-af.numerator*K1
# K is in units of fac/den**3, ordered (quadratic monomial, test index, channel).
K=phys(PV,tuple(z.reshape(128,-1) for z in JV)).reshape(528,n,4)

# Build m(u)-sum_k u_k H^0_k(u) by collecting cubic monomials.
# The fully symmetric correction divides each cubic coefficient among
# the 1, 3 or 6 distinct ordered triples, before pairing i<=j.
h=data('lift.csv').reshape(528,32,4)
D3=den**3
hm=h*(D3//10**10)
Ym=gram(M[...,:3],Y[...,:3].reshape(128,-1)).reshape(528,32,4)
coef=defaultdict(lambda:np.zeros(4,dtype=object))
for b,(i,j) in enumerate(pairs):
    for k in range(n):
        coef[tuple(sorted((i,j,k)))] += Ym[b,k]-(1+(i!=j))*hm[b,k]
lift=np.empty_like(h)
for b,(i,j) in enumerate(pairs):
    for k in range(n):
        idx=tuple(sorted((i,j,k)))
        f={1:6,2:2,3:1}[len(set(idx))]
        lift[b,k]=(1+(i!=j))*(6*hm[b,k]+f*coef[idx])
check=defaultdict(lambda:np.zeros(4,dtype=object))
for b,(i,j) in enumerate(pairs):
    for k in range(n):
        check[tuple(sorted((i,j,k)))] += lift[b,k]-6*Ym[b,k]
assert all(not z.any() for z in check.values())
print('Exact lift contraction passed for',len(check),'monomials x 4 components.',flush=True)

def witnesses():
    wit=json.loads(load('witness.json'))
    def get(k):
        z=np.array(wit[k],dtype=object)
        assert all(type(x) is int for x in z.flat)
        return z
    def unit(k):
        z=get(k)
        h=10**9
        u=np.array([*(2*h*z),h*h-z@z],dtype=object)*F(1,h*h+z@z)
        assert u@u==1
        return u
    def pick(U,p):
        return (p@U.reshape(len(U),-1)).reshape(U.shape[1:])
    u=unit('pole'+str(args.pole_index))
    up=u[ii]*u[jj]
    y=pick(Y,u)*F(1,den)
    z=pick(V,u)*F(1,den)
    d=pick(lift,up)*F(1,6*D3)
    m=u@d
    assert (m==np.sum(y[...,:3]*(z.T@z)[...,:3],axis=(1,2))).all()
    g=pick(G,up)*F(1,af.denominator*D3)
    ll=pick(L[:n],u)*F(1,D3)
    nn=pick(N,up)*F(1,D3)
    praw=deriv(X*F(1,den)+z,y)
    qv=deriv(z,y)
    def sq(h):
        return np.sum(h*h)
    def psq(vec):
        return sq(vec[0])/t+sq(vec[1])/(1-t)
    rw=args.pole_radius or r
    rho=1/sq((X*F(1,den)+z)[...,:3])
    kv=pick(K,up)*fac/D3
    k2=cross(deriv(z,E),tuple(x[None] for x in qv))[0]*fac
    assert (u@kv==k2).all()
    const=np.sum(y[...,:3]*(ll+nn)[...,:3])-a*psq(praw)
    const-=rw*rw*(3+sq(z[...,:3]))/(4*a)
    const-=c*rw*rw/2*(q*(3+(2+v)*sq(z[...,:3])+6*e)+sq(y[2:,...,:3])/q)
    const-=(beta/(6*R)+a*(jx+jv)**2/9)*sq(d)+R/(6*beta)*sq(g)
    def evaluate(s):
        return const-s*trace(ll)@m-a/(2*tau)*sq(tau*s*d-kv)
    endpoint=evaluate([left,right][args.pole_index])
    actual=evaluate(rho)
    if args.pole_radius is not None:
        assert 0 < rw < F('.1') and rw**2<2*a
        assert endpoint<0 and actual>300*e
    print('Endpoint/actual, floor in 1e-15:', endpoint*10**15//1, actual*10**15//1, 'rho', float(rho),flush=True)
    u=unit('u')
    def to_block(k):
        return blk(*np.moveaxis(get(k),-1,0))
    e0,f0=to_block('E'),to_block('F')
    cap0=F('.10003784')*den
    assert cap0.denominator==1
    for pert in [e0,f0]:
        spd(idn(22)*cap0.numerator**2-pert.T@pert)
    a1=A*den+e0
    b1=B*den+f0
    J11=blk(idn(11)*0,idn(11))
    cross0=a1.T@b1
    # Common denominator for H is 2*den**2.
    H=np.stack((2*a1.T@a1,2*b1.T@b1,cross0+cross0.T,(cross0.T-cross0)@J11))
    assert (H==adj(H)).all()
    w=(X+pick(V,u))*F(1,den)
    Q=w.T@w
    y=pick(Y,u)*F(1,den)
    k=w.T@H@w*F(1,2*den**2)
    val=np.sum(y[...,:3]*(k-trace(k)[:,None,None]*Q/trace(Q))[...,:3])
    assert val<-F('1e-8')
    print('Actual radial component, floor in 1e-15:', val*10**15//1,flush=True)

    A0=H-2*den*get('lam')[:,None,None]*idn(22)
    Z=to_block('Z')
    def pi(z):
        x=adj(z)[...,None,:,:]@A0@z[...,None,:,:]
        assert (x==adj(x)).all()
        return np.stack([x[...,i,j] for i in range(3) for j in range(i,3)]+
                        [x[...,i+3,j] for i in range(3) for j in range(i+1,3)],axis=-1).reshape(*z.shape[:-2],36)
    assert all(sq(k[...,:11])<(2*den**2*60)**2 for k in A0)
    tiny((Z.T@Z-I*den**2)[...,:3],den**2*F('1e-8'))
    tiny(pi(Z),2*den**4*F('1e-9'))
    units=idn(66).reshape(66,2,11,3)
    U=blk(units[:,0],units[:,1])
    # Exact central difference of the map pi, without differentiated assembly.
    Jac=pi(Z+U)-pi(Z-U)
    spd(Jac.T@Jac-idn(36)*(4*den**3//100)**2)
    assert 100*(F('1e-9')+120*F('1e-6')**2)<F('1e-6')
    print('Validated both operator bounds and local right inverse by exact central differences.',flush=True)

if args.witness_only or args.pole_radius is not None or (root/'witness.json').exists():
    witnesses()
if args.witness_only:
    sys.exit()

# Exact rational arrays. Encode monomials as sums of base-eight digits.
p1=[8**i for i in range(n)]
p2=[p1[i]+p1[j] for i,j in pairs]
def reduce_terms(terms,k1,k2,scale,err,diagonal=False):
    for w,z in terms:
        mult=w.numerator*(scale//w.denominator)
        assert scale%w.denominator==0 and z.shape==(len(k1),len(k2))
        for i,row in zip(k1,z):
            for j,s in zip(k2,row):
                if diagonal:
                    for t0 in p1:
                        err[i+j+2*t0] += s*mult
                else:
                    err[i+j] += s*mult
base=c*r**2/2
cost=r**2/(4*a)
D2=den**2
D4=den**4
D6=den**6
quad=[(F(1,D4),gram(Y[...,:3],L[:n,...,:3])),
      (-a*fac/D4,phys(PX)),
      (-(cost+base*q*(2+v))/D2,gram(V[...,:3])),
      (-base/(q*D2),gram(Y[:,2:,...,:3])),
      (-3*cost-base*q*(3+6*e)-F(1,100000),idn(n))]
cub=[(F(1,D4),gram(Y[...,:3],N[...,:3])),(-2*a*fac/D4,phys(PX,PV))]
q4=[(-(beta/(6*R)+a*(jx+jv)**2/9)/(36*D6),gram(lift)),
    (-R/(6*beta*D6*af.denominator**2),gram(G)),
    (-a*fac/D4,phys(PV))]
mixed=gram(LK[...,:3],M[...,:3])
for idx,s in enumerate((left,right)):
    # Python integer product to avoid any reliance on int64 overflow checks.
    W=data(f'factor{idx}.csv')
    assert W.shape==(560,560)
    assert int(abs(W).max())**2*560 < 2**63
    W=W@W.T
    term2=quad+[(F(-1,10**16),W[:n,:n])]
    term3=cub+[(F(-2,10**16),W[:n,n:])]
    # A second lifted square, with rational difference taken before squaring.
    c1,c2=tau*s/6,fac
    denom=lcm(c1.denominator,c2.denominator)
    diff=int(c1*denom)*lift-int(c2*denom)*K
    term4=q4+[(-s/D6,mixed),(F(-1,10**16),W[n:,n:]),
              (-a/(2*tau*denom**2*D6),gram(diff))]
    scale=lcm(*(w.denominator for w,z in term2+term3+term4))
    err3,err4=defaultdict(int),defaultdict(int)
    reduce_terms(term2,p1,p1,scale,err4,True)
    reduce_terms(term3,p1,p2,scale,err3)
    reduce_terms(term4,p2,p2,scale,err4)
    assert len(err3)==5984 and len(err4)==52360
    bounds=[isqrt(sum(x*x for x in z.values())*10**32)//scale+1 for z in [err3,err4]]
    assert sum(bounds)<4*10**10
    print('Endpoint',s,'ceilings in units of 1e-16:',*bounds,'total',sum(bounds),flush=True)
