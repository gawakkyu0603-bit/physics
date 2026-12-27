"""PC-273 local rank-four witnesses. Python 3, python-flint and NumPy.
Run python check.py without -O. Spectral/linear algebra with NumPy only
proposes congruences, directions and approximate inverses. Integer tests
alone decide acceptance. Data are integer centers scaled by 2**160.
"""
from collections import defaultdict
from pathlib import Path
import json
from flint import fmpz_mat
import numpy as np

D = 1 << 160
P = 1 << 44
sites = [
    (-1,-1,0,-2), (3,1,-1,0), (-2,3,3,3), (-3,-2,1,-2),
    (-3,1,0,2), (3,3,-2,-3), (1,-1,0,1), (-2,3,1,1),
    (0,-1,2,1), (-3,1,-3,-3), (0,-3,-1,2),
]
N, M = 269, 112
def idx(r,e,i,b):
    return (((r*3+e)*4+i)*2+b)

def component(r,k,i,b):
    if k == 0: # X
        return [(idx(r,0,i,b),1)]
    if k == 1: # [Y1,Y2]
        return [(idx(r,1+i//4,i%4,b),1)]
    a,c = sites[r][2*(k-2):2*(k-1)]
    return [(idx(r,k-1,i,b),1), (idx(r,0,i,b),-a),
            (idx(r,0,i,1-b),c if b==0 else -c)]

def equations():
    # Upper off-diagonal real and imaginary parts separately.
    out=[]
    for k,n in enumerate([4,8,4,4]):
        for i in range(n):
            for j in range(i,n):
                for b in range(1+(i!=j)):
                    H=defaultdict(int)
                    for r in range(11):
                        for f in range(2):
                            u=component(r,k,i,f)
                            v=component(r,k,j,f^b)
                            for ii,uu in u:
                                for jj,vv in v:
                                    t=uu*vv*(-1 if b==f==1 else 1)
                                    H[ii,jj]+=t
                                    H[jj,ii]+=t
                    lin={}
                    if k==1 and i%4==j%4:
                        lin[264+(i//4 if i==j else 2+b)]=-1
                    if k>=2 and i==j:
                        lin[268]=-1
                    constant=-int(k==0 and i==j)
                    out.append((k,i,j,b,dict(H),lin,constant))
    return out
eq = equations()
assert len(eq)==M
assert max(abs(h) for *_,H,li,co in eq for h in H.values())<=40

def evaluate(x,w):
    # Returns D^2 F, D J, D H, D^2 grad L.
    f=[]; J=[]
    T=[[0]*N for _ in range(N)]
    g=[0]*N
    g[-1]=D*D
    for v,(*_,h,li,co) in zip(w,eq):
        y=[0]*N
        for (i,j),a in h.items():
            y[i]+=a*x[j]
            T[i][j]+=a*v
        z=sum(a*t for a,t in zip(y,x))
        assert z%2==0
        f.append(z//2+D*sum(a*x[i] for i,a in li.items())+co*D*D)
        for i,a in li.items(): y[i]+=a*D
        J.append(y)
        for i,t in enumerate(y): g[i]+=t*v
    return f,J,T,g

def blocks(case):
    # Rows start at zero. Case 2 is the disjoint partition.
    if case==2:return [1,2,2,1,3,3,3,0,0,2,1],[0,1,2,3]
    return ([0,1,1,0,1,1,1,2,2,1,0],[0,2,1,1]) if case==0 else (
           [0,0,0,0,0,0,0,1,1,0,0],[0,1,0,0])

def gauge(x,case):
    # Row phases and a basis of u(4) except one diagonal per block.
    rb,cb=blocks(case)
    F=[]
    def action(row=None,i=None,j=None,im=True):
        y=[0]*N
        for r in range(11):
            if row is not None and row!=r: continue
            for e in range(3):
                for h in range(4):
                    if row is None and h not in (i,j):continue
                    k=h if row is not None else (i if h==j else j)
                    for b in range(2):
                        s=(2*b-1) if im else (1 if h==j else -1)
                        y[idx(r,e,h,b)]=s*x[idx(r,e,k,b^int(im))]
        F.append(y)
    for r in range(11): action(row=r)
    for i in range(4):
        if cb[i] in cb[:i]: action(i=i,j=i)
        for j in range(i):
            action(i=i,j=j,im=True)
            action(i=i,j=j,im=False)
    return F

def border(H,L):
    return [row+list(col) for row,col in zip(H,zip(*L))]+[row+[0]*len(L) for row in L]

def matrix(t):
    return fmpz_mat(t)
def floating(t,scale):
    return np.array(t.tolist() if isinstance(t,fmpz_mat) else t,dtype=float)/float(scale)
def roundmat(a):
    return matrix([[int(round(v*P)) for v in row] for row in a])
def norm(t):
    return max(sum(abs(v) for v in r) for r in t.tolist())
def eye(n):
    return matrix([[int(i==j) for i in range(n)] for j in range(n)])
def pd(t,scale):
    # Prove t positive by strict diagonal dominance after congruence.
    assert t==t.transpose()
    h=np.linalg.cholesky(floating(t,scale))
    r=roundmat(np.linalg.inv(h))
    a=(r*t*r.transpose()).tolist()
    assert all(2*row[i]>sum(abs(v) for v in row) for i,row in enumerate(a))

def verify(case,x,w):
    assert len(x)==N and len(w)==M
    assert all(type(t) is int and abs(t)<=10*D for t in x+w)
    rb,cb=blocks(case)
    support=[i for i in range(264) if rb[i//24]==cb[(i//2)%4]]+list(range(264,N))
    assert all(t==0 for i,t in enumerate(x) if i not in support)
    assert all(t==0 for t,(_,i,j,*_) in zip(w,eq) if cb[i%4]!=cb[j%4])
    f,J,T,g=evaluate(x,w)
    L=gauge(x,case)
    n=N+M+len(L)
    K=matrix(border(T,J+L))
    assert max(abs(t) for t in f+g)*10**45 < D*D
    inv=roundmat(np.linalg.inv(floating(K,D)))
    assert norm(inv)<10000*P
    assert norm(inv*K-P*D*eye(n))*4 < P*D
    print('case',case,'KKT inverse and residual passed')

    for k in (2,3):
        # Realification of twice the dual weight on E_k^* E_k - R I.
        W=[[0]*8 for i in range(8)]
        for t,(u,i,j,b,*_) in zip(w,eq):
            if u!=k: continue
            for h in range(2):
                a=2*i+h
                c=2*j+(b^h)
                v=t*(-1 if b and h==0 else 1)
                W[a][c]+=v
                W[c][a]+=v
        pd(50*matrix(W)-D*eye(8),D)

    H=matrix(T); U=matrix(J+L)
    assert norm(H)<20*D
    pd(200*U*U.transpose()-D*D*eye(U.nrows()),D*D)
    # The Y block of H repeats once per site.
    pd(40*matrix([row[8:24] for row in T[8:24]])-D*eye(16),D)
    for r in range(11):
        assert sum(v*v for v in x[24*r:24*r+8])*100>D*D
    Z=4000*(D*H+1000*U.transpose()*U)-D*D*eye(N)
    if case!=1:
        pd(matrix([[Z[i,j] for j in support] for i in support]),D*D)
        # Pairs of approximate negative directions on specified blocks.
        pairs=[{0,1}] if case==0 else [{1,3},{2,3}]
        dimension=len(pairs)*2
        A=floating(U,D)
        q=np.linalg.svd(A,full_matrices=True)[2][len(A):].T
        v=q@np.linalg.eigh(q.T@floating(H,D)@q)[1][:,:dimension]
        for i in range(N):
            for j,pair in enumerate(pairs):
                if i>=264 or {rb[i//24],cb[(i//2)%4]}!=pair:
                    v[i,2*j:2*j+2]=0
        V=roundmat(v)
        assert sum(t*t for t in V.entries()) < 9*P*P
        assert sum(t*t for t in (U*V).entries())*10**18 < D*D*P*P
        pd(-4000*V.transpose()*H*V-D*P*P*eye(dimension),D*P*P)
        pd(P*P*Z+4000*D*D*V*V.transpose(),D*D*P*P)
    else:
        pd(Z,D*D)
    print('weights, constraint rank, and curvature passed')
    a=(342229264141114291185678805868,342201610970707662612856074848,
       350690877498236033793422152833)[case]
    B=10**30
    assert D*a*a+10**20*D < x[-1]*B*B
    assert x[-1]*B*B+10**20*D < D*(a+1)**2
    print(f'distance in (0.{a}, 0.{a+1})')

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Use Python without -O or -OO')
    data=json.loads(Path(__file__).with_name('centers.json').read_text())
    assert len(data)==3
    for i,(x,w) in enumerate(data):
        verify(i,x,w)
