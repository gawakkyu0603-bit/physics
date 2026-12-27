"""Verify the local saddle signature of the optimized physical field."""
import numpy as np
from flint import arb, acb, arb_mat, acb_mat, ctx
from contact import contact, normals, moments, GROUP, INDEX, SITES, require

ctx.prec = 210
I = acb(0,1)
N = 98

def adj(X):
    return X.conjugate().transpose()

def diag(x):
    return acb_mat([[a if i==j else 0 for j in range(len(x))]
                    for i,a in enumerate(x)])

def blocks(A,B,C,D):
    return acb_mat([a+b for a,b in zip(A.tolist(),B.tolist())]+
                   [c+d for c,d in zip(C.tolist(),D.tolist())])

def Xi(Y):
    Z = (Y[2]+I*Y[3])/2
    return blocks(Y[0],Z,adj(Z),Y[1])

def mult(T):
    O = acb_mat(3,3)
    return blocks(T[0],O,O,T[1])

def hermitian():
    for i in range(3):
        for j in range(i,3):
            for v in ([acb(1),I] if i!=j else [acb(1)]):
                A = acb_mat(3,3)
                A[i,j], A[j,i] = v, v.conjugate()
                yield A

def directions():
    V = [acb_mat(N,3) for _ in SITES]
    dY = [[acb_mat(3,3) for _ in range(4)] for _ in range(N)]
    dT = [[acb_mat(3,3) for _ in range(2)] for _ in range(N)]
    db = [[0]*4 for _ in range(N)]
    r = 0
    for j in range(11):
        if j in (0,2,1):
            continue
        g = GROUP[INDEX.index(j)] if j in INDEX else -1
        for k in range(3):
            V[j][r,k] = 1
            r += 1
            if k!=g:
                V[j][r,k] = I
                r += 1
    require(r==41)
    for a in range(4):
        for k,M in enumerate(hermitian()):
            if a==k==0:
                continue
            dY[r][a] = M
            r += 1
    for a in range(4):
        db[r][a] = 1
        r += 1
    require(r==80)
    for a in range(2):
        for M in hermitian():
            dT[r][a] = M
            r += 1
    require(r==N)
    return V,dY,db,dT

def quadratic():
    x = [arb(z.numerator)/z.denominator+arb(0,'1e-55') for z in contact()]
    delta = x[14]
    lam = [sum(x[15+j]*moments(*x[28+4*j:32+4*j])[a]
               for j in range(3)) for a in range(4)]
    Y = [diag([-v for v in m]) for m in zip(*normals(x))]
    T = [diag(x[8+a:14:2]) for a in range(2)]
    U = Xi(Y)
    GI = (U+mult(T)).inv()
    K = sum([Y[a]*lam[a] for a in range(4)],acb_mat(3,3))+delta*(T[0]+T[1])
    V,dy,db,dt = directions()
    du = list(map(Xi,dy))
    dm = list(map(mult,dt))
    dk = [sum([dy[i][a]*lam[a]+db[i][a]*Y[a] for a in range(4)],
              acb_mat(3,3))+delta*(dt[i][0]+dt[i][1]) for i in range(N)]
    traces = acb_mat([[dy[i][a].trace() for a in range(4)] for i in range(N)])
    H = -(acb_mat(db)*adj(traces)).real
    for j, (a1,a2,b1,b2) in enumerate(SITES):
        a,b = acb(a1,a2), acb(b1,b2)
        v = V[j]
        l = acb_mat([row1+row2 for row1,row2 in zip((a*v).tolist(),(b*v).tolist())])
        out = l*U*adj(l)-v*K*adj(v)
        D = l*U
        p = arb(1)
        if j in INDEX:
            k = INDEX.index(j)
            p = x[15+k]
            g = GROUP[k]
            c,d = acb(*x[28+4*k:30+4*k]),acb(*x[30+4*k:32+4*k])
            def lift(P,Z):
                return acb_mat([((P*A+Z*B).tolist()[0])
                                for A,B in zip(du,dm)])
            z = acb_mat([[int(i==g) for i in range(3)]])
            def two(t,w):
                return acb_mat([[(t*z)[0,k] for k in range(3)]+
                                [(w*z)[0,k] for k in range(3)]])
            yrow = lift(two(c,d),acb_mat(1,6))
            krow = acb_mat([(z*A).tolist()[0] for A in dk])
            out += 2*(l*adj(yrow)-v*adj(krow))
            D += lift(two(c,d),two(c-a,d-b))
        H += p*(out-D*GI*adj(D)).real
    return (H+H.transpose())/2

def signature(H):
    # Eigenvectors serve only as a candidate change of basis.
    mid = np.array([[float(z.mid()) for z in row] for row in H.tolist()])
    V = np.linalg.eigh(mid)[1].tolist()
    P = arb_mat([[round(v*10**13) for v in row] for row in V])/10**13
    D = P.transpose()*H*P
    pos = neg = 0
    for i,row in enumerate(D.tolist()):
        other = sum(abs(v) for j,v in enumerate(row) if j!=i)
        if row[i]>other:
            pos += 1
        elif -row[i]>other:
            neg += 1
        else:
            raise ArithmeticError("overlapping zero")
    print("Dimension",len(mid),"positive",pos,"negative",neg)
    return pos, neg

if __name__=='__main__':
    H = quadratic()
    require(signature(H)==(35,63))
    require(signature(arb_mat([row[80:] for row in H.tolist()[80:]]))==(0,18))

