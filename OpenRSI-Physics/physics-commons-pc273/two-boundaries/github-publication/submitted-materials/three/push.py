"""Two-region radius certificate for PC-273. Requires NumPy."""
import json
from fractions import Fraction as Q
import numpy as np
from contact import INDEX, GROUP
from verify import (ROOT,n,p,diag,i,j,SITES,gram,rows,dot,times,adj,pd,real,
                    linear,coeff,check,polynomial)
from gain import correction

s = 10**12
factor = 10**9
radius = Q("0.11656")
local = Q("0.0615")
weight = Q(41,500)
I6,I = [np.eye(k,dtype=object) for k in (6,n)]
unit = diag.astype(object)

def read(stem):
    return json.loads((ROOT/(stem+'.json')).read_text(encoding='ascii'))

def matrix(data,key,shape):
    x = np.array(data[key],dtype=object)
    check(x.shape==shape and all(type(t) is int for t in x.flat))
    return x

def chart(data,size):
    W = matrix(data,'W',(2,37,size,3))
    Y = matrix(data,'Y',(2,37,4,3,3))
    L = matrix(data,'L',(37,4))
    check(np.array_equal(Y,adj(Y)))
    pd(100*gram(Y[:,1:])-s*s*I)
    check(100*gram(Y[:,:1])[0,0]<s*s)
    return W,Y,L

def inputs():
    data = read('push-a')
    W,Y,L = chart(data,11)
    U = matrix(data,'U',(2,37,11,6))
    D,T = [matrix(data,k,(2,2,3,3)) for k in ('D','T')]
    for a in D,T:
        check(np.array_equal(a,adj(a)))
    sigma = matrix(data,'sigma',(37,))
    Z = matrix(data,'Z',(2,2,3,6))
    F,G = [matrix(data,k,(2,2,11,6)) for k in ('F','G')]
    check(data['scale']==s and data['factor']==factor)
    r2,cap = data['r2'],data['cap']
    check(type(r2) is type(cap) is int and Q(r2,s)==radius**2)
    X,V = W[:,0],W[:,1:]
    pd(10*real(times(adj(X),X))*5-41*s*s*I6)
    pd(16*I*s**4-25*gram(times(adj(X),V)))
    pd(16*s*s*I-25*gram(Y[:,1:]))
    pd(9*s*s*I-25*gram(Y[:,1:,2:]))
    check(10**4*gram(Y[:,:1,2:])[0,0]<49*s*s)
    for k in (0,1):
        d,t = real(D[:,k]),real(T[:,k])
        pd(5*d-6*s*I6)
        pd(np.block([[20*d-7*s*I6,20*s*I6],[20*s*I6,20*t]]))

    other = read('push-b')
    Wb,Yb,Lb = chart(other,10)
    C = matrix(other,'C',(2,10,2))
    Xb = matrix(other,'X',(10,3))
    check(type(other['s2']) is int and Q(other['s2'],s)==local**2)
    check(400*gram(Yb[:,:1])[0,0]<s*s)
    pd(361*s*s*I-400*gram(Yb[:,1:]))
    Xb = np.stack([Xb,np.zeros_like(Xb)])
    Vb = Wb.copy()
    Vb[:,0] -= Xb
    # Bounds for X*X-I and X*V on the ball.
    err = times(adj(Xb),Xb)
    err[0] -= s*s*np.eye(3,dtype=object)
    check(10**8*sum(t*t for t in err.flat)<s**4)
    cross = times(adj(Xb),Vb)
    check(10**8*sum(t*t for t in cross.flat)<s**4)

    # The four Walsh signs separate distinct sites from the same group.
    check(sorted(INDEX)==[t for t in range(11) if t!=3])
    colors = [0]*11
    for k,x in enumerate(INDEX):
        colors[x] = GROUP[:k].count(GROUP[k])
    check(max(colors)<4)
    lin = times(F,adj(G))
    check(not lin[:,:,3].any() and not lin[:,:,:,3].any())
    for k in INDEX:
        for l in INDEX:
            if k!=l and colors[k]==colors[l]:
                check(not lin[:,:,k,l].any())
    # Control rounding of the surviving diagonal by an entrywise l1 error.
    b = C-np.array(SITES,dtype=object)[list(INDEX)].reshape(10,2,2).transpose(2,0,1)*s
    err = sum(abs(Q(x,s*s)-weight*Q(y,s)) for k,j0 in enumerate(INDEX)
              for x,y in zip(lin[:,:,j0,j0].flat,b[:,k].flat))
    b2 = Q(sum(x*x for x in b.flat),s*s)
    check(weight*(20*radius**2+b2-local**2)+2*radius*err <= Q(cap,s))
    print("Chart hypotheses and scalar threshold passed. Threshold",cap,"/",s)
    return (W,Y,L,U,D,T,s,factor,r2),(Z,F,G,sigma),cap,(Wb,Yb,Lb,C,Vb)

def outer(base,aux,cap):
    M,den = polynomial(base)
    M *= s**4
    den *= s**4
    correction(base,aux,M,den)
    sigma = aux[-1]
    sig2 = sigma[i]*sigma[j]
    sig2[~diag] *= 2
    sig2[diag] += sigma[0]**2
    check(den%s**3==0)
    M -= (cap*(den//s**3))*np.outer(sig2,unit)
    return M,den

def inner(W,Y,L,C,V):
    QW = coeff(adj(W),W)
    (a,c),(b,d) = C.transpose(0,2,1)
    h = (a*a+b*b,c*c+d*d,a*c+b*d,a*d-b*c)
    K = np.stack([coeff(adj(W),W*g[:,None]) for g in h],axis=2)
    LY = np.zeros_like(QW)
    for k in range(4):
        LY += coeff(Y[:,:,k], np.stack([L[:,k,None,None]*np.eye(3,dtype=object),
                                        np.zeros((37,3,3),dtype=object)]))
    def left(x,y):
        return np.stack([x[:,None]*W[0]-y[:,None]*W[1],
                         x[:,None]*W[1]+y[:,None]*W[0]])
    AW,BW = left(a,b),left(c,d)
    R = Y[:,:,2]+np.stack([-Y[1,:,3],Y[0,:,3]])
    P = np.concatenate([2*coeff(AW,Y[:,:,0])+coeff(BW,adj(R)),
                        2*coeff(BW,Y[:,:,1])+coeff(AW,R)],axis=-1)
    den = 104*s**6
    M = (den//s**5)*dot(K,linear(Y))
    M -= (den//s**4)*dot(QW,LY)
    M -= gram(P)
    norm = np.trace(coeff(adj(V),V)[0],axis1=1,axis2=2)
    norm += (1001*s*s//1000)*unit
    mult = den*27*local**2/(s*s)
    check(mult.denominator==1)
    M -= mult.numerator*np.outer(norm,unit)
    M -= (den//10**6)*np.outer(unit,unit)
    return M,den

def verify(stem,M,den):
    L = np.zeros((p,p),dtype=np.int64)
    lines = (ROOT/(stem+'.csv')).read_text(encoding='ascii').splitlines()
    check(len(lines)==p)
    for k,line in enumerate(lines):
        values = list(map(int,line.split(',')))
        check(len(values)==k+1 and sum(x*x for x in values)<2**63)
        L[k,:k+1] = values
    H = M*factor**2-den*(L@L.T).astype(object)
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
    resid = Q(sum(t*t for t in terms.values()),(den*factor*factor)**2)
    print(stem,"monomials",len(terms),"squared residual bound in 10^-20 units",
          1+int(10**20*resid))
    check(16*resid*10**12<1)

if __name__=='__main__':
    base,aux,cap,near = inputs()
    verify('push-b',*inner(*near))
    verify('push-a',*outer(base,aux,cap))
    print("Both regions passed at the closed radius",radius)



