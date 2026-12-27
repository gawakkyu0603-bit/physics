"""Adverse directions for both regions of the fixed PC-273 charts."""
from fractions import Fraction as Q
from verify import check,pd,times,adj,real,SITES
from contact import INDEX,GROUP
from push import read
import numpy as np

scale = 10**12
q = 10**14
smax = Q("0.06172501")
rmax = Q("0.11656100")
rphys = Q("0.11820178")

def sphere(v):
    check(len(v)==35 and all(type(x) is int for x in v))
    t = sum(x*x for x in v)
    u = np.array([1,Q(q*q-t,q*q+t)]+[Q(2*q*x,q*q+t) for x in v],dtype=object)
    check(u[1:]@u[1:]==1)
    return u

def matrix(dat,k):
    a = np.array(dat[k],dtype=object)
    check(all(type(x) is int for x in a.flat))
    return a*Q(1,scale)

def chart(dat,u):
    def pencil(k):
        return np.tensordot(matrix(dat,k),u,axes=(1,0))
    return pencil('W'),pencil('Y'),u@matrix(dat,'L')

def ip(A,B):
    check(A.shape==B.shape)
    return sum((A*B).flat)

def gram(W):
    return times(adj(W),W)

def prod(X,Z):
    R = times(adj(X),Z)
    diff = R-adj(R)
    return np.stack([gram(X),gram(Z),(R+adj(R))*Q(1,2),
                     np.stack([diff[1],-diff[0]])*Q(1,2)],axis=1)

def grad(X,Z,Y):
    R = Y[:,2]+np.stack([-Y[1,3],Y[0,3]])
    return np.concatenate([times(X,Y[:,0])+times(Z,adj(R))*Q(1,2),
                           times(Z,Y[:,1])+times(X,R)*Q(1,2)],axis=-1)

def block(D):
    ans = np.zeros((2,6,6),dtype=object)
    ans[:,:3,:3],ans[:,3:,3:] = D[:,0],D[:,1]
    return ans

def center():
    a,b,c,d = np.array(SITES,dtype=object).T
    A = np.stack([np.diag(a),np.diag(b)])
    B = np.stack([np.diag(c),np.diag(d)])
    return np.stack([A,B],axis=1)

def check_inner(dat,C,u):
    W,Y,L = chart(dat,u)
    V = W.copy()
    V[0] -= matrix(dat,'X')
    A,B = [np.stack([np.diag(C[0,:,k]),np.diag(C[1,:,k])]) for k in (0,1)]
    X,Z = times(A,W),times(B,W)
    P = grad(X,Z,Y)
    value = ip(Y,prod(X,Z)-gram(W)[:,None]*L[:,None,None])-ip(P,P)/26
    value -= 27*smax**2*(Q(1001,1000)+ip(V,V))
    check(value<0)
    print("Inner negative margin in 10^-14 units",int(-value*10**14))

def check_outer(dat,C,u):
    W,Y,L = chart(dat,u)
    U = np.tensordot(matrix(dat,'U'),u,axes=(1,0))
    sigma = u@matrix(dat,'sigma')
    F,H,Z,D,T = [matrix(dat,key) for key in ('F','G','Z','D','T')]
    AB = center()
    b = C.copy()
    lin = times(F,adj(H))
    err = 0
    for m,j in enumerate(INDEX):
        b[:,m] -= AB[:,:,j,j]
        for k in (0,1):
            check(Q(".11652")**2<sum(x*x for x in b[:,m,k])<Q(".11653")**2)
            for l,h in enumerate(INDEX):
                if l!=m:
                    edge = lin[:,k,j,h].any() or lin[:,k,h,j].any()
                    check(bool(edge)==(GROUP[m]==GROUP[l]))
        err += sum(abs(x) for x in (lin[:,:,j,j]-Q(41,500)*b[:,m]).flat)
    check(not lin[:,:,3].any() and not lin[:,:,:,3].any())
    tau = Q(41,500)*(20*rmax**2+ip(b,b)-smax**2)-2*rmax*err
    X,Y0 = [times(AB[:,k],W) for k in (0,1)]
    J = times(F,adj(Z))
    P = grad(X,Y0,Y)-sigma**2*np.concatenate([J[:,0],J[:,1]],axis=-1)
    G = block(D)
    R = Y[:,2]+np.stack([-Y[1,3],Y[0,3]])
    G[:,:3,3:] = R*Q(1,2)
    G[:,3:,:3] = adj(R)*Q(1,2)
    J = P-times(U,G)
    Aux = H+times(W,Z)
    cost = ip(gram(W),D.sum(axis=1))+sigma**2*ip(Aux,Aux)
    check(cost>0)
    value = ip(Y,prod(X,Y0)-gram(W)[:,None]*L[:,None,None])-rmax**2*cost
    value -= ip(P+J,U)+ip(times(J,block(T)),J)+sigma**2*(tau+ip(F,F))
    check(value<0)
    print("Outer negative margin in 10^-14 units",int(-value*10**14))

def physical(dat,u,K,outer,threshold=rphys):
    W,Y,L = chart(dat,u)
    if not outer:
        temp = np.zeros((2,11,3),dtype=object)
        temp[:,list(INDEX)] = W
        W = temp
    def value(t):
        AB = center()+t*K
        X,Z = [times(AB[:,k],W) for k in (0,1)]
        l = L+np.array([1,1,0,0],dtype=object)*(t*t if outer else 0)
        return ip(Y,prod(X,Z)-gram(W)[:,None]*l[:,None,None])
    high = Q("0.35")
    a,b,c = [value(t) for t in (threshold,(threshold+high)/2,high)]
    check(a<0 and -3*a+4*b-c<0 and a-4*b+3*c<0)
    print("Physical negative margin in 10^-14 units",int(-a*10**14))

def main():
    data = read('push-upper')
    A,B = read('push-a'),read('push-b')
    C = matrix(B,'C')
    check_inner(B,C,sphere(data['inner']))
    check_outer(A,C,sphere(data['outer']))
    K = np.array(data['K'],dtype=object)
    check(K.shape==(2,2,11,11) and all(type(x) is int for x in K.flat))
    colors = [0]*11
    for k,j in enumerate(INDEX):
        colors[j] = GROUP[:k].count(GROUP[k])
    for i in (0,1):
        a = real(K[:,i])
        pd(q*q*np.eye(22,dtype=object)-a.T@a)
        for j in range(11):
            for k in range(11):
                if colors[j]!=colors[k]:
                    check(not K[:,i,j,k].any())
    K *= Q(1,q)
    physical(A,sphere(data['physical_outer']),K,True)
    physical(B,sphere(data['physical_inner']),K,False)
    signs = np.array([[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]],dtype=object)
    for name,threshold in [('all',Q('.11752843')),('diagonal',Q('.11858286'))]:
        print(name)
        K = np.array(data[name]['K'],dtype=object)
        check(K.shape==(2,2,11,11) and all(type(x) is int for x in K.flat))
        for i in (0,1):
            a = real(K[:,i])
            pd(q*q*np.eye(22,dtype=object)-a.T@a)
        K *= Q(1,q)
        directions = data[name]['directions']
        if name=='diagonal':
            check(np.array_equal(K,K*np.eye(11,dtype=object)))
            physical(A,sphere(directions[0]),K,True,threshold)
        else:
            check(len(directions)==5)
            for j,sign in enumerate(signs):
                mask = np.outer(sign[colors],sign[colors])
                physical(A,sphere(directions[j]),K*mask,True,threshold)
        physical(B,sphere(directions[-1]),K,False,threshold)

if __name__=='__main__':
    main()


