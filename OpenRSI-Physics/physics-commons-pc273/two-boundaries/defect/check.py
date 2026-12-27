"""Exact finite checks for the simultaneous defect identities. Standard Python 3."""
from itertools import product

# Gaussian integers represented by ordinary pairs of Python integers.
O, U, I = (0, 0), (1, 0), (0, 1)

def add(a, b):
    return (a[0] + b[0], a[1] + b[1])

def sub(a, b):
    return (a[0] - b[0], a[1] - b[1])

def mul(a, b):
    return (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0])

def conj(a):
    return (a[0], -a[1])

def dot(x, y):
    r = O
    for a, b in zip(x, y, strict=True):
        r = add(r, mul(a, b))
    return r

def star(M):
    return [[conj(z) for z in col] for col in zip(*M)]

def mm(A, B):
    return [[dot(row, col) for col in zip(*B)] for row in A]

def op(A, B, func):
    return [[func(a,b) for a,b in zip(x,y,strict=True)] for x,y in zip(A,B,strict=True)]

def diag(n, k):
    return [[(k,0) if i == j else O for j in range(n)] for i in range(n)]

def scale(k, M):
    return [[mul((k,0),z) for z in row] for row in M]

def gram(M):
    return mm(star(M), M)

def example(n, u):
    assert len(u) == 6 and dot(list(map(conj,u)), u) == (4, 0)
    if n == 11:
        assert sub(mul(u[0],u[4]),mul(u[1],u[3])) != O
    else:
        assert u[3:] == [mul(I,z) for z in u[:3]]
    R = star([[z] for z in u])
    Z = scale(2,R)
    delta = gram(Z)
    assert delta[0][3] != O
    assert delta[0][0] != delta[1][1] or delta[0][0] != delta[2][2]
    for s in (1,-1):
        # W consists of the first three columns of A followed by the first
        # three columns of B. All remaining columns may be chosen freely.
        zeros = [[O]*6 for _ in range(n-7)]
        if s == 1:
            W = diag(6,4) + Z + zeros
        else:
            W = op(diag(6,4),gram(R),sub) + [[O]*6] + zeros
        A, B = [[[ *row[j:j+3], *[(i-t,i+t) for t in range(n-3)] ]
                for i,row in enumerate(W)] for j in (0,3)]
        assert mm(A,B) != mm(B,A)
        assert gram(W) == op(diag(6,16),scale(s,delta),add)
        if s == 1:
            q = [[U if i == 6 else O] for i in range(n)]
            assert mm(star(q),W) == Z
            assert gram(mm(op(diag(n,1),mm(q,star(q)),sub),W)) == diag(6,16)
        else:
            assert gram(W+Z) == diag(6,16)
        for alpha,beta in product((U,I,(2,1),(-1,2)),repeat=2):
            L = scale(1,diag(3,1))
            V = [[mul(alpha,x) for x in row] for row in L] + [
                 [mul(beta,x) for x in row] for row in L]
            radius = 16*(mul(alpha,conj(alpha))[0]+mul(beta,conj(beta))[0])
            assert gram(mm(W,V)) == op(diag(3,radius),scale(s,gram(mm(Z,V))),add)
    print("n =", n, "both signs and 32 linear combinations passed")

def dimensions():
    count = 0
    for e in range(2,42):
        for k in range(2,42):
            m = e*e
            delta = min(e,k)
            N = k*(m+1) - delta
            for p in range(2, min(k-1,delta)+1):
                c = k-p
                assert p*m+c*p*delta < N
            if delta == k:
                assert m >= k*k
            for d in range(k):
                n = N - d*e
                assert n >= e*k+d+1
                assert n-e*k-d == k*e*(e-2)+(e+1)*(k-d)-delta
                count += 1
    print(count, "dimension checks passed")

if __name__ == "__main__":
    dimensions()
    example(11, [U,I,O,U,O,conj(I)])
    example(12, [U,O,U,I,O,I])

