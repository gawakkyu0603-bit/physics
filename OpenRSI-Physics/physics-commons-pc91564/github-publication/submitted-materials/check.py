"""Finite checks of the identities in proof.md, Python standard library only.

Exact arithmetic tests algebra using synthetic rational potentials. The second
part independently checks the flux normalization in the physical model with
floating-point numbers. Neither calculation is needed for the analytic proof.
"""
from fractions import Fraction as F
from math import cosh, sinh
from sys import version_info


def require(ok, why):
    if not ok:
        raise ArithmeticError(why)


def solve(A, b):
    """Positive definite real system, direct elimination and determinant."""
    n = len(b)
    M = [row[:] + [rhs] for row, rhs in zip(A, b)]
    det = 1
    for i in range(n):
        d = M[i][i]
        require(d > 0, "nonpositive pivot")
        det *= d
        for j in range(i+1, n):
            if M[j][i]:
                k = M[j][i] / d
                for m in range(i+1, n+1):
                    M[j][m] -= k*M[i][m]
    x = [0]*n
    for i in range(n-1, -1, -1):
        x[i] = (M[i][n]-sum(M[i][j]*x[j] for j in range(i+1, n))) / M[i][i]
    return x, det


def matrix(z, C, S, data):
    # Real 2-vector = real and imaginary parts of the first transformed shear.
    require(C*C+S*S == 1, "unit phase")
    n = len(data)
    A = [[0*z for _ in range(2*n)] for _ in range(2*n)]
    der = [[0*z for _ in range(2*n)] for _ in range(2*n)]
    cc, ss = [1], [0]
    for j, (a, c) in enumerate(data):
        co = cc[-1]*C - ss[-1]*S
        si = cc[-1]*S + ss[-1]*C
        cc.append(co)
        ss.append(si)
        k = 2*j
        A[k][k] = 1+a-c*co
        A[k+1][k+1] = 1+a+c*co
        A[k+1][k] = A[k][k+1] = c*si
        der[k][k] = (j+1)*c*si
        der[k+1][k+1] = -(j+1)*c*si
        der[k+1][k] = der[k][k+1] = (j+1)*c*co
        if j:
            for i in (k,k+1):
                A[i-2][i] = A[i][i-2] = -z
    return A, der, ss


def exact(z, C, S, data):
    n = len(data)
    A, der, ss = matrix(z, C, S, data)
    rhs = [z] + [0*z]*(2*n-1)
    y, det = solve(A, rhs)
    # Differentiate Ay=s. The derivative of W/2 is -z*y'[0].
    b = [-sum(t*v for t,v in zip(row,y)) for row in der]
    yp, _ = solve(A,b)
    half = -z*yp[0]
    require(half == -sum(t*v for t,v in zip(y,b)), "energy derivative")
    ell = [0]
    P = [F(1)]
    f = [0]
    for j in range(1,n+1):
        k = 2*(j-1)
        a,b = (F(1),F(0)) if j == 1 else (y[k-2],y[k-1])
        ell.append(a*y[k]+b*y[k+1])
        require(ell[-1] > 0, "transfer positivity")
        # Compute the 2x2 transfer by two independent columns of the inverse.
        tail = [row[k:] for row in A[k:]]
        u,_ = solve(tail,rhs[:len(tail)])
        v,_ = solve(tail,[0*z,z]+[0*z]*(len(tail)-2))
        P.append(P[-1]*(u[0]*v[1]-u[1]*v[0]))
        sub = [row[k+2:] for row in A[k+2:]]
        _, minor = solve(sub,[0*z]*len(sub))
        require(P[-1] == z**(2*j)*minor/det, "determinant telescope")
        f.append(P[-1]*data[j-1][1])
    # Equation (6), with finite sine sums. Their individual signs are not used.
    ans = sum(k*f[k]*ss[k] for k in range(1,n+1))
    for i in range(1,n+1):
        part = sum(k*ss[k]*f[j]*f[j+k] for j in range(i,n+1)
                   for k in range(1,n-j+1))
        ans += 2*ell[i]*part/(z*P[i-1]*P[i])
    require(isinstance(ans,F) and half == ans, "sine series identity")


def physical():
    # Pinned example, h=1/2, b=1, epsilon=4/5. Use the original boundary
    # eigenvalues instead of the partial-fraction or Gaussian representations.
    data=[]
    for n in range(1,49):
        t=n/2
        s,c=sinh(t),cosh(t)
        L = 2*n*s*s/(s*c-t)
        H = 2*n*c*c/(s*c+t)
        data.append(((1/H+1/L)/2,(1/H-1/L)/2))
    z=.4
    cases=[(1,0,67938387),(.6,.8,69678975),(0,1,71877820),(-1,0,74728599)]
    for C,S,lo in cases:
        A,_,_=matrix(z,C,S,data)
        y,_=solve(A,[z]+[0.]*(len(A)-1))
        W=1-2*z*y[0]
        require(lo/1e8<W<(lo+1)/1e8,"example comparison")
        print(f"cos={C:g}, sin={S:g}, W_48={W:.12f}")


if __name__ == "__main__":
    print("Python", ".".join(str(x) for x in version_info[:3]))
    tests = 0
    for N in (1,2,5,9):
        data=[(F(5*n+3,7*n+1), F(n,3*n+7)) for n in range(1,N+1)]
        for z in (F(1,5),F(49,100)):
            for r in (F(1,8), F(1,2), F(1), F(2), F(7)):
                exact(z,(1-r*r)/(1+r*r),2*r/(1+r*r),data)
                tests+=1
    print("Exact energy, transfer determinants and paired sine sums:",tests,"passed")
    physical()
    print("Physical example: 4 floating-point comparisons passed")

