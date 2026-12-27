"""Rational rank and curvature bounds for the second chart. Apache-2.0."""
from fractions import Fraction as F
from itertools import combinations
from diagonal import certify, normals, moments, GROUP, SITES, require

def gram_test(rows, floor, lift=None):
    a = [[sum(u*v for u,v in zip(x,y)) - floor*(i==j) +
          (1000*lift[i]*lift[j] if lift else 0)
          for j,y in enumerate(rows)] for i,x in enumerate(rows)]
    while a:
        require(a[0][0]>0)
        a = [[x-y*z/a[0][0] for x,y in zip(row[1:],a[0][1:])]
             for row,z in ((r,r[0]) for r in a[1:])]

def normsq(x):
    return sum(t*t for t in x)

def main():
    z = [F((t*10**14).__floor__(),10**14) for t in certify()]
    p = z[9:19]
    m = normals(z)
    v = [F(i,10**8) for i in (7481294,-29567807,-12248802,-8880696,
                              -15640047,1002347,92710622)]
    h = [moments(*z[39+4*j:43+4*j]) for j in range(10)]
    la = [sum(p[j]*h[j][a] for j in range(3)) for a in range(4)]
    require(0<la[0]<6 and 0<la[1]<6 and max(map(abs,la[2:]))<F(1,2))
    c = [[h[j][a]-la[a] for a in range(4)] for j in range(10)]
    w = [[p[j]*x for x in row] for j,row in enumerate(c)]
    N = [m[g][a] for g in range(3) for a in range(4)]
    require(F(9,10000)<normsq(N)<F(1,1000) and normsq(m[0])<F(1,1600))
    J = [[2*w[j][a]*int(g==GROUP[j]) for j in range(10)] +
          [F(-int(b==a)) for b in range(4)] for g in range(3) for a in range(4)]
    gram_test(J,F(1,4),N)
    for i,k in combinations(range(3),2):
        V = [[w[j][a] for j in range(10) if GROUP[j] in (i,k)] for a in range(4)]
        gram_test(V,F(169,10000))
        if (i,k)==(0,1):
            require(normsq(v)<F(1001,1000))
            require(normsq([sum(x*y for x,y in zip(v,row)) for row in V])<F(1,10**14))
            curv = sum(v[j]**2*sum(x*y for x,y in zip(m[1-GROUP[j]],w[j])) for j in range(7))
            require(curv>F(64,10000))
    neg = sum(x*(a-b) for x,a,b in zip(m[0],moments(*SITES[3]),la))
    require(neg<-F(19,100))
    print("Four rank bounds, tangent residual and opposite curvatures passed.")

if __name__ == '__main__':
    main()
