"""Exact counting checks and deterministic numerical diagnostics. Python 3.9+."""
from fractions import Fraction as F
from math import comb, erf, erfc, sqrt, exp, log2, pi, fsum
from itertools import product

def require(b):
    if not b:
        raise ArithmeticError("diagnostic mismatch")

# Rows x, columns b, in the mixed example. Common denominator twelve.
joint = ((6,2),(1,3))
marg = [sum(row) for row in joint]
p = [[F(row[b],sum(col[b] for col in joint)) for b in range(2)] for row in joint]
require(p[0] == [F(6,7),F(2,5)])
ratio = p[0][0]**3*p[0][1]/(p[1][0]*p[1][1]**3)
require(ratio == F(400,49))
print("posterior given b, for x=0:", *p[0], "ratio:", ratio)
cases = 0
for n in range(1,8):
    for j in range(n+1):
        b = [0]*j+[1]*(n-j)
        vals = [F(1)]
        for v in b:
            vals = [a*row[v] for a in vals for row in p]
        require(sum(vals) == 1)
        for threshold in set(vals):
            direct = sum(a >= threshold for a in vals)
            weighted = sum(a*(1/a) for a in vals if a >= threshold)
            require(direct == weighted)
            # Match by binomial classes, without listing strings
            exact = sum(comb(j,i)*comb(n-j,k) for i in range(j+1) for k in range(n-j+1)
                if p[0][0]**i*p[1][0]**(j-i)*p[0][1]**k*p[1][1]**(n-j-k) >= threshold)
            require(exact == direct)
            cases += 1
print("exact threshold counts:",cases)
phi = lambda x: erfc(-x/sqrt(2))/2
def window(s,u,v):
    if v==0:
        return phi(s/sqrt(u))
    if u==0:
        return sqrt(phi(s/sqrt(v)))
    return fsum(exp(-z*z/2)*sqrt(phi((s-z*sqrt(u))/sqrt(v)))
                for z in (i/256 for i in range(-2560,2561)))/(256*sqrt(2*pi))
for j in range(-8,9):
    s=j/4
    g=[window(s,i/16,1-i/16) for i in range(17)]
    require(all(a>b for a,b in zip(g,g[1:])))
print("normal mixture comparisons (quadrature):",17*16)
a=[sum(-joint[x][b]*log2(p[x][b])/marg[x] for b in range(2)) for x in range(2)]
h=sum(marg[x]*a[x]/12 for x in range(2))
u=sum(marg[x]*(a[x]-h)**2/12 for x in range(2))
v=sum(joint[x][b]*(-log2(p[x][b])-a[x])**2/12 for x,b in product(range(2),repeat=2))
require(u>0 and v>0)
def bin(n,i,t):
    return comb(n,i)*t**i*(1-t)**(n-i)
for n in (4,16,64,128):
    total=0
    for j in range(n+1):
        row0=[bin(j,i,0.75) for i in range(j+1)]
        row1=[bin(n-j,k,0.25) for k in range(n-j+1)]
        A=[-i*log2(p[0][0])-(j-i)*log2(p[0][1]) for i in range(j+1)]
        B=[-k*log2(p[1][0])-(n-j-k)*log2(p[1][1]) for k in range(n-j+1)]
        q=fsum(r*t for i,r in enumerate(row0) for k,t in enumerate(row1) if A[i]+B[k]<=n*h)
        total+=bin(n,j,2/3)*sqrt(q)
    print("n=%3d W(nh)=%.7f G(0)=%.7f" % (n,total,window(0,u,v)))
print("Diagnostics only. No fit or quadrature is used in the proof.")
