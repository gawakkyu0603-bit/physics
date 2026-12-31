"""Independent character recursion and integer optical checks for PC-91570.

Run python audit_photon.py [path/to/check_output.txt] with Python 3.9+.
The optional path enables a direct comparison of all finite character results.
"""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import permutations
from math import factorial, gcd, prod
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Run without -O so checks are active")


@cache
def chi(shape, cycles):
    """Remove all valid first rim strips using Murnaghan-Nakayama recursion."""
    if not cycles:
        return int(shape == (0, 0, 0))
    s = 0
    for i in range(3):
        for j in range(i, 3):
            z = shape[i] + j - i - cycles[0]
            if not ((shape[j+1] if j < 2 else 0) <= z < shape[j]):
                continue
            rest = shape[:i] + tuple(d-1 for d in shape[i+1:j+1]) + (z,) + shape[j+1:]
            s += (-1)**(j-i) * chi(rest, cycles[1:])
    return s


def classes(n):
    return Counter((n//gcd(n,k),)*gcd(n,k) for k in range(n))


def join(u, v):
    out = Counter()
    for x, a in u.items():
        for y, b in v.items():
            out[tuple(sorted(x+y, reverse=True))] += a*b
    return out


def fraction(shape, group):
    degree = chi(shape, (1,)*sum(shape))
    return F(sum(v*chi(shape,t) for t,v in group.items()), sum(group.values())*degree)


def shapes(n):
    for a in range(1, n):
        for b in range(a+1):
            c = n-a-b
            if 0 <= c <= b:
                yield a, b, c


def test(n, report):
    def split(m):
        return join(classes(m), classes(n-m))

    m = n//2
    blocks = [(F(1,n), classes(n))]
    if n%2:
        blocks.append((F(n-1,n), split(m)))
    else:
        blocks.append((F(1,2), split(m if m%2 else m-1)))
        blocks.append((F(n-2,2*n), split(m if m%2==0 else m-1)))
    mixed = []
    tail = []
    for shape in shapes(n):
        val = sum(w*fraction(shape,g) for w,g in blocks)
        if n-shape[0] >= 3:
            tail.append(val)
        else:
            assert val == F(1,n)
        mixed.append(val)
    assert max(mixed) == (F(7,30) if n == 6 else F(1,n))
    report.append(f"N {n} sectors {len(mixed)} worst mixed {max(mixed)} tail mixed {max(tail,default=0)}")
    chi.cache_clear()
    return len(mixed)


def six(report):
    v4 = {(1,1,1,1):1, (2,2):3}
    groups = [("C6", classes(6)), ("C5 x C1", join(classes(5),classes(1))),
              ("C3 x C3", join(classes(3),classes(3))), ("C4 x C2", join(classes(4),classes(2))),
              ("V4 x C2", join(v4,classes(2)))]
    for name, rep in groups:
        a = {s:fraction(s,rep) for s in shapes(6)}
        assert a[5,1,0] + a[2,2,2] >= F(2,5)
        if name == "C3 x C3":
            assert max(a.values()) == F(1,5)
        report.append(name+" "+" ".join("".join(map(str,s))+"="+str(v) for s,v in a.items()))


def optical(n,U,scale,full):
    """Use integer matrix U with unitary action U/scale."""
    I=range(n)
    assert all(sum(U[i][k]*U[j][k] for k in I)==scale**2*(i==j) for i in I for j in I)
    def add(b,i): return b[:i]+(b[i]+1,)+b[i+1:]
    def poly(skip):
        d={(0,)*n:1}
        for i in I:
            if i in skip: continue
            c=Counter()
            for b,t in d.items():
                for j in I: c[add(b,j)]+=U[j][i]*t
            d=c
        return d
    def fac(b): return prod(factorial(x) for x in b)
    X=poly([])
    Y=[poly([i]) for i in I]
    Z={(i,j):poly([i,j]) for i in I for j in I if i!=j}
    S=scale**(2*n)
    assert sum(w*w*fac(b) for b,w in X.items())==S
    T1=sum(Y[i][b]**2*U[r][i]**2*fac(b) for i in I for b in Y[i] for r in I if X[add(b,r)])-S
    D=sum((F(U[r][i]**2,scale**2)-F(1,n))**2 for r in I for i in I)
    assert D<=F(T1,S)
    T2=-S
    nom=den=0
    for b in Z[0,1]:
        q=fac(b)
        H=sum(P[b]**2*q for P in Z.values())
        den+=H
        adj=set()
        for r in I:
            for t in I:
                w=sum(U[r][i]*U[t][j]*P[b] for (i,j),P in Z.items())
                a=add(add(b,r),t)
                assert w*q==X[a]*fac(a)
                if w:
                    adj.add((r,t))
                    T2+=q*sum((U[r][i]*U[t][j]*P[b])**2 for (i,j),P in Z.items())
        L=max(sum((r,p[r]) in adj for r in I) for p in permutations(I))
        if full: assert L==n
        nom+=L*H
    assert den==n*(n-1)*scale**(2*n-4)
    rho=F(nom,n*den)
    if full: assert 1+F(T2,S)>=(n-1)*(1-D)
    assert max(0,rho-(1+F(T2,S))/(n-1))**2<=4*D
    assert rho == (1 if full else F(2,n))
    print(n, "reflection" if full else "identity", "rho", rho, "D", D, "T1", F(T1,S), "T2", F(T2,S))


if __name__ == "__main__":
    report = []
    count = sum(test(n, report) for n in range(4,84))
    assert count == 17882
    six(report)
    print(count, "nonsymmetric shapes, six-port table checked")
    if len(sys.argv) > 1:
        records = Path(sys.argv[1]).read_text(encoding="utf-8").splitlines()
        assert report == records[:len(report)]
        print(len(report), "finite character records matched")
    for n in (3,5,7):
        optical(n, [[n*(i==j)-2 for i in range(n)] for j in range(n)], n, True)
        optical(n, [[int(i==j) for i in range(n)] for j in range(n)], 1, False)
