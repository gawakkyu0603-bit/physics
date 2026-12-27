# SPDX-License-Identifier: Apache-2.0
"""PC-90967. Independent birth-chain reconstruction of Zhang & Cui's
center / shifted determinant test (#8651, sections 6-7). Python 3.9+.
Map keys (r,h) denote t**h exp(-rt). No data files or floating point.
"""
from fractions import Fraction as Q
from math import comb, lcm
from collections import defaultdict

def solve(f, a, b):
    # Unique solution to z' + a*z = b*f with z(0)=0.
    z = defaultdict(Q)
    for (r,h), v in f.items():
        if a == r:
            z[r,h+1] += v*b/(h+1)
        else:
            x = v*b/(a-r)
            for u in range(h, -1, -1):
                z[r,u] += x
                x = -x*u/(a-r)
    z[a,0] -= sum(v for (r,h),v in z.items() if h == 0)
    return {k:v for k,v in z.items() if v}

def witness(n):
    # x=1+y=p/(1-p), H=(1+x)^n J. Develop H directly in y.
    m = n-1
    F = {(0,0):Q(1)}
    A = defaultdict(lambda:[Q(0)]*(n+1))
    def add(f, c, shift, j, k):
        # c exp(shift*t) f x^j (1+x)^k
        for i in range(j+1):
            for l in range(k+1):
                w = comb(j,i)*comb(k,l)*2**(k-l)*c
                for (r,h), v in f.items():
                    A[r-shift,h][i+l] += w*v
    for j in range(1,m+1):
        add(F, j, 1, j, m-j)
        add(F, -j, 0, j, m-j)
        d = j*(m-j)
        F = solve(F,d,d if d else 1)
        add(F,-Q(j,m-j) if d else -m*m,0,j+1,m-j)
    den = lcm(*(v.denominator for a in A.values() for v in a))
    return {k:[int(den*v) for v in a] for k,a in A.items() if any(a)}

def shifted(A,n):
    # H H_ty - H_y H_t. Pair powers i<j in the odds polynomial.
    out = defaultdict(lambda:[0]*(2*n-1))
    for (r,h), a in A.items():
        for (s,k), b in A.items():
            if (s,k) <= (r,h): continue
            p = out[r+s,h+k]
            if h != k: q = out[r+s,h+k-1]
            for i in range(n):
                for j in range(i+1,n+1):
                    u = (j-i)*(a[i]*b[j]-a[j]*b[i])
                    p[i+j-1] += (r-s)*u
                    if h != k: q[i+j-1] += (k-h)*u
    return {key:v for key,v in out.items() if any(v)}

def certify(P):
    width = len(next(iter(P.values())))
    found = [False]*width
    steps = 0
    while P:
        R = max(r for r,h in P)
        init = [0]*width
        nex = defaultdict(lambda:[0]*width)
        for (r,h), a in P.items():
            if R != r:
                b = nex[r,h]
                for i,x in enumerate(a): b[i] += (R-r)*x
            b = nex[r,h-1] if h else init
            for i,x in enumerate(a): b[i] += (h or 1)*x
        if min(init)<0: raise ArithmeticError((R,steps,"negative"))
        found = [b or x>0 for b,x in zip(found,init)]
        P = {key:v for key,v in nex.items() if any(v)}
        steps += 1
    if not all(found): raise ArithmeticError("missing strict coefficient")
    return steps

if __name__ == '__main__':
    print("N center shifted_W coefficients")
    for n in range(3,33):
        A = witness(n)
        C = {key:[a[0]] for key,a in A.items() if a[0]}
        print(n, certify(C), certify(shifted(A,n)), 2*n,flush=True)
    print("PASS N=3..32, center and every shifted coefficient")
