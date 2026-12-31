"""Finite checks of commuting.md and limits.md. Standard library only."""
from fractions import Fraction as F
from itertools import product
from math import ceil, log2, log, sqrt
from random import Random

rng = Random(1593)


def check(condition):
    if not condition:
        raise ArithmeticError("test failed")


def rotation(a, b, c):
    check(a*a+b*b == c*c)
    return [[F(a,c),F(b,c)],[F(-b,c),F(a,c)]]


def kron(a,b):
    return [[x*y for x in row for y in col] for row in a for col in b]


def block(a,b):
    return [r+[F(0)]*len(b) for r in a]+[[F(0)]*len(a)+r for r in b]


def top(c,cap):
    remaining = F(1)
    total = F(0)
    for y in sorted(range(len(c)), key=lambda y:c[y], reverse=True):
        v = min(remaining,cap[y])
        total += v*c[y]
        remaining -= v
    return total


def masks(v,M,N):
    # Columns b are mutually orthogonal unit vectors. Environment dimension one.
    n = len(v)
    I = range(n)
    for b,k in product(I,repeat=2):
        check(sum(v[y][b]*v[y][k] for y in I)==int(b==k))
    T = [[v[y][b]**2 for y in I] for b in I]
    # For the rank-one Choi matrix, sum |v_yb|^2 / T_b(y) <= M is CP domination.
    check(sum(bool(x) for row in v for x in row) <= M)
    levels = [1<<j for j in range(M.bit_length())]
    check(levels[-1] == M)
    s = 1+ceil(log2(n))
    C = 4*len(levels)*s*s
    count = 0
    for _ in range(N):
        z = [rng.randrange(1,10) for b in I]
        p = [x*x for x in z]    # common normalization cancels
        c = {K:[rng.choice([0,1,3,9,27,81,243,729]) for y in I] for K in levels}
        d = [sum(top(c[K],[K*x for x in T[b]]) for K in levels) for b in I]
        u = [[next((K for K in levels if c[K][y]<=2*d[b]),M)
              for y in I] for b in I]
        rhs = sum(x*y for x,y in zip(p,d))
        total = F(0)
        for K in levels:
            count += int(any(K in labels for labels in u))
            for b in I:
                check(K*sum(T[b][y] for y in I if u[b][y]==K) <= 1)
            w = [sum(z[b]*v[y][b] for b in I if u[b][y]==K) for y in I]
            R = [K*sum(p[b]*T[b][y] for b in I if u[b][y]==K) for y in I]
            check(all(R[y] or w[y]==0 for y in I))
            check(sum(w[y]**2/R[y] for y in I if R[y])<=F(M,K))
            cost = sum(c[K][y]*w[y]**2 for y in I)
            check(cost <= (1 if K==M else 4*s*s)*rhs)
            total += cost
        check(total <= C*rhs)
    return count


def phase():
    # Orthogonal pure comparator columns and coherent target. A Walsh sign
    # ensemble dephases the target exactly before the sign corrections.
    count = 0
    for m in range(6):
        n = 1<<m
        z = [rng.randrange(1,10) for i in range(n)]
        for a,b in product(range(n),repeat=2):
            gram = sum((-1)**(((a^b)&j).bit_count()) for j in range(n))
            check(gram*z[a]*z[b] == n*(a==b)*z[a]**2)
            count += 1
    return count


def H(v):
    return -v*log2(v)-(1-v)*log2(1-v)


def constants():
    # Floating point margins used only as an illustration of the strict bounds.
    t = 4/5
    c,s = 2*sqrt(t*(1-t)),(2*t-1)**2
    u = sqrt(c*c+s*s)
    lam,d = (1+u)/2,c/u
    delta,beta,rho,gamma = (1-d)/2,0.1,0.04,0.0001
    Q = H(delta+beta)
    margins = [-gamma*log2((1-lam)/lam),
               2*(beta-gamma)**2/log(2)-H(gamma),
               -(rho-2*gamma)*log2(d)-H(gamma),
               (1-Q-H(rho))/2]
    check(min(margins)>0.0002)
    print("illustrative lambda and margins",*(f"{x:.8f}" for x in [lam]+margins))


if __name__ == "__main__":
    a,b = rotation(3,4,5),rotation(7,24,25)
    cases = [(a,4),(b,4),(block(a,b),8),(kron(a,b),16)]
    n = sum(masks(v,M,250) for v,M in cases)
    print("weighted mask tests 1000, occupied levels across tests",n)
    print("exact sign identities",phase())
    constants()
