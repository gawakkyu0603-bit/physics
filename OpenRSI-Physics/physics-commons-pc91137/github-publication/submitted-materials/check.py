"""PC-91137. Standard-library consistency checks for proof.md.
Run python -B check.py with assertions enabled.
The finite transitive chain checks identities, not the spherical limit.
"""
from fractions import Fraction as Q
from math import cos, exp, expm1, fsum, pi, sin

if not __debug__:
    raise RuntimeError("Enable Python assertions")


def apply(A, f):
    return [sum(x*y for x,y in zip(row,f)) for row in A]


def solve(A, y):
    # Rational elimination, using only square nonsingular systems here.
    a = [list(row)+[v] for row,v in zip(A,y)]
    for j in range(len(y)):
        k = next(i for i in range(j,len(y)) if a[i][j])
        a[k],a[j] = a[j],a[k]
        a[j] = [v/a[j][j] for v in a[j]]
        for i in range(len(y)):
            if i != j:
                a[i] = [v-a[i][j]*w for v,w in zip(a[i],a[j])]
    return [row[-1] for row in a]


def exact_innovations(n, radius):
    # A lazy walk on a cycle mixed with a uniform step. Choose the
    # mixing weight by prescribing a rational resolvent parameter.
    states = range(n)
    m = Q(1+2*radius,n)
    cap = [(j<=radius or j>=n-radius) for j in states]
    walk = [[Q(1,2) if i==j else Q(1,4) if (i-j)%n in (1,n-1)
             else Q(0) for j in states] for i in states]
    t = Q(5,4)
    z = solve([[t*(i==j)-walk[i][j]*(not cap[j]) for j in states]
               for i in states],[Q(1)]*n)
    mean_alive = sum(z[j] for j in states if not cap[j])/n
    q = mean_alive/(1+mean_alive)
    rho = t*q
    assert 0 < q < rho < 1
    P = [[q*x+(1-q)/n for x in row] for row in walk]
    a = [v*n/sum(z) for v in z]
    assert all(x>0 for x in a)
    assert apply(P,[v*(not c) for v,c in zip(a,cap)]) == [rho*v for v in a]
    assert sum(a[j] for j in states if cap[j])/n == 1-rho
    K = [[a[(j-i)%n]*cap[(j-i)%n]/(n*m) for j in states] for i in states]
    U = [[rho*(i==j)-P[i][j]+Q(1,n) for j in states] for i in states]
    # R equals (rho I - P + Pi)^(-1)(P-Pi).
    def returns(f):
        return solve(U,[v-sum(f)/n for v in apply(P,f)])

    count = 0
    # All masks, including masks that no contact history generates.
    for g in ([1]*n, [j*j-3*j-1 for j in states]):
        for mask in range(1<<n):
            f = [Q(g[j]) if mask & (1<<j) else Q(0) for j in states]
            local = apply(K,f)
            smooth = returns(local)
            total = [x+y for x,y in zip(local,smooth)]
            cond = apply(P,total)
            old = [sum(f[j]*a[(x-j)%n] for j in states)/n for x in states]
            new = [sum(f[j]*a[(y-j)%n]*(not cap[(y-j)%n]) for j in states)/n
                   for y in states]
            assert old == [sum(f)/n-m*r for r in smooth]
            assert apply(P,new) == [rho*v for v in old]
            for x in states:
                for y in states:
                    assert new[y]-rho*old[x] == -m*(total[y]-cond[x])
                    count += 1
    print("Exact mask and transition tests", n, radius, count)


def spectral_checks():
    for a in (1, 2, 7, 50, 1024):
        assert sum(Q(2*k+1,k**2*(k+1)**2) for k in range(1,a+1)) == 1-Q(1,(a+1)**2)
    for kappa in (0.25, 1., 5.):
        for degree in (1, 2, 11):
            lam = degree*(degree+1)
            h = 1e-10
            p = exp(-kappa*h*lam)
            gap = -expm1(-kappa*h*lam)
            rho = 1-h*h
            r = p/(gap-h*h)
            beta = (h*gap*(1+p))**0.5*r/rho
            assert abs(beta**2*kappa*lam/2-1) < 1e-6
    print("Exact tail sums and numerical mode normalizations passed")


def lens_checks():
    # Midpoint integration after x=2 cos(theta), no small disk subtraction.
    n = 100000
    step = pi/(2*n)
    samples = []
    for j in range(n):
        theta = (j+0.5)*step
        lens = (2*theta-sin(2*theta))/pi
        samples.append((8*cos(theta)*sin(theta)*step,lens))
    def H(t):
        return fsum(w*(expm1(t*l)-t*l) for w,l in samples)
    def bracket(t):
        return fsum(w*l*exp(t*l) for w,l in samples)-1
    assert abs(bracket(0)) < 1e-7
    for t in (0.25, 0.5, 1., 2.):
        eps = 1e-5
        assert abs((H(t+eps)-H(t-eps))/(2*eps)-bracket(t)) < 1e-7
        print(f"t={t:g}, H(t)={H(t):.8f}, predicted variance at kappa=1 is {H(t)+2*t*t:.8f}")


if __name__ == "__main__":
    exact_innovations(5,0)
    exact_innovations(7,1)
    spectral_checks()
    lens_checks()
