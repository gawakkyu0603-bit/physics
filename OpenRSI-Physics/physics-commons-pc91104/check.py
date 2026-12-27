"""PC-91104. Reproduce the numerical enclosure in proof.md using python-flint."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from flint import arb as A, ctx

ctx.prec = 224
LO = F("0.62774388432182114186")
HI = F("0.62774388432182114187")
N = 130
LOG4 = A(4).log()


def require(test, description):
    if not test:
        raise ArithmeticError(description)


def ball(x):
    return A(x.numerator)/x.denominator


def shape(r):
    d = 1-4*r+r*r
    return 1/d, r*r/d, (1-r)**2/d


class Profile:
    """Unnormalised stretched-exponential response with b=1 and H(1)=log(4)."""

    def __init__(self, q):
        self.q = ball(q)
        self.d = d = 1/self.q
        self.coef = [[1/(factorial(n)*(1+n*self.q)**k)
                      for n in range(N+1)] for k in (2, 1)]
        gamma = (1+d).gamma()

        def target(a):
            return self.series(0, a) - LOG4*gamma*a**(-d)

        left, right = A(5)/2, A(13)/5
        require(target(left) < 0 and target(right) > 0, "initial scale")
        for _ in range(150):
            mid = (left+right)/2
            t = target(mid)
            if t < 0:
                left = mid
            elif t > 0:
                right = mid
            else:
                raise ArithmeticError("scale bisection inconclusive")
        self.a = left.union(right)
        self.H1 = self.at(F(1))[0]

    def series(self, k, w):
        coeff = self.coef[k]
        y = coeff[-1]
        for c in reversed(coeff[:-1]):
            y = c-w*y
        require(w >= 0 and w < 16, "Taylor domain")
        return y + A(0, A(16)**(N+1)/factorial(N+1))

    @lru_cache(None)
    def at(self, u):
        x = ball(u)
        w = self.a*x**self.q
        return x*self.series(0, w), self.series(1, w), (-w).exp()

    def point(self, r):
        (X, mx, _), (Y, my, _), (S, ms, _) = map(self.at, shape(r))
        r = ball(r)
        D = 1-4*r+r*r
        W = X+Y-2*S+self.H1
        Wp = ((4-2*r)*mx+2*r*(1-2*r)*my-4*(1-r*r)*ms)/D**2
        return W, Wp

    def second(self, lo, hi):
        """An interval containing W'' on a one-sided cell, including 0 by continuity."""
        require(lo*hi >= 0, "split at 0")
        r = ball(lo).union(ball(hi))
        left, right = shape(lo), shape(hi)
        D = ball(1-4*lo+lo*lo).union(ball(1-4*hi+hi*hi))
        a = 4-2*r
        deriv = ((a, -2, a*a/D**3),
                 (2*r*(1-2*r), 2-8*r, 4*(1-2*r)**2/D**3),
                 (2*(1-r*r), -4*r, 4*(1+r)**2/D**3))
        total = A(0)
        for x, y, (g, gp, ratio), weight in zip(left, right, deriv, (1,1,-2)):
            (_, m1, f1), (_, m2, f2) = self.at(x), self.at(y)
            m, f = m1.union(m2), f1.union(f2)
            total += weight*((f-m)*ratio + m*(gp/D**2+2*a*g/D**3))
        return total

    def upper(self):
        mom2 = (3*self.d).gamma()/self.d.gamma()*self.a**(-2*self.d)
        tail = 9*mom2/(2*A(1).exp())
        require(tail < 2, "infinite tail")
        print("tail constant", tail)
        work = [(F(-1),F(0),0), (F(0),F(1,4),0)]
        counts = [0,0]
        depth = 0
        while work:
            l,h,k = work.pop()
            depth = max(k, depth)
            require(k < 130, "cell depth")
            bound = self.second(l,h)
            if l*h == 0:
                if bound < 0:
                    counts[0] += 1
                    continue
            else:
                c = (l+h)/2
                rad = ball((h-l)/2)
                val, slope = self.point(c)
                if val + abs(slope)*rad + abs(bound)*rad**2/2 < 0:
                    counts[1] += 1
                    continue
            mid = (l+h)/2
            work.extend(((l,mid,k+1), (mid,h,k+1)))
        print("binary leaves, Taylor leaves, maximum depth", *counts, depth)


def main():
    lower = Profile(LO)
    r = F("-0.00391498892010296128")
    W = lower.point(r)[0]
    require(W > 0, "strict violation")
    print("lower q, scale, unnormalised excess", LO, lower.a, W)
    upper = Profile(HI)
    print("upper q, scale", HI, upper.a)
    upper.upper()
    print("PASS, strict bracket width", HI-LO)


if __name__ == "__main__":
    main()
