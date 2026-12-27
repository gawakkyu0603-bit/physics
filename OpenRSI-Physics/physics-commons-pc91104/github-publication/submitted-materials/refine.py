"""Optional refinement of the certified bracket. Run check.py first."""
from fractions import Fraction as F
from math import factorial
import sys
import check
from check import A, HI, LO, Profile, ball, ctx, require


class Refined(Profile):
    def __init__(self, q, bits):
        self.q = ball(q)
        self.d = d = 1/self.q
        self.coef = [[1/(factorial(n)*(1+n*self.q)**k)
                      for n in range(check.N+1)] for k in (2,1)]
        C = (1+d).gamma()*A(4).log()

        def sign(a):
            value = self.series(0,a) - C*a**(-d)
            return (value > 0) - (value < 0)

        l,h = A(5)/2,A(13)/5
        require(sign(l) < 0 and sign(h) > 0, "scale endpoints")
        for _ in range(bits):
            m = (l+h)/2
            c = sign(m)
            if c < 0:
                l = m
            elif c > 0:
                h = m
            else:
                # If m is an exact zero, test points on either side.
                low,high = (l+m)/2,(m+h)/2
                if not (sign(low) < 0 and sign(high) > 0):
                    break  # retain the proved bracket and allow a higher-precision retry
                l,h = low,high
        self.a = l.union(h)
        self.H1 = self.at(F(1))[0]


def uniform_checks():
    """Check the fixed auxiliary bounds for the full starting q interval."""
    ctx.prec = 224
    q = ball(LO).union(ball(HI))
    d = 1/q
    Z = (1+d).gamma()
    for a, direction in [(A(5)/2,-1), (A(13)/5,1)]:
        w = A(1)
        total = A(1)
        for n in range(1,131):
            w = -a*w/n
            total += w/(1+n*q)**2
        total += A(0, A(16)**131/factorial(131))
        require(direction*(total-Z*a**(-d)*A(4).log())>0, "uniform scale")
    require(A(13)/5*A(16)**q < 16, "series domain")
    bound = 9*(3*d).gamma()/d.gamma()*(A(5)/2)**(-2*d)/(2*A(1).exp())
    require(bound < 2, "uniform tail")
    print("Uniform tail bound", bound)


def classify(q, bits):
    ctx.prec = bits*2+32
    check.N = bits+10
    Profile.at.cache_clear()
    f = Refined(q,bits)
    cells = [(F(-1),F(0)),(F(0),F(1,4))]
    # Breadth-first traversal, increasing permitted work at successive precisions.
    for i in range(16*bits):
        if i == len(cells):
            return 1
        l,h = cells[i]
        c,rad = (l+h)/2,ball((h-l)/2)
        v,slope = f.point(c)
        if v > 0:
            return -1
        B = f.second(l,h)
        if l*h == 0:
            if B < 0:
                continue
        elif v+abs(slope)*rad+abs(B)*rad**2/2 < 0:
            continue
        cells.extend(((l,c),(c,h)))
    return 0


def refine(tolerance):
    require(tolerance > 0, "positive tolerance")
    uniform_checks()
    l,h = LO,HI
    while h-l > tolerance:
        bits = 144
        while True:
            for p in ((2*l+h)/3,(l+2*h)/3):
                result = classify(p,bits)
                if result:
                    break
            if result:
                break
            bits *= 2
        if result < 0:
            l = p
        else:
            h = p
    return l,h


if __name__ == "__main__":
    tolerance = F(sys.argv[1]) if len(sys.argv)>1 else F("1e-21")
    lower,upper = refine(tolerance)
    print("lower", lower, "upper", upper, "width", upper-lower)

