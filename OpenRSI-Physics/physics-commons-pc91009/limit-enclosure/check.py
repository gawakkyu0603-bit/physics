"""PC-91009. Run python -B check.py with python-flint 0.9.0.
All accepted inequalities use exact integers, rational numbers or Arb balls.
The floating calculation merely selects an integer density on each cell.
"""
from flint import arb, ctx, fmpq, fmpq_mat
from math import pi, tan, log, prod
from sys import argv

ctx.prec = 144
SCALE = 10**11
TAIL = 8
DEFAULT = 131072


def require(test):
    if not test:
        raise ArithmeticError("Certificate failed")


def cells(n):
    # Starting at zero in y, give lengths and center distances to 1,
    # in respective units of 1/n^3 and 1/(2 n^3). g is the right gap.
    require(n > TAIL)
    for j in range(n-1, TAIL-1, -1):
        g = j**3
        length = (j+1)**3 - g
        require(0 < 2*length <= g)
        yield length, 2*g+length, g
    yield TAIL**3, TAIL**3, 0


def pivots(w, a):
    d = 1
    for weight, ratio in zip(w,a):
        p = 1-weight*d
        yield d,p,ratio,weight
        d = 1+ratio*(d/p-1)


def gradient(rows):
    z = 0
    g = []
    for d,p,a,w in reversed(rows):
        z = w/p + z*a/(p*p)
        g.append(d+d*d*z)
    return list(reversed(g))


def dense_test():
    for n in (1, 2, 5, 10, 17):
        b = [fmpq(i+1,i+3) for i in range(n-1)]
        w = [fmpq(i+2,2*n*n+3) for i in range(n)]
        a = [v*v for v in b]+[fmpq(0)]
        rows = list(pivots(w,a))
        K = [[prod(b[min(i,j):max(i,j)]) for j in range(n)] for i in range(n)]
        M = fmpq_mat([[int(i==j)-K[i][j]*w[j] for j in range(n)] for i in range(n)])
        require(M.det()==prod(row[1] for row in rows))
        direct = M.inv()*fmpq_mat(K)
        require([direct[i,i] for i in range(n)]==gradient(rows))
    print("Exact dense determinant and derivative checks passed")


def guess(n):
    sizes = [l/n**3 for l,t,g in cells(n)]
    v = [(1+0.36/tan(pi*t/(4*n**3))**2)**(-1.5) for l,t,g in cells(n)]
    a = [x/y for x,y in zip(v[1:],v)]+[0.]
    w = [0.5*r for r in sizes]
    for _ in range(14):
        rows = list(pivots(w,a))
        g = gradient(rows)
        budget = log(2.)+sum(log(row[1]) for row in rows)+sum(x*y for x,y in zip(g,w))
        f = [budget/y for y in g]
        w = [x*y for x,y in zip(f,sizes)]
    return [round(x*SCALE) for x in f]


def exact_ratios(n):
    previous = None
    for l,t,g in cells(n):
        u = (arb(t)/(4*n**3)).tan_pi()
        v = 1+(arb(3)/(5*u))**2
        v = 1/(v*v.sqrt())
        require(v>0)
        if previous is not None:
            require(previous>v)
            yield v/previous
        previous = v
    yield arb(0)


def certificate(n):
    f = guess(n)
    parts = list(cells(n))
    require(len(f)==len(parts) and min(f)>0 and sum(l for l,t,g in parts)==n**3)
    v = [arb(l)/n**3 for l,t,g in parts]
    w = [l*x/SCALE for l,x in zip(v,f)]
    m = sum(w)
    require(m<1)
    a = list(exact_ratios(n))
    rows = list(pivots(w,a))
    require(all(row[1]>0 for row in rows))
    cost = -sum(row[1].log() for row in rows)
    deriv = gradient(rows)
    require(all(t>0 for t in deriv))
    # Cell error and exponential-moment inflation. Omit the final cell.
    budget = arb(2).log()
    ell = arb(0)
    enlarged = []
    for sz,x,g,(length,t,gap) in zip(v,w,deriv,parts):
        if gap:
            r = arb(length)/gap
            ell += sz*(g.log()-3*r*r/8 - 3*x*r/(4*(1-m)))
            enlarged.append(x*(1+5*r*r/4))
    upper = (budget-cost+sum(x*g for x,g in zip(w,deriv)))*(-ell).exp()/2
    require(sum(enlarged)<1)
    bound = w[-1]/(1-m)
    for d,p,ratio,x in pivots(enlarged,a):
        require(p>0)
        bound -= p.log()
    scale = min(arb(1),(budget/bound).lower())
    require(0<scale<=1)
    lower = scale*(sum(sz*(arb(x)/SCALE).log() for sz,x in zip(v,f))).exp()/2
    require(0<lower<upper)
    print("Grid parameter",n,"cells",len(w))
    print("Atomic cost",cost)
    print("Upper estimate on continuous cost",bound)
    print("Lower certificate",lower)
    print("Upper certificate",upper)
    print("Width",upper-lower)
    return lower,upper


if __name__ == '__main__':
    dense_test()
    n = int(argv[1]) if len(argv)>1 else DEFAULT
    lower,upper = certificate(n)
    if n == DEFAULT:
        require(lower > arb(298599786)/10**9 and upper < arb(298599787)/10**9)
        print("PASS 0.298599786 < C < 0.298599787")
