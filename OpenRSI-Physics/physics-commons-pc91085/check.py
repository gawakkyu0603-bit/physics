"""PC-91085. Exact residual bounds for a two-channel convolution.
Run with Python 3 and assertions enabled. No external libraries.
"""
if not __debug__:
    raise RuntimeError("Run with assertions enabled")
from fractions import Fraction as Q
from collections import defaultdict

# Numerical design used 128 Fourier samples of the inverse symbol.
# The coefficients below are fixed proposals. Only exact residuals matter.
rows = [
  [273,-1226,-60,270],
  [6079,-27313,-1337,6006],
  [135391,-608275,-29773,133763],
  [3015252,-13546688,-663069,2978983],
  [67151706,-301693900,-14766990,66343973],
  [-752067251,-734480989,-328870855,-779311370],
  [-492438500,-296459622,-763446221,-521401104],
  [-169288564,-98736624,-306820016,-179648987],
  [-56134494,-32728045,-102174266,-59572136],
  [-18606257,-10847970,-33867485,-19745696],
  [-6167190,-3595645,-11225646,-6544866],
  [-2044164,-1191805,-3720829,-2169347],
  [-677554,-395033,-1233298,-719047],
  [-224581,-130937,-408786,-238334],
  [-74439,-43400,-135495,-78998],
  [-24673,-14385,-44911,-26184],
  [-8178,-4768,-14886,-8679]]
B = {(i,j,t-5):Q(row[2*i+j],10**7) for t,row in enumerate(rows)
     for i in range(2) for j in range(2)}
A,err=defaultdict(Q),defaultdict(Q)
center=[Q(583030,10**6),Q(568513,10**6)]
rad=Q(260,10**6)
cap=Q(3,5)
N=40
def g(t):
    return t*(1-t)**5
for i in (0,1):
    lo=x=hi=Q(1)
    for j in range(1,N+1):
        c=center[(i+j-1)%2]
        x*=c
        lo*=c-rad
        hi*=c+rad
        assert 0<lo<=x<=hi<=cap**j
        values=[g(lo),g(hi)]
        if lo<=Q(1,6)<=hi:
            values.append(g(Q(1,6)))
        delta=max(abs(g(x)-v) for v in values)
        for k in range(j):
            key=(i,(i+k)%2,(i+k)//2)
            A[key]+=(-1)**(j+1)*g(x)
            err[key]+=delta
# Sum of j times cap**j for j > N, covering all omitted terms
tail=cap**(N+1)*((N+1)-N*cap)/(1-cap)**2
R=defaultdict(Q)
for i in (0,1):
    R[i,i,0]=Q(1)
for (i,j,t),v in B.items():
    for (h,k,s),u in A.items():
        if j==h:
            R[i,k,t+s]-=v*u

def norm(M,a,b):
    return max(sum(abs(v)*(a**(-t) if t>=0 else b**(-t))
                   for (i,j,t),v in M.items() if i==row) for row in (0,1))

def show(x):
    return str((x*10**6).__ceil__())+'/1000000'

# q**n is the norm multiplier on a block at n.
for a,b in [(Q(1),Q(1)),(Q(2),Q(2)),(Q(3),Q(31,10))]:
    beta=norm(B,a,b)
    perturb=norm(err,a,b)+tail
    residual=norm(R,a,b)
    bound=residual+beta*perturb
    print('q in',str(a),str(b),'B <=',show(beta),'A error <=',show(perturb),
          'residual <=',show(residual),'total <=',show(bound))
    assert bound<1
print("All contraction inequalities hold.")


"""Exact checks of finite ingredients in the rigidity section of solution.md, using only Python 3."""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import factorial


def require(ok, explanation):
    if not ok:
        raise AssertionError(explanation)


states = list(combinations(range(6), 3))
paths = {}
wraps = 0
arcs = 0
for triple in states:
    paths[triple] = []
    for j in range(3):
        dst = list(triple)
        dst[j] = (dst[j]+1) % 6
        if len(set(dst)) < 3:
            continue
        inversions = sum(dst[p] > dst[q] for p, q in combinations(range(3), 2))
        require(inversions % 2 == 0, (triple, dst, "negative coefficient"))
        arcs += 1
        if triple[j] == 5:
            wraps += 1
        else:
            paths[triple].append(tuple(sorted(dst)))


@lru_cache(None)
def path_count(triple):
    if triple == (3, 4, 5):
        return 1
    return sum(path_count(child) for child in paths[triple])


require(all(path_count(t) > 0 for t in states), "lost the positive path to D345")
require(path_count((0, 1, 2)) == 42, "unexpected number of shortest paths")
print(f"PASS {len(states)} minors, {arcs} positive transitions, {wraps} wrap terms")


def entry(i, j):
    return Fraction(1, factorial(j-i)) if j >= i else Fraction(0)


def det3(matrix):
    (a,b,c),(d,e,f),(g,h,i) = matrix
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


# At A=0 and unit propagation time, all solutions are quintic polynomials.
# Compare the determinants from those polynomials to the enumerated paths.
def minor(triple):
    return det3([[entry(i,j) for j in (3,4,5)] for i in triple])


for t in states:
    require(minor(t) == Fraction(path_count(t), factorial(12-sum(t))),
            (t, "direct determinant mismatch"))
print("PASS polynomial propagation on all minors, D012(1) =", minor((0,1,2)))


# The unit-interval contact solution Z=x^3(1-x)^2/2 has Z''(1)=1.
for j in (3,4,5):
    value = sum(entry(j,n)*factorial(n)*coeff
                for n, coeff in zip((3,4,5),(Fraction(1,2), -1, Fraction(1,2))))
    require(minor((0,1,j))/minor((0,1,2)) == value, (j, "Cramer ratio"))
print("PASS contact coefficients for the zero feedback case")


# A combinatorial analogue of the phase-envelope inequality. This is
# a diagnostic on finite circles, not a discretization of an ODE solution.
tests = 0
for n in (7, 16, 29):
    for length in range(1,n):
        intervals = [{(theta+i) % n for i in range(length)} for theta in range(n)]
        for second in intervals[1:]:
            union = intervals[0] | second
            delta = len(union)-length
            require(delta > 0, "distinct phases give no extra measure")
            for third in intervals:
                require(len(union-third) >= delta, "phase gap failed")
                tests += 1
print(f"PASS {tests} finite-circle envelope comparisons")
print("Only finite checks. See the rigidity section of solution.md for the continuum proof.")


"""Exact certificate for the stationary pair in PC-91085.

Run python -B check.py. Only the Python standard library is used.
All decisions use integer arithmetic, with no tolerance tests.
"""
from collections import Counter
from math import comb, factorial


UNIT = 1_000_000
R0, S0, RADIUS = 583030, 568513, 250


def require(test, msg):
    if not test:
        raise ArithmeticError(msg)


def add(poly, i, j, value):
    poly[i, j] = poly.get((i, j), 0) + value


def build():
    # Q(u) = (1-u^6)(1+u^2)(1+u+...+u^4), u = r*s.
    q = [0]*13
    for i in range(5):
        for j in (0, 2):
            q[i+j] += 1
            q[i+j+6] -= 1
    A, B, C, M = {}, {}, {}, {}
    for i, h in enumerate(q):
        add(A, i, i, -h)
        add(B, i, i, -22*h)
        add(C, i, i, 23*h)
    # Z_l are the unnormalized Bernstein coefficients in the time variable.
    Z = [{} for _ in range(7)]
    for k in range(1, 7):
        v = q[:]
        for i in range(k, 13):
            v[i] += v[i-k]
        require(not any(v[13-k:]), "nonzero remainder in Q/(1-u^k)")
        for i in range(13-k):
            g = v[i]*(-1)**k*comb(6, k)
            # Unsummed term in Q*F(r,s), with monomials u^i*(u^k-r^k).
            for a, b, h in ((i+k, i+k, g), (i+k, i, -g)):
                add(A, a, b, h)
                add(A, b, a, h)
                add(B, a, b, 1000*h)
                add(B, b, a, -1000*h)
                add(C, a, b, -1000*h)
                add(C, b, a, 1000*h)
                for j in range(7):
                    add(M, a+j, b, h*(comb(6, j)-2**k*comb(6-k, j)))
                    add(Z[j], a+6-j, b, h*comb(6, j))
                    for u in range(max(j-k, 0), min(j, 6-k)+1):
                        add(Z[j], a+6-k-u, b, -h*comb(6-k, u)*comb(k, j-u))
    for k in set(M).union(*(z.keys() for z in Z)):
        require(M.get(k, 0) == sum(z.get(k, 0) for z in Z), "midpoint")
    return (A, B, C, M), Z


def bernstein(poly):
    # Convert power coefficients on [0,1]^2. Scale all entries by m! n!.
    m = max(i for i, j in poly)
    n = max(j for i, j in poly)
    v = [[0]*(n+1) for _ in range(m+1)]
    for (i, j), c in poly.items():
        if not c:
            continue
        for a in range(i, m+1):
            for b in range(j, n+1):
                v[a][b] += c*comb(m-i, a-i)*comb(n-j, b-j)
    for i in range(m+1):
        for j in range(n+1):
            v[i][j] *= factorial(i)*factorial(m-i)*factorial(j)*factorial(n-j)
    return v


def halve(a):
    # Midpoint de Casteljau. Both child vectors gain a factor 2^m.
    m = len(a)-1
    left, right = [], []
    for j in range(m+1):
        left.append(a[0] << (m-j))
        right.append(a[-1] << (m-j))
        a = [x+y for x, y in zip(a, a[1:])]
    return left, right[::-1]


def subdivide(v):
    lr = [halve(col) for col in zip(*v)]
    out = []
    for k in (0, 1):
        halves = [halve(row) for row in zip(*(a[k] for a in lr))]
        out.extend([[a[j] for a in halves] for j in (0, 1)])
    return out


def negative(v, i, j, n):
    if n == 1 or any(max(row) > 0 for row in v):
        return False
    # Internal corners give strictness, including on internal cell faces.
    for a in (0, 1):
        for b in (0, 1):
            if 0 < i+a < n and 0 < j+b < n and v[-a][-b] >= 0:
                return False
    return True


def inside(i, j, n):
    return all((c-RADIUS)*n <= a*UNIT and (a+1)*UNIT <= (c+RADIUS)*n
               for a, c in [(i, R0), (j, S0)])


def global_check(polys):
    counts = Counter()
    depth = 0

    def walk(patches, i=0, j=0, n=1):
        nonlocal depth
        depth = max(depth, n.bit_length()-1)
        if inside(i, j, n):
            counts["local"] += 1
            return
        for tag, v in zip(("A<0", "B<0", "C<0", "M<0"), patches):
            if negative(v, i, j, n):
                counts[tag] += 1
                return
        if negative([[-x for x in row] for row in patches[0]], i, j, n):
            counts["A>0"] += 1
            return
        require(n < 2**20, ("unresolved cell", i, j, n))
        counts["split"] += 1
        for k, child in enumerate(zip(*(subdivide(v) for v in patches))):
            walk(child, 2*i+k//2, 2*j+k%2, 2*n)

    walk([bernstein(p) for p in polys])
    require(sum(counts.values()) == 1+4*counts["split"], "tree size")
    print("PASS full open square, nodes", sum(counts.values()), "depth", depth)
    print("Cells", sorted(counts.items()))


def centered(poly, r=R0, s=S0):
    # Substitute (r+250x,s+250y)/10^6. Clear the common denominator 10^180.
    out = {}
    for (i, j), h in poly.items():
        require(i+j <= 30, "degree")
        scale = h*UNIT**(30-i-j)
        for l in range(i+1):
            t = scale*comb(i, l)*r**(i-l)*RADIUS**l
            for a in range(j+1):
                add(out, l, a, t*comb(j, a)*s**(j-a)*RADIUS**a)
    return out


def local_check(polys, Z):
    A, B, C = [centered(f) for f in polys[:3]]
    # d = (45+u)/2000. The residual vector is (A, B-C-u(B+C)).
    A = {(i, j, 0): v for (i, j), v in A.items()}
    require(B.keys() == C.keys(), "support")
    D = {(i, j, 0): B[i, j]-C[i, j] for i, j in B}
    D.update({(i, j, 1): -B[i, j]-C[i, j] for i, j in B})
    a, b = A[1, 0, 0], A[0, 1, 0]
    c, d = D[1, 0, 0], D[0, 1, 0]
    det = a*d-b*c
    require(det != 0, "singular central Jacobian")
    for i0, j0, p, q in ((1, 0, d, -b), (0, 1, -c, a)):
        g = {k: -p*A.get(k, 0)-q*D.get(k, 0) for k in A.keys() | D.keys()}
        g[i0, j0, 0] += det
        require(3*sum(map(abs, g.values())) < 2*abs(det), "image")
        require(100*sum((i+j)*abs(v) for (i, j, l), v in g.items()) < abs(det),
                "Jacobian norm")
    print("PASS local contraction, image < 2/3, row sums < 1/100")
    for r, s in [(R0, S0), (S0, R0)]:
        for z in Z[1:6]:
            v = centered(z, r, s)
            c = v.pop((0, 0))
            require(100*sum(map(abs, v.values())) < c, "wrong interval sign")
    print("PASS all 10 interior time Bernstein coefficients, variation < 1/100 of center")


if __name__ == "__main__":
    polys, Z = build()
    global_check(polys)
    local_check(polys, Z)
