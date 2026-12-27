"""Small STO-3G certificates for PC-91120. Python 3.10+, python-flint.

The exponents and primitive coefficients below use Basis Set Exchange
version 1 and, in a separate run, the rounded table used by PySCF.
No molecular SCF code or floating-point eigensolver is used.
"""

from itertools import product
from flint import arb as A, arb_mat as Mat, ctx

ctx.prec = 220
ctx.threads = 1

tables = (
    ("BSE", "3.425250914 .6239137298 .1688554040",
     "6.362421394 1.158922999 .3136497915", ".1543289673 .5353281423 .4446345422"),
    ("PySCF", "3.42525091 .62391373 .16885540",
     "6.36242139 1.15892300 .31364979", ".15432897 .53532814 .44463454"),
)


def require(ok):
    if not ok:
        raise ArithmeticError("interval check failed")


def norm2(x, y):
    return sum((a-b)*(a-b) for a, b in zip(x, y))


def boys(t):
    if abs(t) < A("1e-80"):
        return A("1 +/- 1e-79")
    return (-t).hypgeom_1f1(A(1)/2, A(3)/2)


def matrix(n, fun):
    return Mat([[fun(i, j) for j in range(n)] for i in range(n)])


def integrals(table, Z, coords):
    exph, exphe, coeff = [[A(t) for t in col.split()] for col in table[1:]]
    shells = [list(zip(exph if z == 1 else exphe, coeff)) for z in Z]
    n = len(Z)
    T = [[A(x) for x in v] for v in coords]
    smat = Mat(n, n)
    hmat = Mat(n, n)
    weights = {}
    for i, j in product(range(n), repeat=2):
        pairs = weights[i, j] = []
        u = norm2(T[i], T[j])
        for (a, c), (b, d) in product(shells[i], shells[j]):
            p = a+b
            mu = a*b/p
            C = [(a*x+b*y)/p for x, y in zip(T[i], T[j])]
            k = 2*(a*b).sqrt()/p
            W = c*d*k*k.sqrt()*(-mu*u).exp()
            smat[i, j] += W
            hmat[i, j] += W*(mu*(3-2*mu*u) - 2*(p/A.pi()).sqrt()*sum(
                z*boys(p*norm2(C, x)) for z, x in zip(Z, T)))
            pairs.append((p, C, W))
    V = {}
    for i, j, k, l in product(range(n), repeat=4):
        key = tuple(sorted((tuple(sorted((i, j))), tuple(sorted((k, l))))))
        if key not in V:
            total = A(0)
            for (p, x, w), (q, y, v) in product(weights[i, j], weights[k, l]):
                mu = p*q/(p+q)
                total += w*v*2*(mu/A.pi()).sqrt()*boys(mu*norm2(x, y))
            V[key] = total
        V[i, j, k, l] = V[key]
    inv = smat.inv()
    def full(i, j):
        return hmat[i, j] + sum(inv[k, l]*(2*V[i,j,k,l]-V[i,l,k,j])
                                for k, l in product(range(n), repeat=2))
    return smat, hmat, V, matrix(n, full)


def dimers(table):
    # Exact symmetry orbitals g,u of an isolated dimer.
    expected = {
        (1, ".5"): ("-1.580", ".108", ".511", "2.234", ".757", ".791", ".747", ".160"),
        (2, ".5"): ("-4.710", "-2.049", "-1.923", ".778", "1.013", "1.054", ".998", ".222"),
        (2, "4"): ("-2.441", "-2.423", "-.892", "-.860", ".646", ".660", ".653", ".403"),
    }
    for (z, distance), targets in expected.items():
        S, h, V, F = integrals(table, [z, z], [(0, 0, 0), (0, 0, distance)])
        u, v = S[0,0]+S[0,1], S[0,0]-S[0,1]
        require(A(".05") < v < u < 2)
        require(abs(S[0,0]-1) < A("1e-7"))
        require(A(".05") < v/S[0,0] < u/S[0,0] < 2)
        C = Mat([[1/(2*u).sqrt(), 1/(2*v).sqrt()], [1/(2*u).sqrt(), -1/(2*v).sqrt()]])
        h, F = (C.transpose()*m*C for m in (h, F))
        def eri(a, b, c, d):
            return sum(C[i,a]*C[j,b]*C[k,c]*C[l,d]*V[i,j,k,l]
                       for i, j, k, l in product(range(2), repeat=4))
        values = [h[0,0], h[1,1], F[0,0], F[1,1], eri(0,0,0,0),
                  eri(1,1,1,1), eri(0,0,1,1), eri(0,1,0,1)]
        for value, target in zip(values, targets):
            require(abs(value-A(target)) < A(".001"))
        print("Z", z, "distance", distance, "all eight bounds passed")


def cyclic(table):
    # Nonorthogonal spatial vectors X, X-even, H1, H2.
    S, _, V, F = integrals(table, [2, 2, 1, 1], [
        ("-.25", 0, 0), (".25", 0, 0), (0, 0, 1), (0, 0, "1.5")])
    X = [[1,-1,0,0], [1,1,0,0], [0,0,1,0], [0,0,0,1]]
    def tensor(i, j):
        return [X[i][a]*X[j][b] for a, b in product(range(4), repeat=2)]
    rows = [tensor(i,i) for i in range(4)]
    for i, j in ((1,2), (1,3), (2,3)):
        rows.append([a+b for a,b in zip(tensor(i,j), tensor(j,i))])
    R = Mat(rows)
    def gram(a, b):
        i, j = divmod(a, 4)
        k, l = divmod(b, 4)
        return S[i,k]*S[j,l]
    def operator(a, b):
        i, j = divmod(a, 4)
        k, l = divmod(b, 4)
        return V[i,k,j,l]-F[i,k]*S[j,l]-S[i,k]*F[j,l]
    G = R*matrix(16, gram)*R.transpose()
    K = R*matrix(16, operator)*R.transpose()
    H = G.inv()*K
    power = Mat([[1]]+[[0]]*6)
    cols = []
    for _ in range(7):
        cols.append(power.entries())
        power = H*power
    det = Mat(cols).det()
    print("cyclic determinant at R=1:", det.str(14))
    require(A("-.000115") < det < A("-.000114"))


if __name__ == "__main__":
    for table in tables:
        print(table[0])
        dimers(table)
        cyclic(table)
