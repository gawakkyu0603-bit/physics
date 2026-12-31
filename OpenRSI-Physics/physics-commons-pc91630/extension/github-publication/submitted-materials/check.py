"""An exact rational local certificate for the 27-cycle. Standard Python 3."""
from fractions import Fraction as F
from math import factorial, prod


def require(test):
    if not test:
        raise ArithmeticError("failed certificate check")


# q and REAL are the fixed-point units for the trigonometric evaluations.
q = 10**70
REAL = F(1, q)
indices = (0, 1, 3, 7, 8, 9, 10, 11, 12, 13)
signs = (-1, -1, 1, 1, 1, -1, 1, -1, -1, -1)
seed = (-4087245, -3807522, 9792976, 40436015, -66768599,
        -22423833, 46113326, -22456929, 16734087)


def atan(x):
    return sum(F((-1)**i, (2*i+1)*x**(2*i+1)) for i in range(60))


pi = 16*atan(5)-4*atan(239)
require(16*F(1, 5**121)+4*F(1, 239**121) < REAL)
require(5**121 * q < factorial(121))


def phase(k):
    require(abs(k) <= 5*q)
    u, v = q, 0
    c, s = u, v
    for i in range(1, 121):
        c, s = (-k*s)//(i*q), (k*c)//(i*q)
        u, v = u+c, v+s
    return u, v


def fill(x):
    return [-2*x[8]]+list(x)+[-x[j]-x[7-j] for j in range(4)]


rows = list(zip(*(fill([int(i == j) for j in range(9)]) for i in range(9))))
weights = [1]+[2]*13
require(sum(m*sum(map(abs, c))**2 for m, c in zip(weights, rows)) == 54)
C = [[weights[j]*phase(round(q*2*pi*((k*j+13) % 27-13)/27))[0]
      for j in range(14)] for k in range(14)]


def samples(x):
    z = [phase(t) for t in fill(x)]
    den = (27*q*q)**2
    def row(w):
        re = [h*u for h, (u, v) in zip(w, z)]
        im = [h*v for h, (u, v) in zip(w, z)]
        a, b = sum(re), sum(im)
        d = [F(2*sum(c[j]*(b*u-a*v) for c, u, v in zip(rows, re, im)), den)
             for j in range(9)]
        return F(a*a+b*b, den)-F(1, 27), d
    return [row(w) for w in C]


def certify_point(y):
    values = samples(y[:9])
    z = []
    jac = []
    for k, s in zip(indices, signs):
        g, d = values[k]
        z.append(s*g-F(y[-1], q))
        jac.append([s*u for u in d]+[F(-1)])
    mat = [row+[F(i == j) for j in range(10)] for i, row in enumerate(jac)]
    det = F(1)
    for j in range(10):
        a = mat[j][j]
        require(a != 0)
        det *= a
        mat[j] = [u/a for u in mat[j]]
        for i in range(10):
            if i != j:
                mat[i] = [u-mat[i][j]*v for u, v in zip(mat[i], mat[j])]
    B = [row[10:] for row in mat]
    for i in range(10):
        for j in range(10):
            require(sum(B[i][k]*jac[k][j] for k in range(10)) == int(i == j))
    return B, z, values, det


def main():
    initial = [round(q*2*pi*v/10**8) for v in seed]
    y = initial+[126165 * (q//10**8)]
    for _ in range(4):
        B, z, _, _ = certify_point(y)
        y = [t-round(q*sum(u*v for u, v in zip(row, z))) for t, row in zip(y, B)]
    B, z, values, det = certify_point(y)
    w = [-v for v in B[-1]]
    inactive = [j for j in range(14) if j not in indices]
    require(max(abs(a-t) for a, t in zip(initial, y)) < 29*q//10**9)
    require(1051*q < 1000*y[8] < 1052*q)
    require(max(abs(g) for g in z) < F(1, 10**60))
    require(max(abs(values[j][0]) for j in inactive) < F(11, 10000))
    require(max(sum(map(abs, row)) for row in B) < 100)
    require(sum(w) == 1 and min(w) > F(12, 10000))
    require(all(abs(v) < 14000*t for row in B[:9] for v, t in zip(row, w)))
    volume = F(54, factorial(9))/(abs(det)*prod(w)*(2*pi)**9)
    require(abs(F(y[-1], q)-F(126165136298700292217502166517052528518019350807,10**50)) < F(1,10**49))
    require(388513289838 < volume < 388513289839)
    print("Center integers with denominator 10^70")
    for t in y:
        print(t)
    print("Active indices", *indices)
    print("Signs", *signs)
    print("Weights at approximate Jacobian, floors at scale 10^10")
    print(*(int(10**10*t) for t in w))
    print("Floored center volume factor for 54 copies", int(volume))
    print("All rational tests passed.")


if __name__ == "__main__":
    main()
