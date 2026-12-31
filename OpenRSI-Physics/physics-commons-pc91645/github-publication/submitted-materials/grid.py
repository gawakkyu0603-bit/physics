"""Integer and rational certificate for beta=9/20 in lower.md."""
from fractions import Fraction as Q


def need(condition):
    if not condition:
        raise ArithmeticError("certificate failure")


L = 10**13
N = 257
GRID = 10000


def ceil_power(n, p):
    """The smallest integer not below L*n^(-p/20)."""
    left, right = 0, L
    factor, goal = n**p, L**20
    while right-left > 1:
        mid = (left+right)//2
        if mid**20 * factor < goal:
            left = mid
        else:
            right = mid
    need((right-1)**20*factor < goal <= right**20*factor)
    return right


def sine_cosine(x):
    # Alternating sums through degrees 17 and 16.
    term, c, s = Q(1), Q(1), Q(0)
    for k in range(1, 18):
        term *= x/k
        if k % 2:
            s += (-1)**(k//2) * term
        else:
            c += (-1)**(k//2) * term
    need(term*L < 1)
    return int(s*L), int(c*L)


weights = {k: ceil_power(k, 29) for k in range(2, N)}
first = sum(Q(weights[k], L*k) for k in weights) + Q(20*weights[N-1], 29*L)
need(first < Q(".365"))
need(Q("1.001")*first+Q(".0001") < Q(".38")-Q(".38")**3/6)
slope = sum((k+2)*weights[k] for k in range(3, N))
tail = Q(10*ceil_power(N-1, 9), 9*L)


def finite(i):
    s, c = sine_cosine(Q(i, GRID))
    C, D = (c*c-s*s)//L, (2*s*c)//L
    a_den = c*(L*L+2*s*s)
    b_den = 2*c**3
    # sin(2a), cos(2a) for a=pi/2+d.
    S, T = -D, -C
    total = 0
    for k in range(3, N):
        S, T = (-s*S+c*T)//L, (-c*S-s*T)//L
        a = L*L*abs(k*C*S-2*D*T)//(k*a_den)
        b = L*L*abs(2*C*S-k*D*T)//(k*b_den)
        total += weights[k]*(max(a, b)+10001)
    return total


if __name__ == "__main__":
    best = Q(0)
    where = -1
    for i in range(3801):
        # Distance to nearest grid point at most 1/(2*GRID).
        dmax = Q(2*i+1, 2*GRID)
        paired = max(Q("1.5"), Q("1.415")+Q(".71")*dmax)+Q(4, N)
        value = Q(finite(i), L**2) + Q(slope, 2*GRID*L) + paired*tail
        if value > best:
            best, where = value, i
    print("grid nodes", 3801, "largest certified upper bound at", where, "/", GRID)
    print("series upper bound", best)
    print("including scale and perturbation", Q("1.001")*best+Q(".0004"))
    need(Q("1.001")*best+Q(".0004") < 1)
