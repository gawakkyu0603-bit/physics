# SPDX-License-Identifier: Apache-2.0
"""Exact scalar and geometric checks for smooth.md and smooth-examples.md."""
from fractions import Fraction as Q


def check(condition):
    if not condition:
        raise ArithmeticError("exact check failed")


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def scale(c, a):
    return tuple(c * x for x in a)


c = Q(1, 64)
check(1 - 8 * c - 16 * c > 0)
sample = 0
for k in range(3, 15):
    a = Q(1, k * k)
    gamma = a * a / 2 + a**3
    check(2 * gamma <= a / 2 and 4 * c + gamma / 2 <= Q(1, 8))
    check(2 * gamma / a**2 == 1 + 2 * a)
    # Test planar support inequalities at rational points on the circle.
    for j in range(-50, 51):
        t = Q(j, 15)
        u = (1 - t * t) / (1 + t * t)
        v = 2 * t / (1 + t * t)
        check(u * u + v * v == 1)
        for b in (Q(0), c):
            h = 1 + c * (3 * v - 4 * v**3) + b * (2 * u * v) ** 4
            check(h >= (1 - gamma) * abs(u) + 3 * c * v + a * abs(v))
            sample += 1
print("Planar support checks:", sample)

# Infinite-dimensional example. The norm of M on a first-block vector
# is exactly 1/sqrt(3) times its input norm, and the images are perpendicular
# to the first block. The only other radicals come from normalizing u.
beta = Q(1, 2**18)
c = Q(1, 64) + beta / 4
R = Q(27, 32)
check(2 * c < Q(1, 16) and Q(32, 29) ** 2 < 2)
sample = 0
for k in range(8, 70):
    a = Q(1, k * k)
    gamma = a**2 / 2 + a**2 / k
    check(2 * gamma / a**2 == 1 + Q(2, k))
    for i in (-1, 1):
        for j in (-1, 1):
            tau = j * a + 3 * c * a**2
            U = (Q(i), tau)
            absU = (i * tau, Q(1))
            d = dot(U, U)
            s = dot(U, absU) / d
            check(s == 2 * tau / d)
            # Center times sqrt(d), projected on n,v and its orthogonal
            # complement, computed from the gradient and radial correction.
            gradient = plus(scale(2 * c, absU), scale(beta * s / 2, U))
            radial = c * s - dot(U, gradient) / d
            center = plus(scale(1 - R + radial, U), gradient)
            remainder_sq = (2 * beta * s**3) ** 2 * d / 3
            z = (i * (1 - gamma), 2 * c + j * a)
            gap = dot(z, z) + (dot(center, center) + remainder_sq) / d - R**2
            rhs = 2 * dot(z, center)
            check(rhs > 0 and (gap <= 0 or d * gap**2 <= rhs**2))
            sample += 1
print("Hilbert-space inner ball tests:", sample)

# Four-map averaging using fully independent coordinate marginals.
sample = 0
for i in range(1, 17):
    a = Q(i, 50)
    gamma = a**2 / 2 + a**3
    rho = (Q(1, 2), (1 - gamma / 2) / 2, Q(11, 36))
    sigma = (Q(1, 2), gamma / 4, Q(5, 21))
    eta = (Q(0), Q(0), a / 4)
    D = rho[0] - rho[1] + sigma[1]
    t = 4 * eta[2]
    for swap in (False, True):
        # Repeat both possible swap orders.
        row, col = (0, 0, 0), (0, 0, 0)
        for r in (swap, not swap):
            for sign in (-1, 1):
                T = [((sigma if r else rho)[j], (rho if r else sigma)[j],
                      sign * eta[j]) for j in range(3)]
                row = plus(row, scale((-1 if r else 1) * Q(1, 2),
                                      plus(scale(2, T[1]), scale(-1, T[0]))))
                col = plus(col, scale(sign * Q(1, 2),
                                      plus(scale(2, T[2]), scale(-1, T[0]))))
        check(row == (1 - 2 * D, -(1 - 2 * D), 0))
        check(col == (0, 0, t))
        sample += 1
print("Four-map coefficient tests:", sample)

# Minimax slack with exp(L)=64.
M, kappa = Q(64), Q(1, 2**20)
check(2 * (M * kappa + 1 / M) + M**2 * kappa + 1 / M**2 < Q(1, 16))
check((Q(1, 8) + 3) / 4 <= Q(7, 8))
print("Minimax constants: OK")

# Crossing expansion, with off-axis evaluations deliberately asymmetric.
sample = 0
X = [(1, 1, 0), (1, -1, 0), (1, 0, 1), (1, 0, -1)]
for i in range(-4, 5):
    for j in range(-4, 5):
        k, l = Q(i, 5), Q(j, 5)
        A = [(1, -1, k), (1, 1, -k), (1, l, -1), (1, -l, 1)]
        # Triples store the evaluations at 1,e,f.
        u, w = Q(1, 7), Q(1, 5)
        y0 = (Q(1, 3), Q(1, 3), w)
        y1 = (Q(2, 3), Q(0), Q(1, 2) - w)
        y2 = (Q(1, 2), u, Q(1, 2))
        values = []
        for order in ((0, 1, 2, 3), (2, 3, 0, 1)):
            a0, a1, a2, a3 = [A[h] for h in order]
            x0, x1, x2, x3 = [X[h] for h in order]
            T = [plus(plus(scale(y2[h], x0), scale(y0[h] - y2[h], x2)),
                      scale(y1[h], x1)) for h in range(3)]
            W = dot(a1, T[0]) + dot(plus(a2, scale(-1, a1)), T[1])
            W += dot(plus(a3, scale(-1, a1)), T[2])
            check(W == (dot(a1, x2) - dot(a3, x0)) * (u - w))
            values.append(W)
            sample += 1
        check(sum(values) == 0)
print("Crossed-evaluation identities:", sample)
