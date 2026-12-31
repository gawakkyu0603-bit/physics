# SPDX-License-Identifier: Apache-2.0
"""Finite exact checks for rigid.md. The uniform gap is proved analytically."""

from fractions import Fraction as F
from random import Random


def verify(condition):
    if not condition:
        raise ArithmeticError("exact check failed")


alpha, beta = F(1, 64), F(1, 262144)
verify(alpha - 4 * beta > 0)
verify(alpha + 2 * beta < F(1, 32))
verify(2 * alpha + 12 * beta < F(1, 16))
verify(2 * alpha + 68 * beta < F(1, 16))
verify(1 - F(1, 32) - 2 * F(1, 16) > 0)
print("bounds for p, F, gradient, Lipschitz constant and support: OK")


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def mul(s, x):
    return tuple(s * a for a in x)


def sub(x, y):
    return add(x, mul(-1, y))


def absolute(x):
    return tuple(map(abs, x))


def L(x):
    return tuple(F(1 + i // n, 4) * z for i, z in enumerate(x))


def shift(x, j, adjoint=False):
    if adjoint:
        return tuple(x[2 * i + j] if i < n // 2 else 0 for i in range(n))
    return tuple(x[i // 2] if i % 2 == j else 0 for i in range(n))


def M(x):
    a, b, c, d = [x[k * n:(k + 1) * n] for k in range(4)]
    return mul(F(1, 3), (add(b, add(c, d)) + add(a, add(shift(c, 0), shift(d, 1)))
                          + add(a, shift(b, 0, True)) + add(a, shift(b, 1, True))))


def project(i, x):
    result = x
    for j in range(4):
        if i != j:
            result = mul(F(1, i - j), sub(mul(4, L(result)), mul(j + 1, result)))
    return result


def unit(i, j, x):
    result = project(j, x)
    if j:
        result = project(0, mul(3, M(result)))
    if i:
        result = project(i, mul(3, M(result)))
    return result


# Use finite truncations only for the algebraic block extraction. They are not
# isometries at the boundary of the truncation.
n = 8
rng = Random(91621)
x = tuple(rng.randrange(-10, 11) for _ in range(4 * n))
for j in range(2):
    for k in range(4):
        extracted = unit(k, 1, mul(3, M(unit(2 + j, k, x))))
        expected = (0,) * (k * n) + shift(x[k * n:(k + 1) * n], j) + (0,) * ((3 - k) * n)
        verify(extracted == expected)
print("block extraction from truncated L and M: 8/8")


def sphere():
    a = tuple(rng.randrange(-2, 3) for _ in range(4 * n - 1))
    b = rng.randrange(3, 9)
    d = dot(a, a) + b * b
    return tuple(F(2 * b * z, d) for z in a) + (F(2 * b * b - d, d),)


def support(x):
    s = dot(x, absolute(x))
    lx, mx = L(x), M(x)
    l, j = dot(x, lx), dot(x, mx)
    f = alpha * s + beta * s * l + beta * s ** 3 * j
    p = alpha + beta * l + 3 * beta * s ** 2 * j
    d = add(mul(2 * p, absolute(x)),
            add(mul(2 * beta * s, lx), mul(2 * beta * s ** 3, mx)))
    m = add(d, mul(f - dot(d, x), x))
    return 1 + f, add(x, m)


for _ in range(75):
    x, y = sphere(), sphere()
    verify(dot(x, x) == dot(y, y) == 1)
    verify(dot(M(x), y) == dot(x, M(y)))
    hx, plus = support(x)
    hmx, minus = support(mul(-1, x))
    hy, _ = support(y)
    verify(hx + hmx == 2 and sub(plus, minus) == mul(2, x))
    verify(dot(x, plus) == hx)
    verify(hy - dot(y, plus) >= F(27, 32) * (1 - dot(y, x)))
print("rational sphere pairs, widths, gradients and support gaps: 75/75")

for a in range(-20, 21):
    for b in range(-20, 21):
        verify(2 * max(0, abs(a) - abs(b)) == abs(a + b) + abs(a - b) - 2 * abs(b))
        for s in (F(1), F(3, 7), F(1, 64)):
            verify(abs(a + s * b) + abs(a - s * b) - 2 * abs(a)
                   == 2 * s * max(0, abs(b) - abs(a) / s))
print("tent identity and second differences: 1681 and 5043 cases")
