"""Exact scalar inequalities in explicit.md. Standard library only."""
from fractions import Fraction as F


def p(exponent):
    return F(2) ** exponent


def require(condition):
    if not condition:
        raise ArithmeticError("scalar inequality failed")


alpha, beta = p(-6), p(-18)
rho = 1 - p(-4096)
eps, lam = p(-1800), p(-120)
require(4 * (1 - rho) <= eps**2)
require(1 / rho - 1 == F(1, 2**4096 - 1))
require(2 * (alpha - 4 * beta) >= F(1, 64))
require(2 * (alpha + 4 * beta) <= 1)
require(2 * alpha + 68 * beta < F(1, 16))
print("Chord deficit and p bounds passed")

require(F(33, 32) + 4 * beta <= 3)
require(8 * beta * 56 <= 1)
inv = F(64)
inv_d = inv**2
inv_lip = inv**2 + 2 * inv**3
require(3 * inv <= p(8))
require(3 * inv_d + inv <= p(14))
require(3 * inv_lip + 2 * inv_d + inv <= p(23))
rad_lip = 2 * p(8) + 4 * p(14) + F(3, 2) * (4 * p(23) + 12 * p(14))
require(rad_lip < p(28))
require(rad_lip / 2 < p(30) and 2 * 96 < p(30))
print("Homogeneous extension bounds passed")

N, delta, nu, s = p(600), p(-260), p(-750), p(-170)
require(N % 2 == 0 and 8 / N <= F(1, 2))
few = N * nu + (24 / delta + 15) * p(30) * (8 / N + N * eps)
require(few < lam)
require(5 * 64 / 2 < p(8))
require(6 * p(16) < p(20))
require(p(10) * N * eps / nu < 1)
many = p(-130) + p(11) * N * eps / (nu * s) + p(30) * (s + eps / s)
require(p(-130)**2 == delta and many < lam)
print("Both tent bounds passed, errors below 2^-120")

require(1 - 4 * lam > F(1, 2) and eps < lam)
require(4 * beta < 5)
require(10 / (2 * beta) <= p(21))
for x in [F(3, 8), F(5, 8)]:
    require(x - x**3 >= F(1, 4))  # concavity on the positive interval
require(4 + 2 * beta * p(21) < p(6))
require(p(6) / (2 * beta / 4) <= p(25))
require(32 * (1 + F(33, 32)) * p(25) <= p(32))
require(p(21) + p(32) <= p(33))
print("Two-operator bounds passed")

chi = p(33) * lam
require(3 * 4**3 <= p(8))
require(3 * (2 * p(8) + 1) < p(11))
require(20 * p(11) * chi < F(1, 4))
require(1 - F(1, 16) > F(1, 4) > F(1, 16))
print("Compression contradiction passed, eta = 1/(2^4096 - 1)")
