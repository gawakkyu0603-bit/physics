"""Rational checks of constants and finite Hessian identities in supplement.md.

Run grid.py separately for the harmonic inequality used in Section 5.
The cyclic matrices below test algebra, not numerically computed orbits.
"""

from fractions import Fraction as Q
from math import factorial, prod


def need(condition):
    if not condition:
        raise ArithmeticError("failed exact comparison")


def constants():
    beta = Q(9, 20)
    pi_upper = Q(22, 7)
    eta, delta = Q(1, 10**120), Q(1, 10**100)
    rho, K = Q(1, 10**16), 10**22
    # Normalization and Fourier estimates. Use 2^(1+beta) < 4.
    need(6000 + 1000 * (1 + 11 * eta) + 110 < 10**4)
    need(5 * (1 + 10**4 * eta) < 10)
    need(50 * 2**4 * 2000 < 2 * 10**6)
    h = 50 * 2**4 + 2 * 10**6
    y = 10**5 * 2 * 10**6
    need(h + y + 16 * h * y * eta < 10**15)
    need(10**15 * eta <= delta)
    need(pi_upper**9 < 2**20)
    need(max(4 * (1 + 1 / beta), 2 * (1 / (1 - beta) + 4 / beta)) < 50)
    # Complex disks for e, l and j and the lower curvature bound.
    z = Q("1.3")
    need((pi_upper / 3 + Q(1, 12)) * Q("1.001") + Q(1, 12) < z)
    need(1 - z**2 / 2 > Q(1, 8))
    need((z**2 / 6) / (1 - z**2 / 20) < Q(1, 2))
    need(300 * 2**6 * factorial(6) < 10**8)
    need(2 / (4 * pi_upper)**3 > Q(1, 2000))
    need((4 * pi_upper)**2 / 2 < 80)
    need(20**4 + 3 * 20**3 + 3 * (20**3 + 2 * 20**2) + 20**2 + 20 < 10**6)
    # Edge remainder and inversion.
    need(8 * (600 + 3 + 8) * 10**14 < 10**20)
    need(3 * 14**2 < 600)
    need(8 * 600 + 600 + 2 * 50**2 < 10**5)
    need(2 * 112 * 4 * 50 * 10**8 < 10**14)
    need(10**20 + 2 * 4 * (2 * 10**5 * 10**4 + 10**14) < K)
    need(10**20 + 8**2 * 4 * 10**3 * 10**4 < K)
    need(4000 * 4 * (10**9 * rho + K * delta / 3) < Q(1, 2))
    need(2 * K + 4 * 10**5 * (14 + 1) < 10**23)
    need(4000 * 10**23 * 50 * delta < rho / 2)
    need(8000 * max(10**23, 2 * K) < 10**28)
    need(4 * K * 10**28 * 50 < 10**53)
    need(4 * 16**2 * 100**2 * 50 * 10**18 < 10**30)
    need(7 * (10**53 + 7**2 * 10**30) < 10**55)
    need(10**55 * Q("1.001") * 13 / 4 < 10**56)
    need(10**56 * delta < Q("0.0001"))
    print("Sections 1-4: scalar comparisons passed")
    # Slack from the final grid.py bound, then the determinant comparison.
    bound = Q(229857775682793453312404420743037,
              231300000000000000000000000000000)
    gap = 1 - bound
    need(gap > Q(".006"))
    need(gap**2 > Q(5, 4) * Q(1, 200)**2)
    need(1 + Q("1.001") / beta + Q(".0001") < 4)
    need((10**9 * 10**28 * 50 + K) * delta < Q(1, 2000 * 40))
    need(Q(3, 4) < Q(9, 10)**2 and Q(10, 9)**2 < Q(5, 4))
    need(Q(3, 4) * 4 / (200 * Q("1.001")) > Q(1, 100))
    need(Q(5, 4) * 4 * 80 * 4 < 2000)
    print("Sections 5-6: gap from cited grid bound", gap)
    d = Q(".38")
    need(d - d**3 / 6 > Q(".2001"))
    need(1 - d**2 / 2 - Q(".4001") > Q(1, 2))
    need(Q(3, 4) * 4 / (2 * Q("1.001")) > 1)
    # Both 3^(-beta) and 3^(-(1-beta)) are strictly below 2/3.
    for power in (9, 11):
        need(1 < 3**power * Q(2, 3)**20)
    need(Q(2, 9) / (1 - Q(2, 9)) == Q(2, 7) < Q(2, 5))
    print("Section 7: slope and lacunary-series bounds passed")


def eliminate(matrix, rhs):
    """Determinant and solution by rational elimination for nonsingular inputs."""
    n = len(matrix)
    rows = [list(map(Q, row)) + [Q(v)] for row, v in zip(matrix, rhs)]
    det = Q(1)
    for i in range(n):
        j = next(j for j in range(i, n) if rows[j][i])
        if j != i:
            rows[i], rows[j] = rows[j], rows[i]
            det *= -1
        det *= rows[i][i]
        rows[i] = [x / rows[i][i] for x in rows[i]]
        for j in range(n):
            if i != j and rows[j][i]:
                rows[j] = [x - rows[j][i] * y for x, y in zip(rows[j], rows[i])]
    return det, [row[-1] for row in rows]


def check_hessian(q, sign):
    """Compute a return trace directly by 2-by-2 transfer matrices."""
    k = Q(7, 13)
    hess = [[Q(0)] * q for _ in range(q)]
    b = []
    for i in range(q):
        j = (i + 1) % q
        unit = k / (q * 1000)
        zz = sign * (1 + i % 5) * unit
        zs = (i % 3 - 1) * unit
        ss = k + (i % 7 - 3) * unit
        # Quadratic form in (v_i, -q(v_j-v_i)), averaged over the edges.
        hess[i][i] += zz / q + 2 * zs + q * ss
        hess[j][j] += q * ss
        hess[i][j] = hess[j][i] = -zs - q * ss
        b.append(-hess[i][j])
    a, c, d, e = Q(1), Q(0), Q(0), Q(1)
    for i in range(q):
        x, y = hess[i][i] / b[i], -b[i-1] / b[i]
        a, c, d, e = x * a + y * d, x * c + y * e, a, c
    need(a * e - c * d == 1)
    gap = a + e - 2
    det, _ = eliminate(hess, [0] * q)
    need(gap == det / prod(b))
    # Mean-free basis e_i-e_last has Gram determinant q.
    sub = [[hess[i][j] - hess[-1][j] - hess[i][-1] + hess[-1][-1]
            for j in range(q-1)] for i in range(q-1)]
    sums = [sum(row) for row in hess]
    mixed = [v - sums[-1] for v in sums[:-1]]
    sub_det, sol = eliminate(sub, mixed)
    reduced = sum(sums) - sum(x*y for x, y in zip(mixed, sol))
    restriction = sub_det / q
    need(det == reduced * restriction / q)
    need(sign * gap > 0)
    need(Q(3, 4) <= gap * k / reduced <= Q(5, 4))
    eps = Q(1, 10*q)
    ref = (q * k)**(q-1) * q**2
    need((1-eps)**(q-1) <= restriction / ref <= (1+eps)**(q-1))


if __name__ == "__main__":
    constants()
    for period in range(3, 24):
        for orientation in (-1, 1):
            check_hessian(period, orientation)
    print("Section 6: 42 exact cyclic Hessian checks, q = 3 through 23")
