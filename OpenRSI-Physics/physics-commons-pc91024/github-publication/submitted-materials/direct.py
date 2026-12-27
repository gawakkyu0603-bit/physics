"""Cross-check the modified polynomial on a determining integer grid.

Only the candidate polynomial comes from check.py. The derivatives below
use two Stirling transforms and integer determinants at independent X,Y.
"""
from math import factorial
from flint import fmpz_mat
from check import determinants


def stirling_rows(order):
    rows = [[0]*(order+1) for _ in range(order+1)]
    rows[0][0] = 1
    for i in range(1, order+1):
        for r in range(1, i+1):
            rows[i][r] = rows[i-1][r-1] + r*rows[i-1][r]
    return rows


def direct(S, x, y):
    # B_i = (Y-1)**(i+1) times f_i, differentiated in s = log X.
    z = y-1
    zp = [z**i for i in range(21)]
    xp = [(-x)**r for r in range(21)]
    raw = [0] + [sum(S[r][q]*factorial(q)*y*zp[r-q]
                     for q in range(1, r+1)) for r in range(1, 21)]
    B = [1] + [sum(S[i][r]*xp[r]*raw[r]*zp[i-r]
                   for r in range(1, i+1)) for i in range(1, 21)]
    matrix = [B[i:i+10] for i in range(9)]
    matrix.append([B[j+11] + 26*z*B[j+10] + 840*z*z*B[j+9]
                   for j in range(10)])
    return -int(fmpz_mat(matrix).det())


def main():
    S = stirling_rows(20)
    target = dict(determinants())["modified"]
    dx, dy = map(int, target.degrees())
    if dx+45 > 92 or dy+9 > 92:
        raise ArithmeticError("degree")
    # Horner evaluation of the candidate, first in Y, then in X.
    table = [[0]*(dy+1) for _ in range(dx+1)]
    for (i, j), c in target.to_dict().items():
        table[int(i)][int(j)] = int(c)
    for y in range(2, 95):
        partials = []
        for row in table:
            val = 0
            for c in reversed(row):
                val = val*y + c
            partials.append(val)
        for x in range(1, 94):
            val = 0
            for c in reversed(partials):
                val = val*x + c
            if direct(S, x, y) != x**45 * y**9 * val:
                raise ArithmeticError((x, y))
    print("Direct integer determinants agree at all 93 x 93 pairs.")


if __name__ == "__main__":
    main()
