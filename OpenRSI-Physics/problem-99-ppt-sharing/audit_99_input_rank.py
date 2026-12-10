"""Input trace of the September 2026 PPT pair is nonsingular. Standard library."""

from itertools import combinations, combinations_with_replacement

# Equation (7.1) in the cited September 27 OpenAI preprint, p. 27.
ms = [
    [[6,0,0,0],[0,6,0,0],[0,0,6,0],[0,0,0,6],[0,0,0,0],[0,0,0,0]],
    [[-12,0,0,0],[0,-6,0,0],[0,0,6,0],[0,0,0,12],[-6,0,6,6],[-6,-6,6,0]],
    [[0,6,-2,0],[6,6,0,2],[-2,0,10,0],[0,2,0,24],[0,0,0,6],[0,-6,6,-6]],
    [[0,0,-4,-3],[0,-2,-3,-4],[-4,-3,11,6],[-3,-4,6,25],[6,6,0,0],[0,-6,6,6]],
]
inputs = list(combinations_with_replacement(range(4), 2))


def matrix_row(k, l, u, v):
    # Antisymmetrize outputs and symmetrize inputs, using nonnormalized bases.
    def entry(i, j):
        return ms[i][k][u] * ms[j][l][v] - ms[i][k][v] * ms[j][l][u]
    return [entry(i, j) + (entry(j, i) if i != j else 0) for i, j in inputs]


prime = 101
pivots = {}
chosen = []
for k, l in combinations(range(6), 2):
    for u, v in combinations(range(4), 2):
        row = matrix_row(k, l, u, v)
        for j in range(len(row)):
            x = row[j] % prime
            if not x:
                continue
            if j not in pivots:
                pivots[j] = [(val * pow(x, -1, prime)) % prime for val in row]
                chosen.append((k, l, u, v))
                break
            row = [(a - x*b) % prime for a, b in zip(row, pivots[j])]
assert len(chosen) == 10
m = [matrix_row(*label) for label in chosen]
det = 1
for j in range(10):
    h = next(i for i in range(j, 10) if m[i][j] % prime)
    if h != j:
        m[j], m[h] = m[h], m[j]
        det = -det
    x = m[j][j] % prime
    det = det * x % prime
    for i in range(j+1, 10):
        y = m[i][j] * pow(x, -1, prime) % prime
        m[i] = [(a-y*b) % prime for a,b in zip(m[i],m[j])]
assert det
print("column labels", inputs)
print("row labels", chosen)
print("10 x 10 determinant mod 101 =", det)
