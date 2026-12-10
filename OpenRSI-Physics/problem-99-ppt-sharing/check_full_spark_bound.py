"""Exact independent example for the frame witness, including a two-qubit singlet."""
from fractions import Fraction as F
from itertools import product


def ldl_pivots(matrix):
    matrix = [row.copy() for row in matrix]
    pivots = []
    for k in range(len(matrix)):
        pivot = matrix[k][k]
        assert pivot > 0
        pivots.append(pivot)
        for i in range(k+1, len(matrix)):
            for j in range(k+1, len(matrix)):
                matrix[i][j] -= matrix[i][k]*matrix[k][j]/pivot
    return pivots


rays = [(F(1), F(0)), (F(0), F(1)), (F(3, 5), F(4, 5))]
bits = list(product(range(2), repeat=3))


def lifted(x, y, j):
    other = 3-j
    if x[other] != y[other]:
        return F(0)
    return sum(v[x[0]]*v[y[0]]*v[x[j]]*v[y[j]] for v in rays)


# Any two unit rays here form a frame with lower bound >= 1-4/5.
# The sum of all three projectors is identity plus one projector.
alpha, beta, gamma = F(1, 5), F(1, 5), F(2)
margin = alpha*beta**2/gamma
operator = [[lifted(x, y, 1)+lifted(x, y, 2) - (margin if x == y else 0)
             for y in bits] for x in bits]
assert margin == F(1, 250)
print("Exact LDL pivots for sum H_(ABj) minus I/250:", *ldl_pivots(operator))
print("Dual expectation in the singlet state:", -margin / 2)


def tiles_ranks(copies):
    # Unnormalized rays for the two-qutrit Tiles UPB, Bennett et al. (1999).
    e0, e1, e2 = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    x01, x12, all_ones = (1, -1, 0), (0, 1, -1), (1, 1, 1)
    tiles = [(e0, x01), (x01, e2), (e2, x12), (x12, e0), (all_ones, all_ones)]
    basis = list(product(range(3), repeat=copies+1))
    def entry(u, v):
        return sum(a[u[0]]*a[v[0]]*b[u[j]]*b[v[j]]
                   for j in range(1, copies+1)
                   if all(u[h] == v[h] for h in range(1, copies+1) if h != j)
                   for a, b in tiles)
    matrix = [[entry(u, v) for v in basis] for u in basis]
    p = 1009
    rank = 0
    for col in range(len(basis)):
        pivot = next((i for i in range(rank, len(basis)) if matrix[i][col] % p), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        inverse = pow(matrix[rank][col], -1, p)
        for i in range(rank+1, len(basis)):
            factor = matrix[i][col]*inverse % p
            if factor:
                for j in range(col, len(basis)):
                    matrix[i][j] = (matrix[i][j] - factor*matrix[rank][j]) % p
        rank += 1
    print(f"Tiles, {copies} copies: modular Gram rank {rank}/{len(basis)}")
    return rank


assert tiles_ranks(3) == 81
