"""Compare full configuration and odd-sector heat-bath gaps on finite graphs."""
from itertools import product

import numpy as np


def measure_and_matrix(vertices, edges):
    spins = np.array(list(product((-1, 1), repeat=vertices)), dtype=int)
    energy = sum(j * spins[:, u] * spins[:, v] for u, v, j in edges)
    weight = np.exp(energy - np.max(energy))
    pi = weight / weight.sum()
    size = len(pi)
    sym = np.zeros((size, size))
    indices = np.arange(size)
    for u in range(vertices):
        target = indices ^ (1 << (vertices - 1 - u))
        rate = pi[target] / (pi + pi[target])
        sym[indices, indices] += rate
        sym[indices, target] -= np.sqrt(pi * pi[target]) / (pi + pi[target])
    return pi, sym


def gaps(vertices, edges):
    pi, sym = measure_and_matrix(vertices, edges)
    half = len(pi) // 2
    odd = sym[:half, :half] - sym[:half, half:][:, ::-1]
    assert np.max(np.abs(sym - sym[::-1, ::-1])) < 1e-12
    assert np.max(np.abs(sym @ np.sqrt(pi))) < 1e-12
    return np.linalg.eigvalsh(sym)[1], np.linalg.eigvalsh(odd)[0]


def check_case(label, vertices, fixed, edge, bridge):
    strengths = np.linspace(0, 2.25, 19)
    positive = []
    for j in strengths:
        full, odd = gaps(vertices, fixed + [(*edge, j)])
        assert abs(full - odd) < 1e-11
        if bridge:
            _, reflected = gaps(vertices, fixed + [(*edge, -j)])
            assert abs(odd - reflected) < 1e-11
        positive.append(odd)
    for i in range(1, len(positive) - 1):
        for left in positive[:i]:
            for right in positive[i + 1:]:
                assert positive[i] > min(left, right) - 1e-11
    if bridge:
        assert max(np.diff(positive)) < 1e-11
    print(f"{label}: 19 couplings; gap at J=0 is {positive[0]:.9f}; "
          f"gap at J=2.25 is {positive[-1]:.9f}")


if __name__ == "__main__":
    check_case("branched tree", 5, [(0, 2, .9), (0, 3, .3), (1, 4, 1.1)], (0, 1), True)
    check_case("two cyclic components", 6,
               [(0, 1, .65), (1, 2, .35), (0, 2, 1.1),
                (3, 4, .45), (4, 5, .85), (3, 5, .95)], (2, 3), True)
    check_case("edge of a cycle", 4, [(1, 2, .6), (2, 3, .9), (3, 0, .7)], (0, 1), False)
    for j in (0, .4, 1.2, 2.25):
        full, _ = gaps(2, [(0, 1, j)])
        assert abs(full - (1 - np.tanh(j))) < 1e-12
    print("isolated dimer: four exact 1-tanh(J) values agree")
