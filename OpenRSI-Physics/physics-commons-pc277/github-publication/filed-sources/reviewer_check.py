# SPDX-License-Identifier: Apache-2.0
"""Independent residue/SDP checks for PC-277, using only NumPy."""
import itertools
import numpy as np


def reference(d, phase):
    indices = np.arange(d)
    basis = np.exp(2j * np.pi * np.outer(indices, indices + phase) / d) / np.sqrt(d)
    return [np.outer(col, col.conj()) for col in basis.T]


def costs(d, fixed, which):
    """Start from residue weights of complete setting pairs; both parties in trace frame."""
    def residue(edge, left, right):
        return (left - right - int(edge == 1)) % d
    result = []
    for a in range(d):
        right = sum(residue(which, a, b) * fixed[(which + 1) % 4][b] for b in range(d))
        left = sum(residue((which - 1) % 4, b, a) * fixed[(which - 1) % 4][b] for b in range(d))
        result.append(left + right)
    return result


def operator_norm(matrix):
    return max(abs(np.linalg.eigvalsh(matrix)))


def subset_distance(original, changed):
    diff = [new - old for new, old in zip(changed, original)]
    return max(operator_norm(sum((diff[j] for j in subset), np.zeros_like(diff[0])))
               for size in range(len(diff) // 2 + 1)
               for subset in itertools.combinations(range(len(diff)), size))


def compare_score(pairs):
    d = len(pairs[0])
    return sum(np.trace(c @ a).real for site in [0, 2]
               for c, a in zip(costs(d, pairs, site), pairs[site])) / d


def check_dimension(d):
    std = [reference(d, x) for x in (0, -0.25, 0.5, 0.25)]
    radius = np.sqrt(d) / (128 * (d - 1) ** 2)
    epsilon = radius / 4
    rot = np.eye(d, dtype=complex)
    rot[:2, :2] = [[np.cos(epsilon), -np.sin(epsilon)], [np.sin(epsilon), np.cos(epsilon)]]
    rotated = [[rot @ p @ rot.conj().T for p in setting] for setting in std]
    score = compare_score(std)
    assert abs(compare_score(rotated) - score) < 1e-12
    for player in [(0, 2), (1, 3)]:
        opposite = [i for i in range(4) if i not in player]
        strategy = [list(setting) for setting in rotated]
        # Nonuniform outcome distribution on the fixed side yields different label costs.
        for site in player:
            q = np.arange(1, d + 1, dtype=float) ** (site + 1)
            q /= q.sum()
            strategy[site] = [(1 - epsilon) * p + epsilon * q[j] * np.eye(d)
                              for j, p in enumerate(rotated[site])]
            assert subset_distance(std[site], strategy[site]) < radius
        min_slack = np.inf
        for site in opposite:
            c = costs(d, strategy, site)
            y = sum(h @ p for h, p in zip(c, rotated[site]))
            assert np.max(abs(y - y.conj().T)) < 1e-12
            primal = sum(np.trace(h @ p).real for h, p in zip(c, rotated[site]))
            assert abs(primal - np.trace(y).real) < 2e-12
            for h, p in zip(c, rotated[site]):
                slack = h - y
                eig = np.linalg.eigvalsh(slack)
                assert abs(eig[0]) < 2e-12 and np.linalg.norm(slack @ p) < 2e-12
                min_slack = min(min_slack, eig[1])
        assert min_slack > d / 3
        assert compare_score(strategy) > score
        print(f"d={d} fixed={player} primal-dual gap < 2e-12, min second eigenvalue {min_slack:.8f}, score excess {compare_score(strategy)-score:.9e}")
    # Coincident Fourier frames are necessary for equality against a fixed opposite pair.
    mixed = [list(setting) for setting in std]
    for site in [0, 2]:
        mixed[site] = [(p + q) / 2 for p, q in zip(std[site], rotated[site])]
    excess = compare_score(mixed) - score
    assert excess > 0
    print(f"d={d} two-frame positive convex score excess {excess:.9e}")


def binary_analytic():
    # Unnormalized d=2 costs with L_0,L_1 in their orthogonal reference basis.
    # Add +/- epsilon X to both labels with opposite signs. The optimal binary effect
    # is the lower spectral projector of C'_0-C'_1.
    g = np.sqrt(2.0)
    eps = 1 / 8
    c0 = np.array([[0, eps], [eps, g]])
    c1 = np.array([[g, -eps], [-eps, 0]])
    vals, vec = np.linalg.eigh(c0 - c1)
    p = np.outer(vec[:, 0], vec[:, 0])
    actual = operator_norm(p - np.diag([1, 0]))
    expected = np.sqrt((1 - g / np.sqrt(g*g + 4*eps*eps)) / 2)
    assert vals[0] < 0 < vals[1] and abs(actual - expected) < 1e-14
    assert actual <= 4 * eps / np.sqrt(2)
    print(f"d=2 arbitrary signed cost perturbation epsilon=1/8: exact-angle distance {actual:.9f}")


if __name__ == "__main__":
    binary_analytic()
    for d in [2, 5, 9, 10]:
        check_dimension(d)
