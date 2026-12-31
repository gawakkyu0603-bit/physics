# SPDX-License-Identifier: Apache-2.0
"""Floating-point tests of quantum-window.md. Run python -I -B check-quantum.py."""

from itertools import product
import numpy as np


def check(condition):
    if not condition:
        raise ArithmeticError("quantum window check failed")


def adj(a):
    return a.conj().T


def positive(a, tol=1e-9):
    return np.linalg.eigvalsh(a).min() >= -tol


def proj(a):
    values, vectors = np.linalg.eigh(a)
    chosen = vectors[:, values >= -1e-12]
    return chosen @ adj(chosen)


def invsqrt(a):
    values, vectors = np.linalg.eigh(a)
    mask = values > 1e-10
    chosen = vectors[:, mask]
    return (chosen / np.sqrt(values[mask])) @ adj(chosen)


def main():
    # Each input is compatible with a mixed orthogonal output, by adding
    # a label register and a mixed ancillary register on Bob's target side.
    priors = [.2, .3, .5]
    states = [
        np.array([[1., 0.], [0., 0.]]),
        np.array([[.5, .4], [.4, .5]]),
        np.array([[.3, -.1j], [.1j, .7]]),
    ]
    rho = [np.kron(a, b) for a, b in product(states, repeat=2)]
    p = np.kron(priors, priors)
    omega = sum(w * a for a, w in zip(rho, p))
    mu, U = np.linalg.eigh(omega)
    check(mu[0] > 0 and abs(mu[1] - mu[2]) < 1e-12)
    check(mu[1] - mu[0] > 1e-6 and mu[3] - mu[2] > 1e-6)
    blocks = [U[:, 0:1], U[:, 1:3], U[:, 3:4]]
    d = len(blocks)
    pinched = []
    for a in rho:
        # Diagonalize separately in the three eigenspaces of omega.
        spectral = [np.linalg.eigh(adj(B) @ a @ B) for B in blocks]
        h = np.concatenate([s for s, _ in spectral])
        W = np.hstack([B @ V for B, (_, V) in zip(blocks, spectral)])
        b = (W * h) @ adj(W)
        check(positive(d * b - a))
        check(np.linalg.norm(omega @ b - b @ omega) < 1e-12)
        pinched.append(b)

        values, V = np.linalg.eigh(a)
        weights = abs(adj(V) @ W) ** 2 * values[:, None]
        left, right = np.broadcast_arrays(values[:, None], h[None, :])
        mask = weights > 1e-12
        check(abs(weights[mask].sum() - 1) < 1e-9)
        L = np.log2(left[mask] / right[mask])
        check(weights[mask] @ L <= np.log2(d) + 1e-9)
        check(weights[mask] @ (2. ** (-L)) <= 1 + 1e-9)
        check(weights[mask] @ abs(L) <= np.log2(d) + 2 / np.log(2) + 1e-9)

    tested = paths = 0
    maxcomm, minratio = 0., 1.
    gamma = .25
    eye = np.eye(4)
    for M in (2, 4, 8, 16, 32):
        P = [proj(w * b - 2**gamma / M * omega) for w, b in zip(p, pinched)]
        check(positive(M * 2**(-gamma) * eye - sum(P)))
        maxcomm = max(maxcomm, max(np.linalg.norm(c @ e - e @ c) for c in P for e in P))
        for x, px in enumerate(P):
            bad = eye - proj(p[x] * pinched[x] - 2**(-gamma) / M * omega)
            check(positive(d * 2**(-gamma) / M * omega - p[x] * bad @ rho[x] @ bad))
            accepted = np.trace(rho[x] @ px).real
            if accepted < 1e-10:
                continue
            others = P[:x] + P[x+1:]
            prob = 0.
            for flags in product(range(2), repeat=len(others)):
                # These independent Bernoulli events record collisions with x.
                S = px + sum(i * z for i, z in zip(flags, others))
                F = invsqrt(S)
                effect = F @ px @ F
                check(abs(np.trace((rho[x] - pinched[x]) @ effect)) < 1e-8)
                weight = (1/M)**sum(flags) * (1-1/M)**(len(flags) - sum(flags))
                prob += np.trace(effect @ rho[x]).real * weight
                paths += 1
            check(prob + 1e-9 >= accepted / (1 + 2**(-gamma)))
            minratio = min(minratio, prob / accepted)
            tested += 1
    check(tested == 25 and paths == 6400 and maxcomm > .7)
    print("spectral checks", len(rho))
    print("positive conditional tests", tested)
    print("collision patterns", paths)
    print("largest commutator norm", format(maxcomm, ".8f"))
    print("smallest success / acceptance", format(minratio, ".8f"))


if __name__ == "__main__":
    main()
