"""Deterministic finite consistency checks for proof.md, using Python and NumPy.

These tests illustrate the limiting steps. The proof has no numerical premise.
Run with python -I -B check.py in a Python installation containing NumPy.
"""

from math import gcd, lcm, pi, sqrt

import numpy as np


def e(t):
    return np.exp(2j * pi * t)


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def small(error, description, threshold=5e-10):
    error = float(np.max(np.abs(error)))
    check(error < threshold, f"{description} error {error}")


def deviation(x):
    return float(np.mean((np.abs(x) - 1) ** 2))


def selective_chirps():
    # Section 2.1 with noncoprime k_i. A small product permits direct DFTs.
    ks = (6, 10)
    ps = (3, 5)
    P = (31, 37)
    H, m = lcm(*ks), P[0] * P[1]
    lam = [next(h for h in range(H)
                if h % ks[s] == ks[s] // ps[s] and h % ks[1-s] == 0)
           for s in range(2)]
    for i, k in enumerate(ks):
        check(gcd(*ks) > 1 and k % ps[i] == 0 and ks[1-i] % ps[i] != 0,
              "private primes")
        for s in range(2):
            check((lam[s] * ps[i] - int(s == i) * k) % (k * ps[i]) == 0,
                  "limiting multiplier")
    c = [(-h * p - 1) % H + 1 for h, p in zip(lam, P)]
    qs = [pow(4 * cs, -1, p) for cs, p in zip(c, P)]
    l = np.arange(m)
    residues = tuple(l % p for p in P)
    dual = tuple(l * pow(m // p, -1, p) % p for p in P)
    grid = np.indices(P)
    labels = (3 * grid[0] // P[0] + 5 * grid[1] // P[1]) % 2
    angle = .22 * labels + .45 * (grid[0] < 8) - .37 * (grid[1] < 25)
    coeff = np.array([[.6, -.8j], [.8j, .6]])
    root = e(-np.arange(m) / m)
    for i, k in enumerate(ks):
        bs = [(cs + h * p) // k for cs, h, p in zip(c, lam, P)]
        for s, p in enumerate(P):
            check((4 * k * qs[s] * bs[s]) % p == 1, "modular inverse")
        A = sqrt(2) * coeff[labels, i] * np.exp(1j * k * angle)
        chirp = e(sum((k * q * x**2 % p) / p
                      for q, x, p in zip(qs, residues, P)))
        # The cyclic DFT and the dechirped multidimensional FFT are independent.
        direct = np.array([root[b * l % m] @ (A[residues] * chirp)
                           for b in range(m)]) / sqrt(m)
        multiplier = e(sum((-b * t**2 % p) / p
                           for b, t, p in zip(bs, grid, P)))
        perm = tuple(2 * b * nu % p for b, nu, p in zip(bs, dual, P))
        predicted = np.fft.ifftn(np.fft.fftn(A) * multiplier)[perm]
        small(np.abs(direct) - np.abs(predicted), "CRT transform")
        small(np.mean(abs(direct)**2) - np.mean(abs(A)**2), "CRT power")
    print("CRT amplitudes match on 2 x", m, "indices, k =", ks)


def interval_chirps():
    # Section 2.2 with a cyclic shift of labels and arbitrary block phases.
    for weights in ([.09, 0, .48, .43], [0, 1, 0, 0]):
        J = len(weights)
        alpha = np.cumsum([0] + weights[:-1])
        errors = []
        for p in (257, 1009, 4001, 16411, 65537):
            x = np.arange(p, dtype=np.int64)
            dp = pow(4, -1, p)
            array = np.zeros(p, dtype=complex)
            for b, s in enumerate(np.array_split(x, J)):
                j = (b + 1) % J
                w = weights[j]
                r = s - s[0]
                array[s] = sqrt(J * w) * e(
                    .37 * j**2 + alpha[j] * r + w * r**2 / (2 * len(s)))
            # The two ways of computing the amplitude use both signs in (5).
            A = array * e((-dp * x**2 % p) / p)
            V = np.fft.ifft(np.fft.fft(A) * e((-x**2 % p) / p))
            DFT = np.fft.fft(array, norm="ortho")
            small(abs(V) - abs(DFT[(2 * dp * x) % p]), "cell convolution")
            small(np.mean(abs(V)**2) - np.mean(abs(array)**2), "cell power")
            errors.append(deviation(V))
        check(errors[-1] < .01, "finite sample deviation")
        print("Cell deviations", weights, " ".join(f"{v:.6f}" for v in errors))


def aperture(M, L):
    # Sections 3-5, N = 1. Exact finite identities hold without good primes.
    D, J = 3, 2
    q = M * L
    size = D * q
    a0 = np.array([.6, .8])
    a1 = np.array([.8 * np.exp(.5j), .6 * np.exp(-.2j)])
    small(a0 @ a0 - 1, "constant budget")
    small(a1.conj() @ a1 - 1, "outer budget")
    grid = np.arange(size) * (2 * pi / size)
    b = np.arange(-(L // 2), L // 2 + 1)
    coeff = np.zeros(size, complex)
    actual = np.zeros(size)
    sum_slopes, formula = 0., 0.
    for r in range(1, M // 2 + 1):
        m = 2 * r + 3
        shift = .271 * r
        indices = np.arange(m)
        labels = (indices + r) % J
        theta = .35 * indices**2 - .123 * indices
        for k, a in ((r, a0), (M-r, a1), (M+r, a1)):
            n = k * L + b
            z = np.fft.fft(sqrt(J) * a[labels] * np.exp(1j * k * theta),
                           norm="ortho")
            coeff[n] = z[n % m] * np.exp(-1j * n * shift) / sqrt(size)
            coeff[-n] = coeff[n].conj()
        for l, j in enumerate(labels):
            dx = grid - (shift + 2 * pi * l / m)
            v = L * dx + theta[l]
            H = np.exp(1j * np.outer(dx, b)).sum(axis=1).real / sqrt(L)
            row = (a0[j] + 2 * np.real(a1[j] * np.exp(1j * M * v))) / sqrt(D)
            actual += 2 * sqrt(J / (M * m)) * H * np.cos(r * v) * row
            angle = np.arccos(-a0[j] / (2 * abs(a1[j])))
            for z in [angle - np.angle(a1[j]), -angle - np.angle(a1[j])]:
                slope = -2 * np.imag(a1[j] * np.exp(1j * z)) / sqrt(D)
                u = (z + 2 * pi * np.arange(q)) / M - theta[l]
                h = np.exp(1j * np.outer(u / L, b)).mean(axis=1).real
                weighted = h * np.cos(r * (u + theta[l]))
                small(weighted @ weighted - M / 2, "cosine mass")
                sum_slopes += (4 * J * L / (M * m * q)
                               * (weighted @ weighted) * slope**2)
                formula += 2 * J / (M * m) * slope**2
    small(coeff - np.fft.fft(actual) / size, "translated coefficients")
    small(sum_slopes - formula, "sum of scaled slopes")
    F = np.exp(1j * np.angle(coeff)) / sqrt(size)
    small(np.linalg.norm(F - coeff)**2 -
          np.mean((abs(coeff) * sqrt(size) - 1)**2), "rounding error")
    target = size + 2 * D * M - 2
    padded = np.ones(target, complex) / sqrt(target)
    old = np.zeros(target, complex)
    ix = np.arange(-(size // 2), size // 2 + 1)
    old[ix] = F[ix]
    padded[ix] = sqrt(size / target) * F[ix]
    small(np.fft.ifft(padded).imag * target, "reality after rounding")
    small(np.linalg.norm(padded - old)**2 -
          ((1 - sqrt(size / target))**2 + 1 - size / target), "padding error")
    print(f"Aperture M={M} L={L}, scaled slope sum {sum_slopes:.9f}, "
          f"{target} padded channels")


if __name__ == "__main__":
    selective_chirps()
    interval_chirps()
    for M, L in [(5, 27), (7, 41)]:
        aperture(M, L)
    print("All finite checks passed")
