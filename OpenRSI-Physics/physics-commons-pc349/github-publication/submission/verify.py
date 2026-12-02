"""Check local estimates of inclusive TPM work. Requires NumPy and SciPy."""

import numpy as np
from math import erfc
from scipy.integrate import quad
from scipy.linalg import expm


I = np.eye(2)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])


def gibbs(hamiltonian, beta):
    boltzmann = expm(-beta * hamiltonian)
    return boltzmann / np.trace(boltzmann)


def spectral_work(initial, final, evolution, beta):
    ei, vi = np.linalg.eigh(initial)
    ef, vf = np.linalg.eigh(final)
    weights = np.exp(-beta * ei)
    transfer = np.abs(vf.conj().T @ evolution @ vi) ** 2
    return ef[:, None] - ei[None, :], transfer * (weights / weights.sum())


def threshold_identity(rng):
    # Exact integration over threshold intervals and a correlated, non-Hermitian input.
    for dimension in (2, 3, 5):
        raw = rng.normal(size=(dimension, dimension)) + 1j * rng.normal(size=(dimension, dimension))
        basis, _ = np.linalg.qr(raw)
        values = np.linspace(-1, 1, dimension) ** 3
        operator = np.kron((basis * values) @ basis.conj().T, I)
        size = dimension * 2
        target = rng.normal(size=(size, size)) + 1j * rng.normal(size=(size, size))
        signed = np.zeros_like(target)
        for left, right in zip(values[:-1], values[1:]):
            indices = values >= (left + right) / 2
            plus = np.kron(basis[:, indices] @ basis[:, indices].conj().T, I)
            minus = np.eye(size) - plus
            signed += (right - left) / 2 * (plus @ target @ plus - minus @ target @ minus)
        np.testing.assert_allclose(signed, (operator @ target + target @ operator) / 2, atol=1e-13)


def cyclic_delay_test():
    h0 = 0.51 * Z
    bath = np.kron(I, 0.67 * Z) + 0.83 * np.kron(X, X) + 0.29 * np.kron(Z, Y)
    first, second = 0.63 * X, -0.49 * Y
    switch, end = 0.33, 0.91
    left = bath + np.kron(h0 + first, I)
    right = bath + np.kron(h0 + second, I)
    h_initial = bath + np.kron(h0, I)
    evolution = expm(-1j * right * (end - switch)) @ expm(-1j * left * switch)
    work, prob = spectral_work(h_initial, h_initial, evolution, 1.21)
    rho = gibbs(h_initial, 1.21)

    def field(t):
        if 0.0 < t < switch:
            return h0 + first
        if switch < t < end:
            return h0 + second
        return h0

    for delay in (0.0, 0.13, 0.62, 0.91, 2.9, 100.0):
        breaks = sorted({0.0, switch, end, delay, switch + delay, end + delay})
        propagated = rho.copy().reshape(-1, order="F")
        cost = 0.0
        for start, stop in zip(breaks, breaks[1:]):
            mid = (start + stop) / 2
            a, b = field(mid - delay), field(mid)
            mean = bath + np.kron((a + b) / 2, I)
            values, vectors = np.linalg.eigh(a - b)
            radius = (values[-1] - values[0]) / 2
            center = (values[0] + values[-1]) / 2
            unit = np.eye(4)
            gen = -1j * (np.kron(unit, mean) - np.kron(mean.T, unit))
            gen -= 1j * center * np.eye(16)
            if radius > 0:
                plus = np.kron(np.outer(vectors[:, -1], vectors[:, -1].conj()), I)
                minus = unit - plus
                signed = np.kron(plus.T, plus) - np.kron(minus.T, minus)
                gen -= 1j * radius * signed
            propagated = expm(gen * (stop - start)) @ propagated
            cost += radius * (stop - start)
        from_local = np.trace(propagated.reshape((4, 4), order="F"))
        from_work = np.sum(prob * np.exp(1j * delay * work))
        np.testing.assert_allclose(from_local, from_work, atol=2e-13)
        limit = 2 * (0.63 * switch + 0.49 * (end - switch))
        assert cost <= limit + 1e-13
        if delay >= end:
            np.testing.assert_allclose(cost, limit, atol=1e-13)
        print(f"cyclic delay {delay:g}, integrated rate {cost:.8f}, discrepancy {abs(from_local-from_work):.2e}")

    nodes, weights = np.polynomial.hermite.hermgauss(64)
    width, center = 0.68, 0.3
    delays = np.sqrt(2) * nodes / width
    characteristic = np.sum(prob[None, :, :] * np.exp(1j * delays[:, None, None] * work), axis=(1, 2))
    quadrature = np.dot(weights, (np.exp(-1j * delays * center) * characteristic).real) / np.sqrt(np.pi)
    direct = np.sum(prob * np.exp(-((work - center) / width) ** 2 / 2))
    np.testing.assert_allclose(quadrature, direct, atol=1e-13)
    print(f"cyclic Gaussian window, spectral weight {direct:.9f}, Fourier discrepancy {abs(quadrature-direct):.2e}")

    def delay_density(t):
        return width * np.exp(-(width * t) ** 2 / 2) / np.sqrt(2 * np.pi)

    def weighted_characteristic(t):
        return delay_density(t) * (prob * np.cos(t * (work - center))).sum()

    for maximum_delay in (0.0, 1.5, 4.5):
        cutoff = quad(weighted_characteristic, -maximum_delay, maximum_delay)[0]
        tail = erfc(maximum_delay * width / np.sqrt(2))
        assert abs(cutoff - direct) <= tail + 1e-13
        # A unit point mass at the exact window center attains the bound.
        central_atom = quad(delay_density, -maximum_delay, maximum_delay)[0]
        np.testing.assert_allclose(1 - central_atom, tail, atol=1e-13)
        print(f"maximum delay {maximum_delay:g}, absolute cutoff bias {abs(cutoff-direct):.9f}, bound {tail:.9f}")


def quench_experiment(rng, shots=80000):
    beta, delay = 1.21, 1.15
    hi = 0.51 * np.kron(Z, I) + 0.67 * np.kron(I, Z) + 0.83 * np.kron(X, X) + 0.29 * np.kron(Z, Y)
    hf = hi + 0.84 * np.kron(X, I) + 0.15 * np.eye(4)
    work, prob = spectral_work(hi, hf, np.eye(4), beta)
    target = np.sum(prob * np.exp(1j * delay * work))
    jarzynski = np.sum(prob * np.exp(-beta * work))
    z_ratio = np.trace(expm(-beta * hf)) / np.trace(expm(-beta * hi))
    np.testing.assert_allclose(jarzynski, z_ratio, atol=1e-13)

    energy, basis = np.linalg.eigh((hi + hf) / 2)
    rho = basis.conj().T @ gibbs(hi, beta) @ basis
    plus = basis.conj().T @ np.kron((I - X) / 2, I) @ basis
    minus = np.eye(4) - plus
    rate, center = 0.84, -0.15
    action = rate * delay
    number = rng.poisson(action, shots)
    weighted = np.zeros(shots, dtype=complex)
    for count in np.unique(number):
        rows = np.flatnonzero(number == count)
        times = np.sort(rng.uniform(0, delay, size=(len(rows), count)), axis=1)
        states = np.broadcast_to(rho, (len(rows), 4, 4)).copy()
        signs = np.ones(len(rows))
        previous = np.zeros(len(rows))
        for t in times.T:
            phase = np.exp(-1j * (t - previous)[:, None] * energy)
            states *= phase[:, :, None] * phase.conj()[:, None, :]
            p_plus = np.einsum("ij,bji->b", plus, states).real
            choice = rng.random(len(rows)) < p_plus
            projectors = np.where(choice[:, None, None], plus, minus)
            states = projectors @ states @ projectors
            states /= np.where(choice, p_plus, 1 - p_plus)[:, None, None]
            signs *= np.where(choice, 1, -1)
            previous = t
        weighted[rows] = np.exp(action - 1j * center * delay) * (-1j) ** int(count) * signs
    estimate = weighted.mean()
    se = np.array([weighted.real.std(ddof=1), weighted.imag.std(ddof=1)]) / np.sqrt(shots)
    errors = np.array([(estimate-target).real, (estimate-target).imag])
    print(f"quench shots {shots}, mean event count {number.mean():.7f}, theory {action:.7f}")
    print(f"TPM characteristic {target:.9f}, sampled {estimate:.9f}")
    print(f"standard errors real/imag {se}, standardized errors {errors / se}")
    print(f"exact Jarzynski average {jarzynski:.9f}, partition ratio {z_ratio.real:.9f}")
    print(f"complex variance theory {np.exp(2*action)-abs(target)**2:.9f}, observed {weighted.var():.9f}")
    assert np.max(np.abs(errors / se)) < 5


if __name__ == "__main__":
    rng = np.random.default_rng(3492026)
    threshold_identity(rng)
    print("Threshold identity on a non-Hermitian system-reservoir operator verified in dimensions 2, 3 and 5.")
    cyclic_delay_test()
    quench_experiment(rng)
