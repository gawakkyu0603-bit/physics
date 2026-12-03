"""Test the deleted odd eigenspace derivative using differentiated Gibbs fibers."""
import numpy as np
from scipy.linalg import eigh
from verify import normalized_weights, spectrum, spin_table


def fiber_derivative(n, background, edge):
    spins = spin_table(n)
    weights = normalized_weights(spins, background, np.zeros(n))
    law = weights / weights.sum()
    u, v = edge
    aligned = spins[:, u] == spins[:, v]
    p0 = law[aligned].sum()
    law_prime = np.where(aligned, law / p0, -law / (1 - p0))
    count = len(spins)
    indices = np.arange(count)
    odd = np.eye(count)[:, :count // 2] - np.eye(count)[::-1, :count // 2]
    energy = np.zeros((count // 2, count // 2))
    energy_prime = np.zeros_like(energy)
    for i in range(n):
        reverse = indices ^ (1 << (n - 1 - i))
        left = indices[indices < reverse]
        right = reverse[left]
        z, w = law[left], law[right]
        h = z * w / (z + w)
        dh = (w ** 2 * law_prime[left] + z ** 2 * law_prime[right]) / (z + w) ** 2
        gradient = odd[left] - odd[right]
        energy += gradient.T @ (h[:, None] * gradient)
        energy_prime += gradient.T @ (dh[:, None] * gradient)
    mass = odd.T @ (law[:, None] * odd)
    mass_prime = odd.T @ (law_prime[:, None] * odd)
    values, vectors = eigh(energy, mass)
    base = values[0]
    active = vectors[:, np.isclose(values, base, atol=1e-12, rtol=1e-12)]
    compressed = active.T @ (energy_prime - base * mass_prime) @ active
    slopes = np.linalg.eigvalsh(compressed)
    return p0, base, slopes


def main():
    p0, gap, slopes = fiber_derivative(2, [], (0, 1))
    assert np.allclose(slopes, [-2, 2]) and np.isclose(p0, .5) and np.isclose(gap, 1)
    print("Dimer at deletion: compressed slopes =", slopes.round(9))
    k = np.arctanh(.5)
    path = [(0, 1, k), (1, 2, k)]
    p0, gap, slopes = fiber_derivative(3, path, (0, 2))
    slope_j = slopes[0] * 2 * p0 * (1 - p0)
    h = 1e-6
    finite_difference = (spectrum(3, path + [(0, 2, h)], [0] * 3)[1] - gap) / h
    assert np.isclose(p0, 5 / 8) and np.isclose(slopes[0], -.8)
    assert abs(finite_difference - slope_j) < 5e-7
    print(f"Triangle closure: p0={p0:.6f}, dgap/dp={slopes[0]:.6f}, dgap/dJ={slope_j:.6f}, finite difference={finite_difference:.7f}")
    p0, gap, slopes = fiber_derivative(3, [(0, 1, k)], (1, 2))
    assert abs(slopes[0]) < 1e-12
    j = .001
    delta = (spectrum(3, [(0, 1, k), (1, 2, j)], [0] * 3)[1] - gap) / j**2
    assert abs(delta + 9 / 16) < 1e-6
    print(f"Three-site path: zero first variation, quadratic estimate={delta:.8f}")
    _, _, slopes = fiber_derivative(4, [(0, 1, k)], (2, 3))
    gaps = [spectrum(4, [(0, 1, k), (2, 3, j)], [0] * 4)[1] for j in (.1, .6)]
    assert abs(slopes[0]) < 1e-12 and np.allclose(gaps, [.5, 1 - np.tanh(.6)])
    print("Disconnected dimers: zero first variation, gaps at J=.1,.6 =", np.round(gaps, 10))


if __name__ == "__main__":
    main()
