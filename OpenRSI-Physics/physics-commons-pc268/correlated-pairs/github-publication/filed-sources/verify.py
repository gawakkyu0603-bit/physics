"""Verify the explicit correlated two-pair example using NumPy. Prints JSON."""
import json
import numpy as np


def transpose_b(matrix, pairs):
    axes = list(range(4 * pairs))
    for row in range(1, 2 * pairs, 2):
        column = row + 2 * pairs
        axes[row], axes[column] = axes[column], axes[row]
    return matrix.reshape((2,) * (4 * pairs)).transpose(axes).reshape(matrix.shape)


def log_derivative(test, state):
    eigenvalues, basis = np.linalg.eigh(test)
    left, right = eigenvalues[:, None], eigenvalues[None, :]
    distinct = np.abs(left - right) > 1e-11
    coefficient = 2 / (left + right)
    np.divide(np.log(left) - np.log(right), left - right,
              out=coefficient, where=distinct)
    return basis @ (coefficient * (basis.T @ state @ basis)) @ basis.T


def run():
    identity = np.eye(4)
    singlet = np.array([0, 1, -1, 0]) / np.sqrt(2)
    triplet = np.array([0, 1, 1, 0]) / np.sqrt(2)
    bell = np.array([1, 0, 0, 1]) / np.sqrt(2)
    p = np.outer(singlet, singlet)
    q = identity - p
    k = np.outer(singlet, triplet)
    h = k + k.T
    r = 3.0
    z = 4.0
    delta = 1 / 16
    e = delta ** 2
    sigma = p / 2 + q / 6
    reference = np.kron(sigma, sigma) + e * np.kron(h, h)
    separated = sum(np.kron(sigma + t * delta * h, sigma + t * delta * h)
                    for t in (-1, 1)) / 2
    assert np.linalg.norm(reference - separated) < 1e-13
    for local in (sigma - delta * h, sigma + delta * h):
        assert np.linalg.eigvalsh(local)[0] > 0
        assert np.linalg.eigvalsh(transpose_b(local, 1))[0] > -1e-13

    marginal = 3 * p / 4 + q / 12
    parallel = np.kron(k, k) + np.kron(k.T, k.T)
    opposite = np.kron(k, k.T) + np.kron(k.T, k)
    direction = parallel - opposite
    state = (np.kron(marginal, marginal) + e / z *
             ((r ** 2 - 1) * parallel / (2 * np.log(r)) + r * opposite))
    reduced = [np.trace(state.reshape((4,) * 4), axis1=i, axis2=i+2) for i in (0, 1)]
    negativities = [-float(np.linalg.eigvalsh(transpose_b(a, 1))[0]) for a in reduced]
    assert all(np.linalg.norm(a - marginal) < 1e-13 for a in reduced)
    assert np.allclose(negativities, [.25, .25], atol=1e-13, rtol=0)
    least = float(np.linalg.eigvalsh(state)[0])
    assert least > 0 and abs(np.trace(state) - 1) < 1e-13
    assert np.linalg.norm(state - np.kron(*reduced)) > 1e-4
    tilt = np.kron(q + r * p, q + r * p)
    residual = float(np.max(np.abs(log_derivative(tilt / z, state) - reference)))
    assert residual < 1e-13

    one_face = identity - np.outer(bell, bell)
    face = np.kron(one_face, one_face)
    compressed = float(np.linalg.norm(face @ transpose_b(direction, 2) @ face))
    assert compressed < 1e-13
    test_derivative = log_derivative(np.kron(tilt, tilt), np.kron(state, state))
    numerical = float(np.sum(test_derivative * np.kron(direction, direction).T))
    ell = np.log(r)
    a = np.sinh(ell) / ell
    analytic = float(4 * e ** 2 / z ** 2 *
                     (a ** 2 / 2 * (1 + 2 * ell / np.sinh(2 * ell)) - 1))
    points, weights = np.polynomial.legendre.leggauss(240)
    times = 8 * points
    density = np.pi / (2 * np.cosh(np.pi * times) ** 2)
    moment = (2 * e / z) * (a * np.cos(2 * ell * times) - 1)
    quadrature = float(8 * np.dot(weights, density * moment ** 2))
    assert analytic > 0 and max(abs(numerical-analytic), abs(quadrature-analytic)) < 1e-13
    return dict(marginal_negativities=negativities, minimum_state_eigenvalue=least,
                measured_optimizer_residual=residual, compressed_direction_norm=compressed,
                two_copy_dimension=state.shape[0]**2, analytic_slope=analytic,
                matrix_slope=numerical, quadrature_slope=quadrature)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
