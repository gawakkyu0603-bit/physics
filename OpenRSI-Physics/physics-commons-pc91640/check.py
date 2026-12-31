"""Numerical checks for lower.md. Requires Python 3 and NumPy."""
import numpy as np

rng = np.random.default_rng(91640)
norm = np.linalg.norm


def mat(a, b):
    return rng.normal(size=(a, b)) + 1j * rng.normal(size=(a, b))


def unit(a):
    return a / norm(a)


def objective(a, p):
    return np.sum(np.linalg.svd(a, compute_uv=False)**p)


def jmap(a, p):
    u, s, vh = np.linalg.svd(a, full_matrices=False)
    return (u * s**(p - 1)) @ vh


def dilation(a):
    m, n = a.shape
    return np.block([[np.zeros((m, m)), a], [a.conj().T, np.zeros((n, n))]])


def capped_hessian(a, h, p, cap):
    lam, basis = np.linalg.eigh(dilation(a))
    data = basis.conj().T @ dilation(h) @ basis
    radius = (p * (p - 1) / cap)**(1 / (2 - p))

    def deriv(x):
        t = abs(x)
        if t <= radius:
            return cap * x
        return np.sign(x) * (cap * radius + p * (t**(p - 1) - radius**(p - 1)))

    def secant(x, y):
        if abs(x - y) < 1e-12:
            return cap if abs(x) <= radius else p * (p - 1) * abs(x)**(p - 2)
        return (deriv(x) - deriv(y)) / (x - y)

    coeff = np.array([[secant(x, y) for x in lam] for y in lam])
    return float(np.sum(coeff * abs(data)**2) / 4)


def regular(s, h, p):
    r = len(s)
    out = 0.
    for i, x in enumerate(s):
        out += x**(p - 2) * (norm(h[i, r:])**2 + norm(h[r:, i])**2)
        for j, y in enumerate(s):
            m = ((x**(p - 1) - y**(p - 1)) / (x - y)
                 if x != y else (p - 1) * x**(p - 2))
            a = (x**(p - 1) + y**(p - 1)) / (x + y)
            out += (m * abs(h[i, j] + h[j, i].conjugate())**2
                    + a * abs(h[i, j] - h[j, i].conjugate())**2) / 4
    return p * out / 2


def test_curvature():
    n = 0
    for p in (1.25, 1.5, 1.75, 1.95):
        for s, shape in (([1., .5, .5], (5, 6)), ([1., 1.], (7, 4)),
                         ([.5], (3, 1)), ([1., .5], (2, 4))):
            r = len(s)
            a = np.zeros(shape)
            a[:r, :r] = np.diag(s)
            h = mat(*shape)
            h[r:, r:] = 0
            h = unit(h)
            cap = 1.e8
            # For p=1.25 the cut interval has width O(cap^(-4/3)).
            reg = regular(s, h, p)
            small = capped_hessian(a, h, p, 10.)
            big = capped_hessian(a, h, p, cap)
            if not small <= big + 1e-9 <= reg + 1e-7 or abs(big - reg) > .01:
                raise ArithmeticError((small, big, reg))
            if min(shape) > r:
                k = mat(*shape)
                k[:r, :] = k[:, :r] = 0
                k = unit(k)
                np.testing.assert_allclose(capped_hessian(a, h+k, p, 10.) - small, 5.)
            n += 1
    return n


def test_contraction():
    n = 0
    for p in (1.05, 1.25, 1.5, 1.9, 1.99):
        for i in range(12):
            u, v = unit(mat(4, 3)), unit(mat(5, 6))
            if i % 2 == 0:
                u[3, :] = u[:, 2] = 0
                v[4, :] = v[:, 5] = 0
                u, v = unit(u), unit(v)
            w, h = 0, 0
            for _ in range(3):
                a, b = mat(*u.shape), mat(*v.shape)
                a -= np.vdot(u, a)*u
                b -= np.vdot(v, b)*v
                w += np.kron(a, b)
                h += a * np.vdot(jmap(v, p), b) / objective(v, p)
            w, h = .01 * unit(w), .01*h/norm(w)
            s, r = np.kron(u+h, v), w - np.kron(h, v)
            np.testing.assert_allclose(norm(s+r)**2, 1 + norm(w)**2, atol=1e-12)
            np.testing.assert_allclose(np.vdot(s, r), -norm(h)**2, atol=1e-12)
            np.testing.assert_allclose(np.vdot(np.kron(jmap(u+h, p), jmap(v, p)), r),
                                       0, atol=1e-12)
            np.testing.assert_allclose(objective(s, p),
                                       objective(u+h, p)*objective(v, p), atol=1e-12)
            n += 1
    return n


def test_examples():
    n = 0
    for p in (1.1, 1.5, 1.9):
        for d in (2, 3, 5):
            x, y = np.eye(d, 2*d), np.zeros((d, 2*d))
            y[:, d:] = np.eye(d)
            a, h = np.kron(unit(x), unit(x)), np.kron(unit(y), unit(y))
            for t in (1e-4, .01, .1):
                np.testing.assert_allclose(objective(unit(a+t*h), p), objective(a, p),
                                           rtol=1e-12)
                n += 1
    return n


if __name__ == "__main__":
    print("Rectangular capped Hessians:", test_curvature())
    print("Complex contraction identities:", test_contraction())
    print("Flat product examples:", test_examples())
