"""Numerical diagnostics for PC-91113. The proof requires no numerical input.

Use Python 3 with NumPy and SciPy. Evaluate the half-plane factor on a
truncated frequency grid, then compute the trace energy in two ways.
All pass criteria below are floating-point regression tolerances.
"""

from math import exp, log, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.signal import hilbert
from scipy.special import zeta


def q(t):
    """Even integrand in (5), with a series around zero."""
    x = t * t
    if x < 0.01:
        return x * (1.0 / 6 - x**2 * (7.0 / 360 - x**2 * 31.0 / 15120))
    return 1.0 / x - 2 * exp(-x) / (1 - exp(-2 * x))


def traces(T, n):
    dt = 2.0 * T / n
    t = (np.arange(n, dtype=float) - 0.5 * n + 0.5) * dt
    R = 0.5 * t**2 / np.tanh(0.5 * t**2)
    ell = np.log(R / (1 + 0.5 * t**2))
    # Lower-half-plane boundary factor in (6). The transform computed by
    # scipy.signal.hilbert uses the multiplier -i sign(frequency).
    C = (1 + 1j * t / sqrt(2)) * np.exp(0.5 * (ell - 1j * hilbert(ell).imag))
    k = 1 / sqrt(2)
    hhat = k + 1j * (C - 1) / t
    ghat = k - 0.5j * t / C
    zhat = (-1j * t / C.conjugate()) * ((R - 1) / t**4)
    # The real part of zhat starts with k/t^2 on the frequency tails.
    z0 = zhat.real.sum() * dt / (2 * pi) + k / (pi * T)
    dy = 2 * pi / (n * dt)
    y = (np.arange(n) - n // 2) * dy
    physical, spectral = [], []
    for transform in (hhat, ghat):
        # The midpoint offset contributes a phase, irrelevant in |f|^2.
        f = np.fft.fftshift(np.fft.ifft(np.fft.ifftshift(transform))) / dy
        physical.append((np.maximum(0, y) * abs(f) ** 2).sum() * dy)
        spectral.append(
            -(np.gradient(transform) * transform.conjugate()).imag.sum() / (2 * pi)
        )
    return z0, np.array(physical), np.array(spectral)


def main():
    alpha = -2 * (1 - 1 / sqrt(2)) * zeta(0.5) / sqrt(pi)
    integral = 2 / pi * quad(q, 0, np.inf, epsabs=1e-12, epsrel=1e-12)[0]
    print(f"alpha via zeta and (5) {alpha:.14f} {integral:.14f}")
    print(f"limit {alpha**2 / 64:.14f}")
    assert abs(alpha - integral) < 1e-11
    print("T   n        z(0)        Ih,Ig physical           Ih,Ig spectral       recovered limit")
    for T, n in [(128, 2**17), (512, 2**19), (1024, 2**20)]:
        z0, physical, spectral = traces(T, n)
        value = (2 * z0 - physical.sum()) / 16
        print(f"{T:4d} {n:7d} {z0:.9f}  {physical}  {spectral}  {value:.10f}")
    assert abs(z0 - alpha**2 / 2) < 1e-5
    assert abs(physical - spectral).max() < 1e-5
    assert abs(physical.sum() - 0.75 * alpha**2) < 1e-5
    assert abs(value - alpha**2 / 64) < 2e-6
    # Existing finite-system data in Zhang and Cui, section 12 and figure.py.
    # This comparison is sensitive to truncation and does not bound the error.
    print(f"historical slope from gamma .02 to .005 {(0.1056986 - 0.1005651) / log(4):.8f}")


if __name__ == "__main__":
    main()
