"""Numerical diagnostics for PC-91124. Requires NumPy.

This is a discrete real-rotation analogue of the construction. It tests
normalizations and signs. No grid test here certifies a continuous inequality.
"""

import numpy as np


def check_jumps():
    S = np.array([[0, -1], [1, 0]])
    for amplitude in (0.17, 2**-0.5, 0.84):
        a = np.sqrt(1 - amplitude**2) * np.exp(0.37j)
        b = amplitude * np.exp(0.58j)
        for z in (0, 1):
            q = np.exp(1.3j * z) * b / a
            d = 1 + abs(q)**2
            J = np.array([[d, q.conjugate()], [q, 1]])
            np.testing.assert_allclose(S @ J.conj() @ (-S) @ J, np.eye(2), atol=2e-14)
            if z == 0:
                minus = [[a.conjugate(), 0], [-b, 1/a.conjugate()]]
                plus = [[1/a, b.conjugate()], [0, a]]
            else:
                minus = [[1, -q.conjugate()], [0, 1]]
                plus = [[1, 0], [q, 1]]
            np.testing.assert_allclose(minus @ J, plus, atol=2e-14)
            for flip in (False, True):
                h = np.log(d) if flip else 0.0
                dm, dp = np.exp(-h/2 + .23j), np.exp(h/2 + .23j)
                V = np.diag([dm, 1/dm]) @ J @ np.diag([1/dp, dp])
                p = q/(dm*dp)
                left = np.array([[1, p.conjugate()], [0, 1]])
                right = left.conj().T
                np.testing.assert_allclose(V, right @ left if flip else left @ right,
                                           atol=2e-14)


def step(x):
    """Smooth transition from zero to one on [0,1]."""
    left = np.exp(-1 / np.maximum(x, 1e-12))
    right = np.exp(-1 / np.maximum(1 - x, 1e-12))
    return left / (left + right)


def trial(L):
    # One unit per lattice step. The frequency domain is a circle.
    size = 16 * L
    k = 2*np.pi*np.fft.fftfreq(size)
    t = -np.fft.fftfreq(size)*size/L
    M, R = 128, 1
    x = (k - 1)*L/M
    y = (2 - k)*L/M
    h = step(1+x)*step(1+y)*(1 + R/L + (1/(1+x*x) + 1/(1+y*y))/40)
    chirp = h*np.exp(-1j*L*(k/2 + (k-1.5)**2/8))
    keep = step((t-.0625)/.1875)*step((.9375-t)/.1875)
    # Reflection in k followed by conjugation keeps twice the real part
    # of each Fourier coefficient. B has powers e^{-ijk} for 0 <= j <= L.
    coeff = np.sqrt(2)*keep*np.fft.fft(chirp).real
    B = np.fft.ifft(coeff)
    assert np.max(abs(B)) < .9
    log_power = np.log1p(-abs(B)**2)
    positive = np.zeros(size)
    positive[1:size//2] = 1
    positive[[0, size//2]] = .5
    A = np.exp(np.fft.ifft(positive*np.fft.fft(log_power)))
    np.testing.assert_allclose(abs(A)**2 + abs(B)**2, 1, atol=4e-14, rtol=0)
    ac = np.fft.fft(A)/size
    assert np.max(abs(ac.imag)) < 1e-13 and np.max(abs(ac[L+1:])) < 1e-12
    a = ac[:L+1].real
    b = coeff[-np.arange(L+1)]/size
    target = b.copy()
    # Strip the last rotation from each successive pair of polynomials.
    angles = np.zeros(L+1)
    for j in range(L, -1, -1):
        angles[j] = np.arctan2(b[-1], a[0])
        c, s = np.cos(angles[j]), np.sin(angles[j])
        a, b = (c*a+s*b[::-1])[:-1], (c*b-s*a[::-1])[:-1]
    # Independent forward transfer in the interaction representation.
    ks = np.linspace(1, 2, 1001)
    dest = np.polynomial.polynomial.polyval(np.exp(-1j*ks), target)
    A, B = 1, 0
    for j, theta in enumerate(angles):
        c, s = np.cos(theta), np.sin(theta)
        w = np.exp(-1j*j*ks)
        A, B = c*A-s*w.conj()*B, s*w*A+c*B
    err = np.max(abs(B-dest))
    assert err < 1e-9
    density = -2*np.log(np.cos(angles)).sum()
    assert abs(density+log_power.mean()) < 1e-10
    return min(abs(B)**2), np.sqrt(L)*max(abs(angles)), L*(density-np.log(2)/np.pi), err


if __name__ == "__main__":
    check_jumps()
    print("Both endpoint jumps, symmetry and the two triangular orders agree.")
    print("L      sampled floor   scaled angles   scaled log excess   forward error")
    for L in (1024, 2048, 4096, 8192):
        low, peak, excess, err = trial(L)
        print(f"{L:4}   {low:10.7f}      {peak:10.6f}      {excess:12.5f}       {err:.2e}")
