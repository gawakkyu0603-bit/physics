"""Numerical diagnostics for PC-91556, separate from the proof. Requires NumPy."""
from math import log, pi, floor
import numpy as np

if not __debug__:
    raise RuntimeError("Run without -O.")


def construction(R):
    H = log(R)
    m = floor(R/(30*H))
    n = R-3*(m-1)
    alpha = (H+12*log(H))/n
    assert m>=1 and n>=1 and 0<alpha<pi and m*alpha<2*pi

    def raw(k):
        w = (np.sinc(m*k/(2*pi))/np.sinc(k/(2*pi)))**6
        u = np.abs(np.cos(k/2))/np.cos(alpha/2)
        c = np.cos(n*np.arccos(np.minimum(u,1.)))
        c = np.where(u>1.,np.cosh(n*np.arccosh(np.maximum(u,1.))),c)
        return w*c*c

    # Independent oversampling check for the trigonometric coefficients.
    def coeff(N):
        z = np.fft.rfft(raw(2*pi*np.fft.fftfreq(N)))/N
        assert np.max(np.abs(z[R+1:])) < z[0].real*1e-10
        assert np.max(np.abs(z.imag)) < z[0].real*1e-10
        return 1/z[0].real,z[1:R+1].real/z[0].real

    eta,c = coeff(16*R)
    e2,c2 = coeff(23*R)
    assert abs(eta/e2-1)<1e-8 and np.max(np.abs(c-c2))<1e-8
    assert eta<1 and eta*raw(0)>1 and eta*raw(alpha)<1
    lo,hi = 0.,alpha
    for _ in range(62):
        s = (lo+hi)/2
        if eta*raw(s)>1:
            lo = s
        else:
            hi = s
    a = (lo+hi)/2
    modes = np.arange(1,R+1,dtype=float)
    D = 2*np.sum(c*np.sin(modes*a)/modes)
    assert abs(2*np.sum(c*np.cos(modes*a)))<1e-7
    assert 2*np.sum(c)>0 and 2*np.sum(c*(-1)**modes)<0
    assert -2*np.sum(modes*c*np.sin(modes*a))<0 and D>0
    # Coefficient of exp(i n k) in E, n>0. The constant is set to zero.
    return -c/(D*modes**2),m,n,alpha,a,D


def wave(R,e,N):
    t = R*R
    coeff = np.r_[0.,e]
    dispersion = np.fft.irfft(coeff,n=N,norm="forward")
    wave = np.fft.ifft(np.exp((-1j*t)*dispersion))
    p = np.abs(wave)**2
    assert abs(np.sum(p)-1)<1e-11
    assert np.max(np.abs(p[1:N//2]-p[:N//2:-1]))<1e-9
    cost = t*np.sum(p**2)
    L = t+R
    inside = np.r_[p[:L+1],p[-L:]]
    dev = np.sum((t*inside-.5)**2)/t
    # Exact finite identity including the outside mass and fourth powers.
    rest = p[L+1:-L]
    adj = 1-np.sum(rest)-(2*L+1)/(4*t)+t*np.sum(rest**2)
    assert abs(cost-(dev+adj))<1e-10
    return cost


def local_checks():
    rng = np.random.default_rng(91556)
    z,w = rng.normal(size=(2,5000))+1j*rng.normal(size=(2,5000))
    p,q = abs(z)**2,abs(w)**2
    X = (p+q-.5)**2+2*p*q
    assert np.min(X-(p-3*p*p))>=-1e-12
    mixed = 4*(p+q-.5)*np.real(z*w.conj())+2*np.real((z*w.conj())**2)
    assert np.max(abs((abs(z+w)**2-.5)**2-X-mixed))<1e-9


if __name__=="__main__":
    local_checks()
    print("NumPy",np.__version__)
    print("R m n alpha a D I")
    for R in (192,256,384,512):
        e,m,n,alpha,a,D = construction(R)
        c1 = wave(R,e,8*R*R)
        c2 = wave(R,e,10*R*R)
        assert abs(c1-c2)<1e-8
        print(R,m,n,*(f"{u:.8f}" for u in (alpha,a,D,c2)))
    print("Finite diagnostics passed. No interval certification claimed.")
