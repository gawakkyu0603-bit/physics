"""Floating-point diagnostics for PC-91102. Python 3 and NumPy."""
import math
import numpy as np


def cutoff(y):
    out = np.ones_like(y)
    out[y >= 2] = 0
    t = y[(1 < y) & (y < 2)] - 1
    out[(1 < y) & (y < 2)] = 1 / (1 + np.exp(np.clip(1/(1-t) - 1/t, -700, 700)))
    return out


def diagnostic(M, parity):
    N = round((M+2)**3/(2*math.pi**2))
    N += (parity - N) % 2
    R = M**0.4
    kappa = (2*math.pi**2*N/M**3 - 1)/3
    sigma = kappa*R
    h = 2*math.pi/M
    j = np.arange(M)
    w = (2*N/M)*np.sin(h*j/2)**2
    inds = j[:M//2]
    cum = np.cumsum(w[:M//2])
    target = inds*(inds+1)*(2*inds+1)/6 - cum
    profile = target*cutoff((inds+.5)/R)
    A = np.rint(cum+profile)
    count = np.diff(A, prepend=0).astype(np.int64)
    counts = np.r_[count, N-2*sum(map(int,count)), count[:0:-1]]
    a = np.r_[A-cum, -(A-cum)[::-1]]
    base = np.r_[profile, -profile[::-1]]
    assert counts.min() == 0 and sum(map(int,counts)) == N
    assert max(abs(w+a-np.roll(a,1)-counts)) < 1.e-3
    assert all(counts[j] == j*j for j in range(int(R)))
    assert all(counts[2:-1] >= 2)

    t = j[1:]/M
    f = lambda x: np.sinc(x)*np.exp(1j*math.pi*x)
    S = (f(t)-f(t-1))/(1j*math.pi)
    D = f(t)-1j*math.pi*t*S
    J = (np.sin(math.pi*j/M)/math.sin(math.pi/M))**2
    Jp = math.pi/M*np.sin(2*math.pi*j/M)/math.sin(math.pi/M)**2

    def invert(y):
        transform = np.fft.ifft(y)
        s = np.fft.fft(np.r_[0., S*transform[1:]]).real
        d = np.fft.fft(np.r_[0., D*transform[1:]]).real
        return s-s[0]-J*(s[1]-s[0]), d-.5*Jp*(s[1]-s[0])

    s0,d0 = invert(base)
    s,d = invert(a)
    jj = np.minimum(j,M-j)
    V = jj**2*np.minimum(1,(jj/R)**2)
    idx = (jj>=2)
    coeff = s0[idx]/(sigma*V[idx])
    noise = (s-s0)[idx]/(sigma*V[idx])
    margin = (s[idx]-d[idx]**2/counts[idx])/(sigma*V[idx])
    assert min(margin)>0
    print(f"{M:5d} {N:12d} {min(coeff):.6f} {max(coeff):.6f} "
          f"{max(abs(noise)):.6f} {min(margin):.6f}")

    if M not in (128, 256, 512, 1024):
        return
    # Represent each list by its two extreme offsets and, for odd
    # counts, one middle offset. This avoids enumerating N wires.
    pairs = counts//2
    single = counts%2
    def realize(first,second):
        u = first / np.maximum(counts,1)
        gap = second - u*first
        assert np.min(gap[idx]) > 0
        radius = np.sqrt(np.where(idx,gap/np.maximum(2*pairs,1),0))
        return u-radius,u,u+radius

    def step(first,second):
        lo,mid,hi = realize(first,second)
        source1 = f(t)*np.fft.ifft(a)[1:]
        source2 = f(t-1)*np.fft.ifft(a)[1:]
        for k in range(3,25):
            moment = pairs*(lo**k+hi**k) + single*mid**k
            term = np.fft.ifft(moment)[1:]/float(math.factorial(k))
            source1 -= term*(2j*math.pi*t)**(k-1)
            source2 -= term*(2j*math.pi*(t-1))**(k-1)
        Sv = (source1-source2)/(1j*math.pi)
        Dv = source1-1j*math.pi*t*Sv
        s1 = np.fft.fft(np.r_[0.,Sv]).real
        d1 = np.fft.fft(np.r_[0.,Dv]).real
        coeff = s1[1]-s1[0]-first[1]**2
        d2 = d1-.5*Jp*coeff
        s2 = s1-s1[0]-J*coeff
        return (d2-d2[-j])/2,(s2+s2[-j])/2

    for i in range(40):
        d,s = step(d,s)
    lo,mid,hi = realize(d,s)
    worst = 0.
    for k in range(1,M-1):
        val = np.sum(pairs*(np.exp(1j*h*k*(j+lo))+np.exp(1j*h*k*(j+hi)))
                     +single*np.exp(1j*h*k*(j+mid)))/N
        worst = max(worst,abs(val+.5*(k==1)))
    assert worst < 1.e-10
    print(f"      direct moment check, degree {M-2}, max error {worst:.3e}")


if not __debug__:
    raise RuntimeError("Enable assertions.")
print("NumPy",np.__version__)
print("    M            N     base min/max   rounding    margin")
for M in (128,256,512,1024,2048,4096,8192):
    diagnostic(M,M.bit_length()%2)
