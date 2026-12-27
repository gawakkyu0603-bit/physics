"""A Fourier diagnostic for Section 3. NumPy only. This is not a proof."""
import numpy as np


def test(n):
    x = 2*np.pi*np.arange(n)/n
    k = np.fft.fftfreq(n, 1/n).round().astype(int)
    eig = k[None, :]**2+k[:, None]**2
    green = np.zeros((n, n))
    high = eig >= 5
    green[high] = 1/(eig[high]-1)
    u = np.sqrt(2)*np.sin(x)
    cube = np.cbrt(u[None, :]**2+u[:, None]**2)
    r = np.fft.fft2(cube).real/n**2
    # Twice the product with the high-space resolvent applied to R^(1/3) U_i.
    density = np.zeros_like(cube)
    for col in [u[None, :],u[:, None]]:
        density += 2*col*np.fft.ifft2(green*np.fft.fft2(col*cube)).real
    observed = np.fft.fft2(density).real/n**2
    def value(a,b):
        return r[2*b,2*a]
    errors = []
    lower = []
    for a in range(13):
        for b in range(a+1):
            M = a*a+b*b
            if M < 2:
                continue
            terms = sum((value(a,b)-value(a+d,b))/(M+d*a)
                        +(value(a,b)-value(a,b+d))/(M+d*b)
                        for d in (-1,1))
            errors.append(abs(4*observed[2*b,2*a]-terms))
            lower.append(terms*M**(10/3))
    print(n, len(errors), "max error",max(errors),"minimum scaled response",min(lower))
    assert max(errors)<1e-12 and min(lower)>0


for n in [256,512,1024]:
    test(n)
