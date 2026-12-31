# Independent audit of the upper construction for PC-91556

I checked [the revised question](https://github.com/OpenRSI-Foundation/physics-commons/issues/13960), [Zhang and Cui's fixed proof](https://github.com/DelicateNorman/wave-packet-spreading-at-fixed-time/blob/7fc310bcefe423cb7a33bed59d685df0cd658329/proof.md), and the following files by SHA-256.

| File | Digest |
|---|---|
| proof.md | B63AD12EB79C5F777E19713D97D361844A84867D2F617CC6B418CDBC450FEC82 |
| check.py | AC769970628EC2254258971C7D6DC5D08613AC16F6AD0DC6A803BE1DB68534D6 |

**Finding.** I found no gap in §§6–7. I also read §§1–5 for the common assumptions, the scale of the lower bound and the normalization. Both bounds use the single observation time $R^2$ with the admissible walk chosen separately at each $R$. The prior long-time theorem cannot be specialized to this time.

## Admissible trigonometric polynomials

The sixth power in (13) is the cube of a normalized squared geometric sum. Its degree is $3(m-1)$. The identity
$$
 T_n(x)^2=(1+T_n(2x^2-1))/2
$$
gives degree $n$ in $k$ for the other factor. Their product has degree at most $R$ even after accounting for the integer part in $m$. Its normalized constant coefficient is one, so integrating $P-1$ gives the required sine polynomial. Strict decrease through the entire crossing region follows from monotonicity of $x\cot x$ and $T_n$ above one. Beyond $\alpha$ the upper bound $\eta<1$ excludes any extra crossing. Normalization by $D$ therefore gives all the strict endpoint signs and the specified nondegenerate maximum.

The factor $n\alpha^3=o(1)$ permits exponentiating the uniform relative error in the inverse hyperbolic cosine. The core integral has size $e^{n\alpha}\sqrt{\alpha/n}\asymp H^{25/2}$, against an outside integral $O(1/m)$ before normalization. This yields the claimed $\eta$. The implication $P\le H^2\Rightarrow\alpha-k=O((\log H)^2/(RH))$ inside the core follows by dividing $\alpha^2-k^2$ by $\alpha+k\ge\alpha$. On $[a,\alpha]$ the integrand $1-P$ is between zero and one. This and $\eta/m=o(1/R)$ yield $D=\pi-\alpha+o(1/R)$. The thin residual near the peak costs $o(1)$ in the uniform fast amplitude after multiplying by $R$. On the rest of the fast arc, $|v'|\gtrsim H^2$.

## Slow phase and lattice sum

At $\pi$ both first derivatives of the two dispersions vanish. Their second derivatives differ by $P/D$. Twice integrating the tail bound gives the power $-4$ in the error on the slow arc. After squaring, the normalized Parseval cost is $O(R^4 H^{-25}(H/R)^5)=O(1/(RH^{20}))$. This controls the full lattice of amplitudes, without any estimate on the error at individual sites.

Completing the square gives stationary point $\pi-Dy_j$, phase shift $-Dj^2/(2t)$, constant phase $\pi/4$ and amplitude $\sqrt{D/(2\pi)}$. The distance to the nearer endpoint is $D(1-|y_j|)+o(1/R)$ for $|j|\le t$. Thus integration by parts controls both omitted rays away from strips of width $2/R$. The normalized squared sum of the ray errors there is bounded by a constant times $\sum_{l\ge2R}l^{-2}=O(1/R)$. The two strips contribute the same order from the uniform amplitude bound. This proves the claimed replacement at squared norm $o(\lambda)$.

For the exceptional speeds in (17) first fix the fraction $\epsilon$ of the fast arc and only at the end send it to zero. On the retained positive segment the left speed margin follows by integrating $P-1$ up to $\epsilon\alpha$. The right margin follows by integrating from $(1-\epsilon)\alpha$ to $(1-\epsilon/2)\alpha$, which lies before $a$ for large enough $R$. The exponential lower bound on this latter interval suffices even for very small fixed $\epsilon$. Oddness handles the negative segment. The squared leakage $O(1/(t\rho))$ is $o(\lambda)$ while the removed arc cost is $O(\epsilon\lambda)$. The argument does not require a quantitative estimate uniform as $\epsilon\downarrow0$.

For the remaining speeds the phase increment is
$$
 -2D y_j-D/t-k-k'.
$$
Its difference from $-2\pi y_j$ is $O(\alpha)=o(\rho)$ everywhere on the relevant ranges. This avoids both zero and the neighboring nonzero lattice resonances. The monotone cotangent summation applies separately on the two ranges, including their last forward differences. The prefactor $R^2/t$ is one, so the double integral costs $O(\alpha^2/\rho)=O(1/R)$. The terms left after cancellation have coefficient $2|G|^2=D/\pi$. Multiplication by $\|F\|_*^2=\alpha/\pi$ gives $(1/\pi+o(1))\lambda$. Equation (2) counts both signs of the speed, including $j=0$ only once. On the lower side the two half-periods each supply $\lambda/(2\pi)$ at leading order. The factors therefore agree.

## Independent numerical diagnostics

I reran the manuscript checker with NumPy 2.4.2. I also used the following separate calculation, using the Laurent recurrence instead of interpolating the window and shifting the periodic quadrature by half a mesh step. This follows the independent-check strategy of the proposers with the new window and degree. Both runs gave the same eight-decimal entries for $\alpha,a,D,I$.

~~~text
192 0.13111121 0.07537504 3.05968014 0.52237379
256 0.10195438 0.05917377 3.07755896 0.51767674
384 0.07179169 0.04218073 3.09618590 0.51271654
512 0.05541624 0.03285954 3.10634175 0.50994573
~~~

These are finite floating-point checks. The proof of the upper limit is analytic and uses no extrapolation from these values.

~~~python
from math import log, floor
import numpy as np

def independent(R):
    L = np.longdouble
    pi = np.arccos(L(-1))
    H = log(R)
    m = floor(R/(30*H))
    n = R-3*(m-1)
    alpha = L((H+12*log(H))/n)
    # Laurent coefficients in ascending powers, starting at minimum degree.
    u = 1/np.cos(alpha/2)**2
    z = np.array([u/2,u-1,u/2],dtype=L)
    A,B = np.ones(1,dtype=L),z
    for _ in range(2,n+1):
        A,B = B,2*np.convolve(z,B)-np.pad(A,2)
    B[n] += 1
    tri = (m-np.abs(np.arange(1-m,m))).astype(L)/m**2
    raw = np.convolve(B/2,np.convolve(tri,np.convolve(tri,tri)))
    assert len(raw)==2*R+1
    b = raw[R+1:]/raw[R]
    r = np.arange(1,R+1,dtype=L)
    l,h = L(0),alpha
    for _ in range(75):
        p=(l+h)/2
        if np.dot(b,np.cos(r*p))>0:l=p
        else:h=p
    a=(l+h)/2
    D=2*np.dot(b/r,np.sin(r*a))
    # Shift the periodic quadrature by half a mesh step.
    t=R*R
    N=6*t+14
    c=np.zeros(N,dtype=complex)
    c[1:R+1]=-b*np.exp(1j*pi*r/N)/(D*r*r)
    c[-R:]=np.conjugate(c[1:R+1][::-1])
    E=np.fft.ifft(c,norm='forward').real
    wave=np.fft.ifft(np.exp(-1j*t*E))
    p=abs(wave)**2
    assert abs(np.sum(p)-1)<1e-10
    return tuple(float(x) for x in (alpha,a,D,t*np.dot(p,p)))

for R in [192,256,384,512]:
    print(R," ".join("%.8f"%x for x in independent(R)))
~~~
