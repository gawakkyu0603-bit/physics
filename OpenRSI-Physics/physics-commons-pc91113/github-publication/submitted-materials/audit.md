The manuscript proof.md is distributed as solution.md with its reviewed hash.

# Independent audit of PC-91113

Reviewed [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/9752), the [pinned Zhang–Cui note](https://github.com/DelicateNorman/cosine-lattice-friction/blob/48b052635a2b7874d0963d04db349a9c72d11983/proof.tex), the cited estimates in [Hairer–Pavliotis](https://arxiv.org/pdf/0707.2352), and the following local files.

- proof.md, SHA-256 E2E0A315DC05B51399E2C21D50341ADE6C25B2484AE57D41D6CE77AC0487A031
- check.py, SHA-256 DEAC5505884337535D0E06F620A642A298C0A2827698F29EE211F1FEF0D239CF

**Finding.** I found no necessary mathematical correction in §§1–8. The argument reaches the full equilibrium limit, including the positive coefficient $\alpha^2/64$. The separate $O(\gamma)$ refinement in §8 also survives the checks below. The result relies on the fixed-friction Poisson solution. Neither the leading graph limit nor a finite kinetic truncation alone implies this correction.

## Fixed-friction solution and traces

The cell equation and the $L^2$ control needed for integrations by parts agree with Theorem 3.1, Proposition 6.5 and Theorem 6.7 of Hairer–Pavliotis. In equilibrium the Itô endpoint is bounded in $L^2$ at fixed $\gamma$, so the cross term divided by elapsed time tends to zero. The martingale variance gives the factor $Z/2$ multiplying the normalized momentum-gradient norm. On the positive branch $h_E=-e^{-E}D$ and $h_x=\gamma e^{-E}P_p$ at fixed $E$. For example, differentiating the lower-turn value in momentum coordinates gives $\int_0^\infty e^{-E}AD\,dp$, zero by evenness of $P$ and vanishing of its weighted flux at infinity. The continuity and zero values of $h,h_E$ at the turn are the exact conditions that prevent boundary measures in $h_x,h_{EE}$. The constant $C/\delta$ in the scaled linear functional cancels $\delta\bar X_*(\infty)$. Thus the comparison applies to the actual solution even without a density theorem in the moving domain.

For (3) the negative interval integral of $1/w$ follows by integrating $(1+r/d_0)^{-1/2}$ above $-d_0=-a/(2\delta)$. On the positive side one uses $\int_0^r e^{\delta t}/w\,dt\le r e^{\delta r}$. This gives the claimed decay for $X_r$. For the far part of (4), the differentiated coefficient has spatial mean zero even after the cutoff. Its weighted squared dual bound on $[2,1/\delta]$ is $O(\delta^2\int_2^\infty r^{-2}dr)$. The transition contributes $O(\delta^2(1+|\log\delta|)^2)$ and the tail is $O(\delta^3)$ after changing to $E$. These suffice for the residual comparison.

## The seam and the true solution

Including the zero mode in the periodic Green sum, then removing it before adding $m''$, gives the $-i/t$ in (8). The difference between the two symbols in that display is
$$
 -i/t + (it/B)\,e^{-(1-u)t^2}/(1-e^{-t^2}).
$$
Its pole cancels at zero. At high frequency the second term decays uniformly for $0\le u\le 1/2$, so the first term gives a bounded jump after inversion. The spatial derivative has leading symbol $e^{-ut^2}it/(2B)$ and uniformly Schwartz remainder. The factor $it/(2B)$ equals $\widehat g(-t)-k$, giving a common singular part $-kG_u$ at the left seam. Reflection changes the sign of the spatial derivative alone. This accounts for the improved squared difference in (9).

Inside the open strip the equation is $W_{rrrr}-W_{\xi\xi}=\delta'_0(r)/\ell$. In particular $\delta'_0(r/\sqrt\ell)$ scales by $\ell$. The derivative source tests against $-X_r(\xi,0)$. In the integration by parts at the seam the bounded limit of $D$ is supported on $r\le0$, where the trace of $X$ vanishes. The remaining Gaussian pairs with $X(0,0)=0$ by continuity on compact sets. At fixed interior $\xi$ the turn singularity in $X_{rr}$ is locally integrable. The weighted dual integrals in (13)–(14) permit removing the spatial cutoff, since $X_{rr}=TX-\delta X_r$ and $\|A(\cdot,r)\|_2$ grows at worst like the square root of a logarithm near zero. No unweighted global $L^2$ bound on $X_{rr}$ is needed.

## Narrow region and first variation

In $d\le M\delta\rho$ with $|r|\le\delta$, the rescaling $d=\delta^2 s,\ r=\delta y$ gives a weighted Gaussian-square integral at most a constant times
$$
 \delta\int_0^{M\sqrt2}
    s^{-1}\big(s^{1/2}+s^{1/4}+s\big)\,ds .
$$
The $s^{1/4}$ arises from the growing positive weight, and $s$ from integrating the singular reciprocal up to the negative turn. At $|r|\ge\delta$ the cost is bounded by $C\delta\int_1^\infty e^{-cx}dx/x$ for the Gaussian square. The differentiated cutoff has Gaussian part bounded by $C(\delta\rho)^{-1/2}e^{-c|r|/\delta}$, so integrating its square with the spatial weight mass $O(\delta\rho)$ again costs $O(\delta)$. The absent region below the turn is covered in the unweighted cost. Outside the narrow part the squared relative error for the Gaussian costs $O(\delta^2\int_{M\delta^2}^{\ell/2}d^{-3/2}\,dd)=O(\delta)$. The long strip on which $W$ grows linearly has $O(\delta)$ derivative error per point and length $O(1/\delta)$, consistent with (12). This verifies the reduction to (15) by squaring the residual in the energy norm.

The logarithmic average in (16) counts both seams with slope $4\pi$ of $a$ in the inward coordinate. The positive-side forcing sees only $h$ because the spatial mean of $A$ there vanishes. The negative side contributes $+g^2$ in the energy. For §8, the $u$-derivative of the displayed difference symbol is uniformly Schwartz, and the same holds after subtracting the leading heat term in the spatial derivative. The jump of $g$ contributes a single atom to its variation. Translating it by $b$ still has weighted $L^1$ cost $O(|b|+b^2)$. Thus the weighted trace error is $O(\sqrt d)$ even for the squared difference, using the bounded factor $A-D$ on the first half. Integration against $\delta/d$ costs $O(\delta)$. The remaining $\log\rho$ is integrable uniformly against the trace moments. This supports the $O(\gamma)$ remainder.

## Independent shortcut for §7

For the stated Fourier convention multiplication by $y$ acts as $i\partial_t$, giving the negative imaginary part in (18). The constant $k$ in each conjugate factor pairs with a total derivative whose endpoints are both zero. In the singular term put $H=(\log C)'$. The integral of $(C'-H)/t^2$ on the line in principal value is $-i\pi(C''(0)-H'(0))=i\pi\alpha^2$ by indenting below zero. This leaves $(2\pi)^{-1}\int q\varphi'$ in addition to $\alpha^2/2$.

There is a second way to evaluate this last integral, avoiding interchange of two principal-value variables. The function $H$ is regular in the lower half-plane, is smooth to the line, and decays like $1/t$ there and on the large semicircles by §3. The same lower contour gives
$$
 {\rm PV}\int_{\mathbb R}\frac{H(t)^2}{t}\,dt
 =-i\pi H(0)^2=i\pi\alpha^2 .
$$
Since $H=tq+i\varphi'$, taking imaginary parts gives $2\int q\varphi'=\pi\alpha^2$. Consequently $I=3\alpha^2/4$. The first moment of $h$ is $\alpha^2/2$ by the Taylor expansion of $C$ at zero. Together these give $(2z(0)-I)/(4\pi\ell)=\alpha^2/64$ after the change from $\log(1/\delta)$ to $\log(1/\gamma)$.

## Numerical checks

Replaying check.py passed the assertions. At its largest grid it gave 0.0036396082 for the limit estimated from the traces. I also used a separate product computation. In the Euler products for $\cosh(t^2/2)$ and $\sinh(t^2/2)/(t^2/2)$, split each quartic into the quadratic $P_n=1-t^2/(\pi n)+i\sqrt{2/(\pi n)}t$ with zeros above the real line and its reflection. Use odd $n$ for the numerator and even $n$ for the denominator. The following diagnostic uses Euler acceleration of the alternating log factors and their derivatives, with a compactified positive-half-line Gauss rule. No convergence rate or rigorous interval is inferred from it.

```python
import numpy as np
from scipy.special import roots_legendre

def alt(a):
    z=0
    while a.shape[1]:
        z=z+0.5*a[:,0]
        a=(a[:,:-1]-a[:,1:])*0.5
    return z

for N in (24,48,64,96):
    x,v=roots_legendre(256)
    t=np.tan(np.pi*(x+1)/4)
    weights=v*(1+t*t)/4
    r=1/np.sqrt(np.pi*np.arange(1,N+1))
    s=t[:,None]*r
    P=1-s**2+1j*np.sqrt(2)*s
    C=np.exp(alt(np.log(P)))
    H=alt((np.sqrt(2)*1j-2*s)*r/P)
    h=np.sqrt(.5)+1j*(C-1)/t
    g=np.sqrt(.5)-.5j*t/C
    dh=1j*(H*C-(C-1)/t)/t
    dg=-.5j*(1-t*H)/C
    Ih=-weights@(dh*h.conjugate()).imag
    Ig=-weights@(dg*g.conjugate()).imag
    z0=weights@(-1j/(t**3*C.conjugate())*(.5*t**2/np.tanh(.5*t**2)-1)).real
    print(N, Ih, Ig, Ih+Ig, z0,(2*z0-Ih-Ig)/16)
```

At 48 terms this gave $I_h=0.014890737485$, $I_g=0.159814774572$, $z(0)=0.116470341371$, and the limit estimate $0.003639698168$. Increasing to 96 terms changed the estimate by less than $2\times10^{-13}$. This is a floating-point check of the analytic signs and normalization.
