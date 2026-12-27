The reviewed sharp-class.md and check_recovery.py are distributed as solution.md and check.py. The accompanying recovery.md keeps its original name.

# Independent review of the pressure-profile results

Reviewed on 2026-12-27 UTC against [PC-91125](https://github.com/OpenRSI-Foundation/physics-commons/issues/9764) and the relevant estimates in [Zhang and Cui's note](https://github.com/DelicateNorman/filtration-horizon/blob/b47449ee5957edd682681c918ec4ab062e681310/proof.md), Sections 4–14.

| File | Reviewed SHA-256 |
| --- | --- |
| recovery.md | F5BD609330E8A288D34A27FCAF0B09CDD1126F39D24D1E438E5836748725F6D2 |
| sharp-class.md | 40029ECCBB4ACBF382BD5A9BD4C7B0717F4602082B7AFC55AD6AD722F3941284 |
| check_recovery.py | 30D9DAEEE2951AF1071D45F7358E63A4439B6C94543AC2C0A542A5AA7C250175 |

**Assessment.** I found no required mathematical correction. These are partial results. The necessary rate for general measures is $2/\pi$. The necessity and recovery rates agree at $\kappa_*$ for the stated small-variation class with exponential tilt approaching one. The full question asks for the limit of the unrestricted worst-case discrepancy. The two statements do not settle that limit.

## Fourier gap and approximation of the forcing

With the unnormalized Fourier transform in six dimensions, the Gaussian identity in recovery Section 5 reads
$$
 \langle\widehat g,e^{-t|\xi|^2/4}\rangle
 =32\pi^6 t^{-3}\int_0^\infty x^{3/2}H_0(x)e^{-x/t}\,dx.
$$
Indeed the transformed Gaussian contributes $(4\pi/t)^3$ and the radial integral contributes $|S^5|/2$ after $x=r^2$. Bounded $H_0$ suffices, including a bounded-variation representative. For the compact distribution $W$, the Gaussian prefactor in the test ensures Schwartz decay of every derivative. Its moments use $t=n+1$, so the Laurent series of the Cauchy transform continues to the exterior of the required smaller disk. The continuations from above and below agree by the identity theorem on each connected half of that exterior. Their difference gives the distribution via the Poisson kernel. This argument rules out support at $1$ as well, so no distribution at the radial origin escapes detection. More explicitly, a spherical average supported strictly in the open ball has the form $\eta(|\xi|^2/4)$ with $\eta$ smooth up to zero. The test $x^{-1}\eta(-\log x)$ near $0<x\le1$ extends smoothly through $1$ and vanishes near the smaller disk, hence pairs to zero against $W$.

Multiplying by the physical cutoff convolves the spectrum with a smooth function supported in a ball of radius $O(M^{-1})$. The strict gap absorbs that loss. Physical smoothing then multiplies the spectrum by a compactly supported smooth function. Inverting such a radial spectrum $G(\rho)$ gives
$$
 r g(re)=\frac{1}{4(2\pi)^3}\int_0^\infty \rho^5 G(\rho)
                  H_{\rho^2/4}(r^2)\,d\rho
$$
for the exponent-3 profiles. Here the angular kernel is $(2\pi)^3(r\rho)^{-2}J_2(r\rho)$ and $H_a(r^2)=J_2(2r\sqrt a)/(ar)$. Dilation continuity in the derivative norm gives convergence of finite sums. For the dyadic estimates of Section 4, Plancherel on $\Re s=1/X$ gives the factors $X^{-1}$ and $X^{-2}$ after differentiating $x^{-3/2}G(x)$ in that section's notation. The worst exponent at infinity is $-1/4$ for $\alpha=3$. At zero the remainder after removing $s^{-\alpha}$ costs $O(X^{\alpha-3/2})$, which sums. This supports the use of derivative-norm convergence before invoking the inverse.

## Singular derivative measures

For a fixed translation by $y$ write $d=|re-y|$ and $z=e\cdot y$. Then
$$
 \frac{d}{dr}\frac{r}{d}=\frac{|y|^2-rz}{d^3}.
$$
The ratio has at most one turning point. Its supremum is bounded by $1/\sin\theta$ and its variation by $2/\sin\theta$. The second factor $F_\sigma(d)$ traverses at most two monotone branches of $d$, so its variation is at most $2\|\sigma\|$. The product estimate integrates against the spherical weight proportional to $\sin^4\theta$. This justifies the uniform variation bound even for signed measures.

For support $[c,C]\subset(0,\infty)$ and $|y|<c/4$, only the increasing branch contributes, since $F_\sigma=0$ for $d<c$. On that branch the weighted pushforward has variation at most $(1+O(|y|/c))\|\sigma\|$. The derivative displayed above has integral $O(|y|/c)$ on $r\ge3c/4$, which controls the separate product-rule term. The inverse map converges uniformly to the identity there on the transported compact interval and its derivative tends uniformly to one. Thus one has weak convergence for signed data and convergence in the norm of the difference for smooth densities. Nonnegative radial averaging preserves the upper bound with limiting coefficient one. Compact truncation and density in $L^1$ extend these two conclusions as claimed in sharp-class Section 4. The cutoff errors are controlled in norm before choosing the smoothing radii.

In particular a singular part of mass $m$ can cost up to $m+o(1)$ in the approximants after subtracting the original absolutely continuous part. The argument needs no convergence in the norm of the difference from a nonzero singular measure. Tightness of the absolute variations follows by the same compact truncation, small transported displacement and small product-rule error. The homeomorphism $r\mapsto r^2$ preserves these conclusions on the open half-line.

## Nonlinear inverse

The Wiener inverse acts in the log coordinate by convolution with a fixed finite measure, so it preserves boundedness, tightness and convergence against bounded continuous functions. The additive powers used elsewhere are continuous for such sequences by compact product approximation. Geometric convergence in the small fixed ball makes the iteration errors uniform in the sequence index.

An independent check of the required smoothing by $J$ gives an explicit norm formula. For $0<t<s$ write $j_t=J\delta_t$. Its cumulative mass is $(1-t/x)_+^{3/2}$. The difference $j_t-j_s$ changes sign at $x_*=(s^2+st+t^2)/(s+t)$, giving
$$
 \|j_t-j_s\|_1=\frac{2(s-t)}{\sqrt{s^2+st+t^2}}.
$$
Consequently on compact subintervals the measure kernel is uniformly norm-continuous. Approximation by a finite partition of unity and tightness give $JN_{m_0}(b_j)\to JN_{m_0}(b)$ in $L^1$. The singular part of $b$ is exactly the singular part of the forcing derivative. This proves the stated upper bound on $\limsup\|b_j\|$, with the matching lower bound from weak convergence.

## Rates, normalization and scope

The continued residual scales by $L^{9/2}$. In the half-plane $\Re w>1$ the real part of $1/w$ is at least $|w|^{-2}$, explaining the power nine in the bounded analytic quotient. The reciprocal map gives the slit endpoints in sharp-class Section 3. Evaluating the harmonic measure at the moving point gives $L\omega\to k(a,a+1)(1/s-1)$ for fixed $0<s<1$. The identity $(A/Q^p)'=-\mathcal F/Q^{p+1}$ then transfers the rate to the defect since $A/Q^p\to\Gamma(p)$. The normalization of the slit potential follows also from $x=b/\sin\theta$ in the defining integral. The prior recovery on $o(L)$ is sufficient in the diagonal argument for $sQ(s)\to1$.

In the converse direction the finite products have a strict exponential margin on a fixed neighborhood of the entire slit for each fixed finite sum. The mean rescaling moves the evaluation points within that neighborhood for all large $L$. The derivative penalty in the ratio leaves only $L^{3-p}$ before the exponential. Multiplying by $d_L/Z_L$ and composing with the positive dilation preserve the limiting variation bound. The last dilation to approach the borderline rate is taken before the diagonal choice of thresholds. Thus the small-variation construction works for all sufficiently large lengths in the asserted asymptotic sense.

I reran the numerical checker. It completed 24 Laplace–Bessel checks, five potential checks and five sampled finite products. The rational enclosure was $1.186415292329770217<\kappa_*<1.186415292329770218$. The sampled evaluations serve as consistency checks. The density, variation and uniform tolerance arguments above are analytic.
