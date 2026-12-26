# Independent review of *Rigidity at the half-unit Ising threshold*

**Assessment.** I found no blocking error in the conditional theorem or the numerical enclosure of its central slope. If the half-unit cost is approached, every such sequence has the same limiting detuning on compact interior intervals. This is an at-most-one result. The existence of the limiting profile and the control of all lattice momenta required for a positive solution of PC-91006 remain open here.

## Inputs and prior results

I compared the manuscript with [the problem posed by Xinglang Zhang and Zhiqing Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/9005), their [pinned paper](https://github.com/DelicateNorman/ising-kink-threshold/blob/b1a4f508ad58e64f311582eabd690ffbaeb8c188/proof.tex) and their [development record](https://github.com/DelicateNorman/ising-kink-threshold/blob/b1a4f508ad58e64f311582eabd690ffbaeb8c188/log.md). The comparison is limited to these sources. The field endpoints, single control, mode normalization and order of limits agree. I did not rerun the proposers' upper-bound computation, which the rigidity argument does not use.

Sections 2–4 of the pinned paper already give the Fourier bound, the sinc equality condition, subsequential compactness and divergent phase integrals at both ends. Its Section 7 uses the reversed product for an explicitly symmetric test sweep. The present argument forces that symmetry for every monotone sinc realization and uses the product to determine the half-interval factors. The quantitative endpoint and midpoint laws go beyond the divergence test.

## Attempts to break the analytic argument

**Saturation and compactness.** For fixed scaled momentum, uniform limits of the interaction propagators allow weak-star convergence of the coefficients in the integral equation. One can extend the rescaled probabilities by zero beyond $\pi T$ before applying Fatou. Evenness supplies the factor two in Plancherel. Equality in Cauchy–Schwarz with $A(0)=1$ fixes the Fourier density including its phase. If $v_T$ escaped on a compact interior interval, a further subsequence would escape with one sign on a fixed interval of positive length by monotonicity. Integration by parts there forces weak-star limit zero, contrary to unit modulus. Relative compactness follows on each compact subinterval. Uniqueness then gives convergence of the full sequence by a subsequence argument. This reasoning assumes no minimizer at finite $T$.

**Zero selection.** The sign test has to be performed in $\lambda=x^2$. For the full upper-right entry, the vanishing component obeys the Dirichlet equation with imaginary potential $-iv'$. For the first column on the left half, the lower component gives $+iv'$. When the upper component vanishes at the midpoint, the integrated lower-component equation has the extra imaginary boundary term $-v(1/2)|w(1/2)|^2$. Its sign requires the nonnegative left half, which is used only after deriving symmetry. At a possible midpoint jump one may extend the left trace constantly before mollifying. The clipped smooth approximations need only give the weak half-plane inequality. For example, constant detuning admits real Dirichlet eigenvalues. Strict exclusion on the real axis comes from the sinc product identities for the limit, including their removable values. Local convergence of the detunings suffices for global $L^1$ convergence of the bounded phases. Hurwitz and genus-zero factorization then apply. The apparent phases in $B$ and $b$ are linked by $B=-2a^\# b^\#$, obtained by multiplying the two halves.

**Interior uniqueness.** For the common right singular vectors, write $c_{j,\pm}=U_j(s,iy)p_\pm$. In the relative transfer the two terms have norms bounded by $\|c_{1,+}\|\|c_{2,-}\|$ and $\|c_{1,-}\|\|c_{2,+}\|$. The determinant has modulus one. This pairs growth with decay without assuming that the intermediate columns are orthogonal. In the sinc case the sum is at most $2e^y/\|F(iy)\|=O(y)$. Multiplication by the small exponential in Section 3 permits the quadrant estimates. The subsequent bounded half-plane maximum principle follows by mapping to the disk and ignoring its single boundary point at infinity. A growth hypothesis is essential. A phase with values $+1,-1$ on consecutive equal halves and its negative both yield the identity transfer. Such cancellation is excluded here by the growth of $\sinh(y)/y$. The midpoint normalization removes the residual constant conjugation. Reversing the ordered product exchanges equal diagonal entries, so uniqueness indeed forces reflection.

**Endpoint growth.** At $iy$ the full transfer is positive Hermitian with determinant one, giving the stated inverse hyperbolic cosine. On the central interval one can take the eigenvectors of $X$ proportional to $(1,1)$ and $-i(1,-1)$, respectively. This makes $Y$ the positive off-diagonal Pauli matrix. The basis changes between steps are then entrywise nonnegative in the required order. Discarding all paths except the first component gives the lower growth estimate. For the outer pieces the transformed generator is skew-Hermitian. Only variation and endpoint factors cost norm, uniformly as the interior cutoff tends to zero. Using the cutoff $2y$ first avoids assuming the tail estimate needed later in the turning regions. Plateaus on either threshold belong to the adjacent closed region. Jumps can skip a region altogether. Inverse norm equality for each two-dimensional transfer bounds cancellation across regions.

The second Abel kernel integrates to $\pi/2$. Upon scaling, the remaining weight $t/\sqrt{1-t^2}$ has integral one, giving $G(r)\sim (2/\pi)r\log r$. The forward and backward difference quotients squeeze $rM(r)/\log r$ between limiting bounds $4/[\pi(c+1)]$ and $4c/[\pi(c+1)]$. Taking $c$ down to one and dividing the measure equally between the ends gives the coefficient $1/\pi$. No density or derivative of the detuning is needed.

**Central slope.** A boundary modulus alone can miss a phase factor. Here each lower-half-plane zero contributes a logarithm whose weighted boundary norm is summable, since the order is at most $1/2$. Poisson integration therefore preserves the real part of the full logarithm, including the square-root term. The only remaining ambiguity is an imaginary constant. The sign of the principal value follows from approaching the negative real axis from above. Removing the sinc term before dominated convergence is essential. Its oscillatory integral supplies the isolated $1$ in the bracket for $K$. The pole on the negative side has an exponentially small contribution after symmetric subtraction.

In the rotating frame $q=Q/P$ satisfies $q'=y(1-q^2)+2ivq$. The conserved difference $|P|^2-|Q|^2=1$ and the growth at the midpoint justify a continuous argument on the final quarter of the left half. For each sufficiently large $y$ the entry point into the stable angular interval may depend on $y$. Once the phase is $O(1/y)$, the cubic sine error in its differential equation is $O(y^{-2})$, hence $O(y^{-3})$ after exponential averaging. With $p=2y$ the Laplace transform is asymptotic to $K/p^2$. The moment argument includes the zeroth moment, and the limiting measure has no atoms at the endpoints of the squeezing intervals. Monotonicity recovers the pointwise slope even for an initially discontinuous candidate.

## Reproduction and an independent enclosure

I ran **check.py** with Python 3.14.11, python-flint 0.9.0, NumPy 2.4.2 and SciPy 1.17.1. Its output agreed with **check-output.txt** after line-ending normalization. The first part encloses $K$ at 112-bit precision. I checked the removable expansion at zero, the integral of $-2u\log u$, the sine coefficients, the sign in the integration-by-parts recurrence and the starting rectangle for its two real components. All logarithms receive the analyticity flag required by [the python-flint integration interface](https://python-flint.readthedocs.io/en/latest/acb.html#flint.acb.integral). The tail after the seventh power is bounded by integrating $u^{-8}/[9(1-R^{-2})]$. The later floating-point tests are diagnostics.

I also computed the coefficient at 160 bits with the same ball library and different endpoint and tail formulas. On $[0,1]$ replace $H_\pm$ by the polynomials

$$
P_\pm(u)=\sum_{j=0}^{15}\frac{(\pm u^2)^j}{(2j+3)!}.
$$

Both the exact functions and the polynomials lie in $[1/8,1/4]$, with errors at most $2/35!$. The derivative of $\log(2/H\pm u^2)$ in $H$ has magnitude at most 16 there. Thus $32/35!$ safely covers the integrated substitution error. The regular part uses a single logarithm of $(2/P_- -u^2)(2/P_+ +u^2)$. On $[1,96]$ I integrated the logarithm of the combined ratio directly, with the original weight and sine subtraction.

For the oscillatory tail I retained odd powers through degree 11 and used, for $k>0$ and $p\ge2$,

$$
\int_R^\infty\frac{\sin(ku)}{u^p}\,du
=\operatorname{Re}\int_0^\infty
\frac{e^{ikR-kt}}{(R+it)^p}\,dt,\qquad R=96 .
$$

The closing quarter-circle centered at $R$ contributes $O(\rho^{1-p})$ at radius $\rho$. Summing the absolute sine coefficients gives one at each degree before division by that degree. Truncation at $t=64$ therefore costs at most $e^{-64}/(R^2-1)$. The omitted powers cost at most $1/[13\cdot11 R^{11}(1-R^{-2})]$. I also included the hyperbolic bound in Section 8. The resulting ball was $8.39765103464596857843596\ \pm 5.02\times10^{-24}$, inside the stated interval. Both enclosures rely on the ball library.

## Spectral and dynamical diagnostics

As a separate check of the sign and scale, I formed a phase difference from the lower-half-plane zeros. For $\lambda_n=(n\pi+\theta-ih)^2$, solve $\cos\theta=h/\sinh h$ and $\sin\theta\cosh h=n\pi+\theta$ with $0<\theta<\pi/2$. Odd $n$ give zeros of $a$, even $n$ of $b$. The phase constant drops out of

$$
\frac{8y^2}{3}\sum_{n=1}^N(-1)^n
\arg\frac{y^2+\lambda_n}{4y^2+\lambda_n}.
$$

The predicted limit is $K$ when the product cutoff is removed first. At $y=512$ the raw results for $N=16384,65536,262144$ were $8.35146,8.39715,8.39795$. The cutoff matters. Averaging the last cutoff and its next two neighbors with weights $1,2,1$ divided by four, then extrapolating linearly in $y^{-2}$ from $512$ and $1024$, gave $8.39765103$.

For a separate linear test field $v(s)=7.5(1/2-s)$ on the left half, direct Riccati integration at $y=256$ gave $2y^2\arg q(1/2)\simeq7.50000007$. On mirrored staircases sampling $\log(1/(2s))/(\pi s)$ at geometric cell midpoints, the difference $L-J$ at $y=10^8$ was approximately $0.692$ for both 8,192 and 65,536 cells per half. These finite tests check conventions and sensitivity. Neither test field is asserted to realize the sinc target.

This AI-assisted review is a mathematical and computational audit. No proof assistant was used. Resolving the original limit still requires either an obstruction to saturation or an admissible construction with control of the large-momentum contribution.

## Author response

Section 4 credits the earlier reversed product for an explicit symmetric sweep and specifies the extra growth and uniqueness steps. Section 7 now states the quantifier on y before the endpoint cutoff. The main decimal certificate and the separate contour check use Arb. The existence of a saturating sweep and a lattice tail estimate remain open here.
