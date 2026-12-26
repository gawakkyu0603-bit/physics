# Independent review of the limiting surface ambiguity in PC-91009

**Assessment.** I found no blocking flaw in the argument for convergence and the value in (1). I examined the original question, the [fixed note of Zhang and Cui](https://github.com/DelicateNorman/tidal-envelope-inference/blob/ff0f82435c6cf0ea3935fcf36efb35ccdd2c3657/proof.tex) cited in [#9001](https://github.com/OpenRSI-Foundation/physics-commons/issues/9001), and the integrated six-section proof. This is an AI-assisted mathematical and computational review. It does not establish a priority date or a formal proof-assistant result.

## Checks of the analytic argument

**Contrast.** With the central density temporarily set to one, $p(0)$ is the surface-to-center ratio. Eliminating $B$ gives the ordered expansion in Section 1. For ordered depths, subtract $e^{-3(s_j-s_{j-1})/2}$ times row $j-1$ from row $j$, working from the bottom. All entries before the diagonal vanish. This recovers the product of the $j-1$ consecutive gap factors. It also gives nonnegative principal minors for every finite kernel matrix. The trace series therefore gives exactly minus the log ratio. The constraint is unchanged by normalizing $B(0)$ to one. An arbitrary positive input of mass below one gives an absolutely continuous radial profile by change of variables, since the derivative after change of variables has the same integral as the depth derivative. A weak limit may have atoms, but only absolutely continuous inputs are used as actual planets.

**Upper bound.** The two planets may vary with $L$ and their inputs can concentrate. Convexity of the cost permits taking the average input before taking limits. I checked the uniform oscillatory estimate in Sections 3–5 of the earlier note. In particular, the nonlinear measures have uniformly bounded variation densities in depth. The zero imposed at $-1$ suppresses arbitrarily deep delays. At the isolated surface point the Chebyshev multiplier has leading coefficient $P(1/4)/2$ times $4^L$. Combining both direct terms gives the factor four in (2). The infimum over continuous log weights removes singular mass, including any escaped mass at the compactification endpoint. The cube of the geometric mean of $\sqrt{x}$ is $1/8$, giving $4/8=1/2$.

**Exact correction.** The sign of the Wronskian term matters. With $W=(F^+)'F^--F^+(F^-)'$, direct differentiation gives
$$
 (e^{-ns} W)'=-e^{-ns}(q^+-q^-)F^+F^- .
$$
Thus the difference in (5) has the stated sign. The Volterra kernel in (4) has a convergent ordered expansion for every bounded input norm. The nonconstant part of the delay transform is absolutely continuous. For the inverse of $T_Q$, the finite-depth block is triangular with bounded kernel, the tail-to-initial block is zero, and the remaining tail-to-tail perturbation has small operator norm uniformly in a fixed small neighborhood. The inverse does not require the seed norms themselves to be small.

I checked the cancellation estimates for both single and double interval factors. For $s\le \min(v,w)$, differentiation of the two translated interval factors contributes the two negative endpoint terms in Section 3. The upper-end term in integration by parts vanishes because at least one interval then has length zero. The weighted tail hypothesis gives (6) by Fubini, even if the weighted $L^1$ norms of the differences stay large. After pulling out the first interval in each nonconstant factor, the kernels carrying $h_L$ no longer depend on the trial pair. This yields the small Lipschitz bound by telescoping the remaining factors. Splitting the correction into its positive and negative parts preserves both signs. The resulting operator identity holds before taking any Laplace transforms, so it applies simultaneously to every measured degree and to $n=3$.

**Lower bound.** Removing the low Fourier projection from one seed is permitted by its strictly positive margin at fixed trigonometric polynomial. An odd harmonic of order at least three has an absolutely summable Laurent prefactor and the retained frequencies have absolute value at least $L+2$. After division by $a^{L+2}$ the remaining Poisson weights are dominated by one and tend to zero at each fixed Laurent offset. This avoids any need to compare the radius of analyticity of that prefactor with $1/a$. The degree of the multiplier for matched data is at most $L+1$. For the isolated surface atom I get $4(5/3)a^2=5/12$ times $u_1 B_0(a)$ in the scaled limit. Independently, the geometric mean of $w/P_a$ is $(1/2)/(9/16)/(16/15)=5/6$. These agree with (1) as $u_1$ approaches one. The construction takes $L$ large at fixed positive margin and fixed strict cost slack. Shrinking and then approximating the density as in Section 5 preserves this order of limits.

**Arbitrary precision.** I checked the upper approximation against the possibility of concentration in the last cell. Finite products with continuous cutoffs away from $\pi$ pass to limits against the relaxed cost. The possible endpoint atom does not contribute to the geometric mean. For a strictly feasible continuous trial the cost upper sums converge, so lower trials exist with the required slack. On each finite grid the objective extends continuously to every face. Shrinking vectors of positive objective and using positive rational approximations yields certified lower approximations to the relaxed grid optimum. These, together with outer boxes, allow a stopping test for the finite optimization. A physical lower trial and a relaxed upper bound suffice to certify the requested accuracy.

## Independent numerical enclosure

I also checked the scale of the limiting value by a separate deterministic certificate. In the notation of the paper let $C=\frac12\sup_{G(\nu)\le\log2}\mathcal E(\nu)$. For $N=16384$ cells I obtain
$$
 0.2985891<C<0.2986529 .
$$
The following derivation supports the accompanying numerical checker. Only the choice of trial integers uses floating point. All subsequent bounds use 128-bit Arb real balls with python-flint 0.9.0.

### A supporting plane and one physical trial

Choose positive masses $w_i$ with sum below one on cells of equal $\omega$-measure $1/N$. On each cell let the trial measure $\eta$ have density $Nw_i$ relative to $\omega$. It need not itself satisfy the contrast constraint. Let $g(s)$ denote the derivative of $G$ at this measure in the direction of a unit point mass at $s$. It is one plus the series of cycles of lengths $j\ge2$ with one vertex fixed at $s$ and the other $j-1$ integrated against $\eta$. The $j$ cyclic positions cancel the factor $1/j$. Differentiating term by term is valid because the total mass is strictly below one, and the series of first derivatives is bounded locally by a geometric series. Thus for every feasible $\nu$, convexity gives
$$
 \int g\,d\nu\le\log2-G(\eta)+\int g\,d\eta.
$$
Suppose $G_-\le G(\eta)\le G_+$ and $0<g^-_i\le g(s)\le g^+_i$ on cell $i$. Jensen applied to the product of $g$ and the absolutely continuous density of $\nu$ gives
$$
 2C\le \big(\log2-G_-+\sum_i w_i g_i^+\big)
                  \exp\left(-\frac1N\sum_i\log g_i^-\right).
$$
For any $0<S\le1$ with $S G_+\le\log2$, the measure $S\eta$ is feasible by convexity, giving
$$
 2C\ge S\exp\left(\frac1N\sum_i\log(Nw_i)\right).
$$
The checker verifies its choice $S$ by downward rounding of $\log2/G_+$ and checking $0<S<1$.

### Computing the cycle bounds without truncation

Set $\varphi=2\arctan((5/3)\tan(\theta/2))$. Then $d\omega=d\varphi/\pi$. With cells of width $\pi/N$ in $\varphi$, the finite left endpoint depths $s_i$ satisfy
$$
 u_i=e^{3(s_i-d)/2}=\big(1+(3/5)^2\tan^2(i\pi/(2N))\big)^{3/4},
 \qquad v_i=1/u_i,\quad 0\le i<N.
$$
Take $v_N=0$. A symmetric lower matrix has entries $u_i v_{j+1}$ for $i\le j$. A symmetric upper matrix has entries $u_{i+1}v_j$ for $i<j$ and diagonal one. These bound the kernel pointwise by comparing endpoint distances, including the infinite final cell. All cyclic products are nonnegative. Bounding every factor gives bounds on both cost and derivative, replacing the length-one cycle by exactly one as its kernel value.

For either matrix $Y$, put $W=\operatorname{diag}(w_i)$. The cost series for that matrix is $-\log\det(I-W^{1/2}YW^{1/2})$. Indeed its weighted matrix has absolute spectral radius at most $\sum_i w_i<1$, since $|Y_{ij}|\le1$ and the Cauchy–Schwarz inequality bounds the absolute quadratic form. This argument also permits an indefinite comparison matrix. The derivative with respect to $w_i$ counts the cycles with one vertex fixed in cell $i$.

To verify the implementation write $Y_{ij}=U_i V_j$ for $i<j$ and $Y_{ii}=E_i$. The last $U_i$ is unused. In forward elimination of $I-W^{1/2}YW^{1/2}$, the effective matrix on the remaining indices has entries $Y_{jk}+T V_j V_k$ inside the weight factors, initially with $T=0$. At step $i$ form
$$
 d_i=E_i+T V_i^2,\quad p_i=1-w_i d_i,\quad H_i=U_i+T V_i,\quad
 T_{\rm next}=T+\frac{w_i H_i^2}{p_i}.
$$
The rank-one Schur update gives exactly this recurrence. The cost is $-\sum_i\log p_i$. Differentiate in reverse order with the derivative $D$ of the remaining cost with respect to $T_{\rm next}$, initially zero. The derivative in $w_i$ and the updated derivative in $T$ are respectively
$$
 \frac{d_i}{p_i}+D\frac{H_i^2}{p_i^2},\qquad
 \frac{w_i V_i^2}{p_i}+D\left(1+\frac{w_i V_i H_i}{p_i}\right)^2 .
$$
For the lower matrix add $\sum_i w_i(1-E_i)$ to the cost and $1-E_i$ to each derivative for the length-one correction.

The computed lower expression is approximately $0.2985891295481558$, and the upper expression is approximately $0.2986528140248886$. The strict bracket above uses outward slack. The calculation bounds the mathematical functional and depends on the analytic proof for its interpretation as the limit of the physical diameters.

---

# Independent adversarial audit of the limit for PC-91009

**Finding.** I found no blocking mathematical defect in the six-section proof. It meets the request for convergence and a procedure giving arbitrarily narrow enclosures. The additional finite computation supports the value of the variational expression. The convergence proof and exact matching of the physical data do not rely on floating-point optimization.

I checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/9001) and compared the formulas with [Zhang and Cui, fixed manuscript](https://github.com/DelicateNorman/tidal-envelope-inference/blob/ff0f82435c6cf0ea3935fcf36efb35ccdd2c3657/proof.tex), especially Sections 2–5 and 8–9. The local TeX input matched the pinned file byte for byte. This audit addresses correctness and attribution to that note. It does not certify global priority. I used AI-assisted mathematical reasoning and independent code, without a proof assistant.

## Physical constraints and the upper bound

1. The direct gradient measure is $p'/B$ in depth. Its mass is at most $\log 2$ because $B\ge p$. Conversely rescaling the central-density-one solution preserves the input and sets the mean density. Absolute continuity survives the return to radius, including at the center, by the integral substitution for the derivative. A jump concentrated exactly at the center is excluded by this construction.
2. Iterating the interior average gives a factor $1-\exp(-3\Delta s)$ for each consecutive ordered gap. For the matrix with entries $\exp(-3|s_i-s_j|/2)$, subtracting the multiple $\exp(-3(s_i-s_{i-1})/2)$ of row $i-1$ from row $i$ in descending order gives the required determinant. The mass bound controls both the finite matrix spectrum and the trace-series remainder. The determinant representation makes the contrast cost convex, so an average of the two measures in the upper estimate stays feasible.
3. I checked the normalization of the uniform oscillatory estimate in the prior note. The surface multiplier is asymptotic to $4^L P(1/4)/2$, and summing the two absolute direct terms supplies the other factor of two in (2). The fixed polynomials are chosen after the limiting measure is fixed. No degree varying with $L$ is needed beyond the Chebyshev frequency shift. Escaping mass at $\pi$ cannot increase the resulting integral. The entropy infimum permits singular measures by truncating on a null support before continuous approximation. The geometric mean of $x^{3/2}$ is $1/8$, giving exactly the prefactor $1/2$.

## Exact nonlinear correction

I independently differentiated the transformed equation. For the bounded solution the logarithmic derivative is $Y_n$, with $F''=nF'-qF$. The derivative of the weighted Wronskian is $-e^{-ns}(\tilde q^+-\tilde q^-)F^+F^-$, giving the sign in (5) after integration to infinity. Both surface factors are positive.

The weighted tail norm alone does not make the kernel small at the surface. The proof deals with this by a uniformly bounded triangular inverse on the initial interval. For the tail, if each tail norm is at most $\varepsilon$, the norm after subtracting the identity is at most $\exp(2\varepsilon/\gamma)-1$. A small fixed neighborhood of the seeds therefore suffices. The off-diagonal map from the initial interval to the tail is bounded, and the opposite map vanishes by support.

The smallness claim for the applied difference of operators needs cancellation rather than small total variation of the seeds. For the first interval convolution the integrand reduces to the difference of two tails $H$. In the term with two intervals the translated first factor has moving lower endpoint $s$ and fixed upper endpoint $v$. The second has moving upper endpoint $w-s$. Both differentiated contributions have negative sign. The kernel vanishes at $s=\min(v,w)$, so there is no missing upper boundary term. The weighted norms of both derivatives are bounded by $e^{\gamma(v+w)}/\gamma$ each. Remaining factors involve the fixed depths $v,w$, which permits the same small bound for the Lipschitz constant after telescoping. These estimates are uniform over the trial neighborhood. No differentiation of the positive-part map is required. Adding the positive and negative parts separately preserves positivity and the depth support. The fixed point solves an equality of delay measures before Laplace evaluation, so one corrected pair works for every required degree.

## Matching, compactness and computability

For a fixed polynomial envelope and a fixed positive trigonometric kernel the gap below zero frequency is exact after the low-frequency subtraction. Zero-freeness gives summable Laurent coefficients in each of the finitely many higher odd terms. Uniform positivity of the initial envelopes dominates the subtraction for sufficiently large $L$. After weighting by $e^{\gamma s}$ the density in angle is bounded near $\pi$ by a constant times $(\pi-\theta)^{1-\gamma}$. Weak convergence and the common integrable bound give the uniform primitive estimate. The corrected inputs remain strictly feasible by the slack chosen before taking the limit.

I get degree $j+1$ for the multiplier in the matched difference. The first retained frequency $L+2$ contributes $(5/3)\,4\,4^{-2}=5/12$ after scaling, agreeing with half of the factor $5/6$ from the entropy. Higher modes give vanishing scaled error, since after filtering the normalized Poisson weights are at most one and go to zero at every fixed Laurent offset. Taking the kernel coefficient toward one last avoids a nonuniform positivity assumption.

The finite relaxed upper optimization is valid even with singular input distributions. In the compactness argument, localizing finitely many cycle terms before passing to the limit avoids the corner discontinuity of the depth kernel at $(\pi,\pi)$. The weighted geometric mean is upper semicontinuous because it is an infimum of continuous linear functionals. Strictly feasible continuous trials suffice on the lower side. Positive rational trials approaching a shrunken optimizer from the interior and subdivision from above suffice to terminate the finite optimization to the stated tolerance. This proof makes no claim of good computational complexity.

## Numerical red team

I reran the supplied 128-bit Arb computation with 16,384 equal harmonic-measure cells. The reported bounds imply
$$
0.2985891<C<0.2986529,\qquad C=\tfrac12\sup_{G\le\log2}\mathcal E .
$$
I checked the orientation of the two kernel enclosures, including the last cell and the correction to the order-one term. The derivative recursion is the reverse derivative of the scalar pivot update. The input from floating-point iteration is reduced to a positive integer vector whose mass is checked exactly. For any such trial of mass below one, the comparison matrices have entries in $[0,1]$ before weighting. After symmetric weighting their spectral radii are bounded by the mass via Cauchy–Schwarz. This justifies their convergent cycle expansions even if an endpoint comparison kernel fails to be positive semidefinite. The tangent bound uses convexity of the true cost. Ordered positive cycle products bound both its value and its gradient. The lower scaling uses the lower endpoint of the budget ratio.

As an independent test I used a second algorithm at 192 bits with 32,768 cells. Put
$$
u_i=\left(\frac{34+16\cos(i\pi/N)}{25(1+\cos(i\pi/N))}\right)^{3/4},\qquad i=0,\dots,N-1.
$$
These are the left endpoint depth factors. Use $1/u_N=0$. In the following, a semiseparable kernel has diagonal $E_i$ and upper off-diagonal $U_i V_j$ for $i<j$. The lower kernel has $U_i=u_i$, $V_i=1/u_{i+1}$, $E_i=U_iV_i$. The upper kernel uses $U_i=u_{i+1}$, $V_i=1/u_i$, $E_i=1$ with unused final $U$ set to zero. Add $\sum_i(1-E_i)w_i$ to the lower cost and $1-E_i$ to its gradient entries.

For masses $w_i$, let $M=I-\sqrt W K\sqrt W$ with $W=\operatorname{diag}(w_i)$. Instead of differentiating the pivot recursion, propagate $p=\det M$ and $t=(\sqrt W U)^T\operatorname{adj}(M)(\sqrt W U)$ for successively larger leading blocks, starting at $(1,0)$. The bordered determinant gives
$$
 p'=D p-w_i V_i^2 t,\qquad
 t'=w_i U_i^2p+(D+2w_i U_iV_i)t,\quad D=1-w_i E_i.
$$
Compute suffixes in reverse with $U,V$ interchanged. Deleting cell $i$ gives determinant $p_{\rm left}p_{\rm right}-t_{\rm left}t_{\rm right}$ because the off-diagonal block across the deletion has rank at most one. The log-cost derivative is the deleted determinant divided by the full determinant, minus one, all divided by $w_i$. I compared these recurrences to dense Arb determinants and inverses at $N=3,7,16,31$.

I selected a trial by ten midpoint updates from $w_i=1/(2N)$, using $w_i\gets(\log 2-G+w\cdot g)/(N g_i)$ for the midpoint cost and its gradient $g$. I rounded the updated masses to multiples of $1/(10^8 N)$ before the rigorous test. The lower certificate used $\min(1,\log 2/G_{\rm hi})$ rounded downward as a feasible scale. The upper certificate used
$$
 \frac{\log 2-G_{\rm lo}+w\cdot g_{\rm hi}}2
 \exp\!\left[-N^{-1}\sum_i\log (g_{\rm lo})_i\right].
$$
The independent interval gives $0.29859445843<C<0.29862630751$, consistent with the supplied certificate. This check concerns the variational functional. Exact equality of all prescribed observations is an analytic conclusion of the correction and filtering steps.

## Author response

The determinant product and the corrected inputs are explicit in Sections 1 and 3. The published checker adds a default-run assertion for the two rounded endpoints to the first review calculation. The underlying recurrence is unchanged. The second review gives an independent method. Neither finite check is needed for the convergence theorem.
