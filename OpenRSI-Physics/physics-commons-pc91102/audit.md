# Independent audit of the PC-91102 equal-current construction

**Conclusion.** I found no blocking gap. The construction in the reviewed manuscript gives exact trigonometric matching through $M-2$ for every sufficiently large integer $N$. The constants in the error statement can depend on the fixed radius. I examined [the posted question](https://github.com/OpenRSI-Foundation/physics-commons/issues/9701) and the proof on 27 December 2026, approximately 06:04–06:07 UTC. This is an independent mathematical review with supplementary numerical checks. It gives no effective threshold and makes no claim about the best degree at a specified finite size.

## 1. Count arithmetic and the two Fourier copies

With $M$ the largest even integer at most $\Lambda-1$, we have $1\le\Lambda-M<3$. Consequently $\kappa$ stays between positive fixed multiples of $1/M$ uniformly, including at the rounding boundaries. The centered sum of the squared indices through $j$ is $(x^3-x/4)/3$ at $x=j+1/2$, and summing the cosines gives the second term of $A(x)$. In particular $a_0=0$. Cumulative rounding makes all nonexceptional counts integers, and the lone antipodal count is then an integer by total mass. Reflection of the discrepancy about a half site makes the counts symmetric about a site. The small correction to the real counts is bounded by $O(H/R)+1$ off the exact inner block, where the counts already tend uniformly to infinity. Thus nonnegativity and availability of at least two wires wherever a nontrivial width is used follow.

In the Fourier convention of the manuscript, differencing the discrepancy contributes $(1-e^{2\pi it})\widehat a$. Moving it to the right and dividing by $2\pi it$ gives the stated positive $f_*$. The two equations at $t$ and $t-1$ differ in the coefficient of the second moment by exactly $i\pi$. At the Nyquist frequency the first moment has zero coefficient by oddness of its sequence, and the prescribed sources give this same zero. The artificial equations for the extra pair $\pm(M-1)$ are a device for constructing the particular solution. Only the low copies at $\pm1$ must remain after homogeneous correction. Since differentiation of the first harmonic has multiplier $-2\pi it$ at these low copies, the correction $(G'/2,G)$ preserves them with the stated sign. The mean equation is simply exact total mass.

## 2. Weighted rough-source estimate (5)

The main possible difficulty is the apparent discontinuity of the multipliers at zero. On the negative signed half, periodic extension satisfies
$$
 D_f(1+t)+i\pi t S_f(1+t)=f(t),\qquad -1/2<t<0.
$$
Together with the positive half and the chosen value at zero this gives smoothness of the fast first-moment symbol. The fast second-moment symbol vanishes near zero. Both fast convolutions therefore have more than the required summable weighted decay. The factorial estimates survive the fixed finite number of differentiations of $f_m$ because any fixed power of $m$ can be absorbed in an exponential.

In the low part, summation by parts may be used even at a noninteger evaluation point by extending the sampled symbol by zero beyond the outer cutoff. This avoids an erroneous cyclic boundary term. For derivative order $r$ the finitely many differences crossing the jump each cost $O(M^{-r})$ and the other differences have that same bound in total. The normalization $1/M$ and $r+1$ denominator factors give precisely the power $1+r$ in (6).

The symmetrization of the evaluation kernel is justified for the full even output before splitting the source indices. It does not require the centered discrepancy to be site-even. For $n=|j|\ge1$, the part $|l|\le2n$ contributes at most $O(L V_n\log M)$ before the polynomial correction. Its correction coefficient is bounded by the sum of $L V_l/(1+|l|)^3$, using evenness in the evaluation variable. For $n<R$ use $V_l\le |l|^4/R^2$ to get $O(Ln^2/R^2)$. For $n\ge R$ use $V_l\le |l|^2$ to get $O(L\log M)$. Multiplication by the bounds for $J$ and $J'$ gives the stated weights.

For $|l|>2n$, circular distance to the evaluation interval is at least $|l|/2$. The fourth derivative bound removes the constant and quadratic terms up to the interpolation error at 1. The costs are $O(n^4/|l|^5)$ for the corrected kernel and $O(n^3/|l|^5)$ for its derivative. Replacing the quadratic by $J$ has the same order because $|l|\le M/2$. For $n<R$, the weighted tail is bounded by $O(\log M/R^2)$ from the quartic weight up to $R$ and the quadratic weight beyond. For $n\ge R$ it is $O(n^{-2})$. These bounds also give the required first-moment estimate, since $n^3/R^2\le U_n$ in the first range and $n\le U_n$ in the second. The near-site estimates for the fast kernels use both polynomial weight bounds, with the value at site zero controlled by $O(L/R^2)$ before correction. This verifies (5), including the scale at site 1.

## 3. Sign and uniformity of the Hilbert limit (7)

For $t>0$ near zero, multiplication by $e^{-i\pi t}$ cancels the half-site phase of $S_{f_*}$ and the limit is $-i/\pi$. For $t<0$ the shift by 1 supplies the opposite sign. With the inverse phase $e^{-2\pi i\xi y}$, the regularized inverse transform of $-i\,\operatorname{sgn}(\xi)/\pi$ is
$$
 -\,\frac{y}{\pi^2(y^2+\eta^2)}
$$
when the multiplier is damped by $e^{-2\pi\eta|\xi|}$. This sign combines with the negative input $-v^3\phi(v)$ to give (7). Division of $v^3$ by $y-v$ leaves the remainder $y^3/(y-v)$. Integration against the even cutoff yields the logarithm in (8), strictly positive for $y>0$ since the cutoff falls from one to zero. In particular $L''(0)/2=-\pi^{-2}\int\phi<0$, whereas the fourth-order coefficient is positive.

The sampled Fourier tails are summable uniformly with four powers of the rescaled frequency by taking sufficiently many differences of the compactly supported input. The single jump at zero in the limiting symbol is bounded and harmless in the Riemann sums. This yields the claimed compact $C^4$ convergence and global derivative bounds. Mere uniform convergence of the function values would have been insufficient at fixed $j$. The fourth-order argument retains $j^4-j^2$, which is uniformly positive relative to $j^4$ exactly in the range $j\ge2$. The error from replacing $j^2$ by $J(j)$ is relatively $O(R^2/M^2)$ there. The far range uses the negative interpolation coefficient and $J(j)\asymp j^2$ up to the antipodal site. For the first moment the fast convolution retains the local cubic bound, giving $O(\kappa)$ at site 1 as required.

## 4. Single wires, fixed point and quantifiers

The independent coordinate at site 1 is $d_1$ alone. Across the box it satisfies $d_1=O(\sigma/R)$, so $d_1^2=O(\sigma^2/R^2)$. Thus $J(j)d_1^2=O(\sigma^2 V_j)$ and $J'(j)d_1^2=O(\sigma^2 U_j)$ at every nonzero site. At a fixed point the restored second moment at site 1 is exactly the square of the same first moment since $J(1)=1$. Treating the square as an independent coordinate would not justify applying Brouwer to a rectangular domain. The manuscript avoids this issue. At $M/2$ the odd first moment is fixed at zero and the symmetrically paired offsets, with a zero if necessary, have vanishing odd moments.

For $|j|\ge2$, $U_j^2=j^2V_j$ and $c_j\asymp j^2$ put the square-root argument on the real side for all sufficiently large $M$. The normalized symmetric lists work for both even and odd counts. In (5) the rounding and higher-moment estimates relative to $\sigma$ are bounded by constants times $M^{-1/5}\log M$ and $M^{-3/10}\log M$, respectively. Both tend to zero uniformly. The continuous map preserves a finite-dimensional convex box for each sufficiently large $N$. Varying the dimension with $N$ is immaterial. No contraction or convergence of fixed-point iteration is needed.

Finally the first harmonic is matched to $-1/2$, and the first possibly unmatched harmonic is $M-1$. The geometric series for the squared error therefore begins at $a^{2M-4}$. Because $M-2>\Lambda-5$, this gives the claimed radius-dependent constant for large sizes. For fixed $0<a<1$ each remaining finite size has finite normalized error. This addresses all integers, with no uniformity in the radius required.

## 5. Independent sign diagnostic

I used NumPy 2.4.2 with $N$ the nearest integer to $(M+2)^3/(2\pi^2)$. For $1<y<2$ the test cutoff was the ratio of $\exp(-1/(2-y))$ to the sum of that quantity and $\exp(-1/(y-1))$, with even extension and the stated plateaus. I transformed the smooth discrepancy computed by direct summation of $j^2-w_j$, used the two Fourier copies, and applied the corrections including a trial single-wire value $0.7\kappa$. The resulting second moment at 1 agreed with the imposed square within $10^{-12}$.

| $M$ | $(S_1-S_0)/\sigma$ before correction | Minimum corrected second moment divided by $\sigma V_j$ for $2\le j\le M/2$ | Relative Fourier residual |
|---:|---:|---:|---:|
|256|−0.292814|0.119880|$1.07\,10^{-16}$|
|4096|−0.294510|0.118919|$6.52\,10^{-17}$|
|65536|−0.297290|0.111132|$6.93\,10^{-17}$|

The last column rounds upward the largest residual over required copies divided by $\|\widehat d\|_\infty+\pi\|\widehat s\|_\infty+\|\widehat a^*\|_\infty$. This diagnostic tests the signs and homogeneous correction only. It uses floating arithmetic and omits the rounding and higher-moment feedback. The existence argument above is independent of the diagnostic.

## Response

The final version explicitly gives the low-copy identity for negative signed frequencies and distinguishes the single-wire count from a lower bound constant. The finite diagnostics are separate from the proof.
