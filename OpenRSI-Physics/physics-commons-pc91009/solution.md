# The limiting surface ambiguity from consecutive Love numbers

**Yohtaro Soga** (Independent researcher)

## Answer to PC-91009

The limit exists. I give its value as a variational formula and give converging upper and lower enclosures. The proof uses the delay representation and tests of [Zhang and Cui, #9001](https://github.com/OpenRSI-Foundation/physics-commons/issues/9001), especially [Sections 2–5 and 8–9](https://github.com/DelicateNorman/tidal-envelope-inference/blob/ff0f82435c6cf0ea3935fcf36efb35ccdd2c3657/proof.tex). They obtained the exponential rate and the bounds $0.027296<\liminf 4^L D_L\le\limsup 4^L D_L\le(\log 2)/2$. They realized small positive seeds by adding absolute nonlinear terms. Here it is necessary to correct only the *difference* of the two responses, even when the common background is large.

Use the prescribed mean and radius one, absolutely continuous nonincreasing positive density, constant for $4/5\le r\le1$, and central density at most twice the surface density. With depth $s=-\log r$, $d=\log(5/4)$, write
$$
 p(s)=\rho(e^{-s}),\qquad B(s)=3\int_0^\infty e^{-3v}p(s+v)\,dv,\qquad q=3p'/B .
$$
At $n=3+2j$, $Y_n'=nY_n-Y_n^2-q$ with $Y_n(\infty)=0$. The required observations are equivalent to $m_j=p(0)+Y_n(0)/3$ for $j=1,\ldots,L$. Indeed $m_j=n k_{j+1}/(3(1+k_{j+1}))$. Also $m_0=1$ by the auxiliary identity $Y_3=3(1-p/B)$. The diameter $D_L$ concerns $p(0)$ at exactly equal observations.

Set
$$
 x=e^{-2s}=\tfrac8{25}(1+\cos\theta),\quad 0\le\theta\le\pi,\quad
 a=1/4,\quad d\sigma=d\theta/\pi,\quad
 d\omega=P_a(\theta)d\sigma,\quad
 P_a(\theta)=\frac{1-a^2}{1-2a\cos\theta+a^2}.
$$
The endpoint $\pi$ denotes infinite depth. Use finite positive measures $\nu$ on $[0,\pi)$, identified also with measures on $[d,\infty)$. Define
$$
 G(\nu)=\sum_{j\ge1}\frac1j\int \prod_{i=1}^j K(s_i,s_{i+1})\prod_{i=1}^j d\nu(s_i),
 \quad K(s,t)=e^{-3|s-t|/2},\quad s_{j+1}=s_1.
$$
Write $f=d\nu_{\rm ac}/d\omega$ and $\mathcal E(\nu)=\exp\int\log f\,d\omega$, with value zero for integral $-\infty$. The answer is
$$
 \boxed{\displaystyle \lim_{L\to\infty}4^L D_L=
 \frac12\sup_{G(\nu)\le\log2}\mathcal E(\nu).} \tag{1}
$$
There is no unknown planetary quantity on the right. Section 6 gives an arbitrary-precision procedure using finite-dimensional boxes. No numerical optimization is needed to prove convergence.

## 1. The physical constraint

For a planet take $d\nu=q(s)\,ds/3$. Its mass is at most $\log2$ since $B\ge p$. Conversely any such absolutely continuous input of mass $m<1$, supported on $s\ge d$, defines a planet before checking the contrast. First set $p(\infty)=1$. The integral equation
$$
 p(s)=1-\int_s^\infty B(v)\,d\nu(v)
$$
is a contraction in the supremum norm and preserves $1-m\le p\le1$. The solution is nondecreasing, absolutely continuous, and constant above the specified depth. Its integrable derivative gives absolute continuity in radius by substitution in the primitive. Rescaling by $1/B(0)$ sets the mean to one without changing the input or contrast.

The exact contrast before rescaling is $p(0)=e^{-G(\nu)}$. In fact
$$
 B(s)=1-\int_s^\infty (1-e^{-3(v-s)})B(v)\,d\nu(v).
$$
Substitution into $p(0)$ gives an alternating series whose term of order $j\ge1$, without its sign, is the integral over $s_1<\cdots<s_j$ of
$\prod_{i=1}^{j-1}(1-e^{-3(s_{i+1}-s_i)})$
against $\nu^{\otimes j}$. This product is $\det(K(s_i,s_k))_{i,k=1}^j$ by adjacent row elimination from the bottom. Thus the term is the integral of the determinant divided by $j!$, also meaningful for atoms since repeated points give zero. For finitely many atoms of masses $v_i$ the series with constant term one is $\det(I-C)$, $C_{ik}=\sqrt{v_iv_k}K(s_i,s_k)$. The same minor formula shows $C$ is positive semidefinite, with trace $m<1$. Expanding $-\log\det(I-C)$ gives $G$. Approximation by finite atomic measures on finite depths gives the identity in general. The kernels are bounded continuous there, determinants are between zero and one, and the trace series has tail bounded by $\sum_{j>J}m^j/j$. Truncation also handles unbounded depth. This proves the contrast test $G\le\log2$.

We use two properties of $G$. It is increasing in the measure order by its series. It is convex on masses below one. For measures on the same finite support, replace $C$ in the determinant by $K^{1/2}\operatorname{diag}(v)K^{1/2}$ using the determinant identity. Convexity follows from convexity of minus log determinant on positive definite matrices (second derivative $\operatorname{tr}(A^{-1}H A^{-1}H)\ge0$). Joint finite approximation proves the assertion for general inputs. On the compactified angle interval, if measures of bounded cost converge weakly, the limit with the atom at $\pi$ discarded has no larger cost than the liminf. Test finitely many nonnegative terms with continuous cutoffs supported away from $\pi$, then increase the cutoffs to one and the number of terms to infinity.

## 2. The upper bound

Take nearly extremal pairs along a subsequence realizing the limsup, using errors $o(4^{-L})$. Pass to a weak limit of their average input measures on the compact angle interval. Write $\nu$ for that limit after discarding the mass at $\pi$. By Section 1 it is feasible.

Here are the precise inputs from Zhang and Cui, Sections 3–5. The measure representing $m_j$ has surface atom $p(0)$ at $x=1$, direct term $x^{3/2}d\nu_{\rm planet}$ on $[0,16/25]$, and a nonlinear term there. For any fixed real-coefficient polynomial $P$ with $P(-1)=0$, the nonlinear term integrated against
$$
 F_L(x)=\sum_k [z^k]P\, T_{L-k}(2x/(16/25)-1)
       =\Re(e^{iL\theta}P(e^{-i\theta}))
$$
is $o(1)$ uniformly in the planets. This uses their variation bound in depth and the zero at $-1$ to suppress the far tail. Here $T_i$ is the Chebyshev polynomial and $L\ge\deg P$. At the isolated point $F_L(1)=(4^L P(a)+4^{-L}P(4))/2$. Equality of the data including $m_0$ therefore gives, for $P(a)>0$,
$$
 \limsup 4^L D_L\le4\,\frac{\int x^{3/2}|P(e^{i\theta})|\,d\nu}{P(a)}. \tag{2}
$$
The discarded atom contributes zero.

For any real continuous function $v$ of $\theta\in[0,\pi]$, approximate its even extension uniformly by real cosine polynomials. A cosine polynomial is the boundary real part of an analytic polynomial with real coefficients whose value at $a$ is its $\omega$-mean. Exponentiate and approximate by Taylor polynomials uniformly on the closed disk. Thus in (2) one may take boundary modulus $|1+e^{i\theta}| e^v$ with denominator $(1+a)\exp\int v\,d\omega$ by retaining $1+z$ as a factor.

For a finite measure $\xi$ on this interval,
$$
 \inf_{v\ {\rm continuous}}\frac{\int e^v\,d\xi}{\exp\int v\,d\omega}
 =\exp\int\log(d\xi_{\rm ac}/d\omega)\,d\omega.
$$
Jensen gives the lower bound. For the upper bound truncate minus the log density to $[-N,N]$ and set it to $-N$ on a null support of the singular part. The numerator has limsup at most one by domination by one plus the density on the absolutely continuous part. The denominator tends to the indicated reciprocal, possibly infinity, since the positive part of the log density is integrable. At each fixed $N$ bounded continuous approximations in $L^1(\xi+\omega)$ with the same bounds suffice.

Apply this to $d\xi=x^{3/2}|1+e^{i\theta}|d\nu$. The mean of $\log|1+e^{i\theta}|$ is $\log(1+a)$ under $\omega$, by radial approximation in the Poisson formula (the endpoint logarithm is integrable). Since $\sqrt{x}=(2/5)|1+e^{i\theta}|$, its geometric mean is $1/2$. This proves the upper half of (1).

## 3. Correcting oscillatory differences exactly

We need an inverse step in which only the error must be small. All norms below are on the depth half-line. Fix $0<\gamma<1$. Let $X=L^1(e^{\gamma s}ds)$, using zero extensions below $d$ for potentials and their differences. For convolution factors use finite signed measures on $[0,\infty)$ with the analogous weighted variation norm. Translation by $s\ge0$ multiplies this norm by $e^{\gamma s}$ and convolution is submultiplicative.

**Correction lemma.** Suppose nonnegative seeds $q_L^\pm\in X$ have uniformly bounded norms with uniformly small weighted tails as depth tends to infinity. Let $h_L=q_L^+-q_L^-$. Suppose
$$
 \delta_L=\sup_{u\ge d} e^{\gamma u}\left|\int_u^\infty h_L(v)\,dv\right|\to0.
$$
There are nonnegative $\tilde q_L^\pm=q_L^\pm+o_X(1)$, still supported at depths $\ge d$, such that whenever the corrected inputs are physical,
$$
 Y_n^+(0)-Y_n^-(0)=\int_d^\infty e^{-ns}h_L(s)\,ds,\qquad n=3,5,7,\ldots. \tag{3}
$$
Only sufficiently large $L$ are asserted. The same correction works at every one of these indices.

**Proof.** Write $I_l$ for Lebesgue measure on $[0,l]$ and $\delta_s^{\rm pt}$ for a unit point mass. For a real input $q$ define delay measures
$$
 F_s=\delta_0^{\rm pt}-\int_s^\infty q(v) I_{v-s}*F_v\,dv. \tag{4}
$$
This formula is solved in order of increasing number of factors, starting with the unit mass. The term with $j$ factors is an ordered integral over $s\le v_1\le\cdots\le v_j$, using the convolution of $I_{v_i-v_{i-1}}$, $v_0=s$. Its norm is at most $(\|q\|_X/\gamma)^j/j!$, since $\|I_l\|\le e^{\gamma l}/\gamma$. These series are bounded uniformly in $s$ on bounded sets of inputs and Lipschitz in the inputs there. For the latter statement telescope the product, bound the other factors by $|q|+|\hat q|$, and sum over the positions of the difference, leaving the factorial $(j-1)!$ in the denominator. All integrals of measures may equivalently be evaluated against bounded test functions of compact support. The nonconstant terms have densities.

At Laplace parameter $n$ the transform $F_s(n)$ satisfies
$$
 F_s(n)=1-\int_s^\infty q(v)\frac{1-e^{-n(v-s)}}{n}F_v(n)\,dv .
$$
For physical $q$ it equals $\exp(-\int_s^\infty Y_n(v)\,dv)$. Indeed the latter function tends to one and solves $F''=nF'-qF$ with $F'=Y_n F$ by the Riccati equation, hence satisfies the integral equation by integration. Bounded solutions are unique by the same ordered iteration. Integrability of $Y_n$ is given in Section 2 of the prior note. In particular the surface factor is nonzero. For $F^\pm$ associated to the corrected inputs, integrating the derivative of $e^{-ns}((F^+)'F^--F^+(F^-)')$ gives the Wronskian identity
$$
 (Y_n^+(0)-Y_n^-(0)) F_0^+(n)F_0^-(n)
 =\int e^{-ns}(\tilde q^+-\tilde q^-)(s) F_s^+(n)F_s^-(n)\,ds. \tag{5}
$$

For a trial pair $Q=(q^+,q^-)$ write $D_Q$ for convolution by $F_0^+*F_0^-$ and define
$$
 T_Q h=\int h(s)\,\delta_s^{\rm pt}*F_s^+*F_s^-\,ds=(I+K_Q)h.
$$
Both operators are bounded on $X$ and Lipschitz on bounded input sets by the series estimates. In $K_Q$ every extra delay is nonnegative. We give the two uniform estimates needed for the inverse step.

*First*, $T_Q$ has bounded inverse uniformly for pairs within a small fixed norm distance of the seeds. Split $X$ at a large depth $B_0$. On the tail, the nonconstant terms in (4) have norms at most $\exp(\|q\mathbf1_{[B_0,\infty)}\|_X/\gamma)-1$. By choosing the cutoff large and then the neighborhood small, the tail-to-tail block of $K_Q$ has norm below $1/2$. The tail-to-initial block vanishes. On $[d,B_0]$ the integral kernel of $K_Q$ is supported on output depth at least input depth and is bounded uniformly. Indeed (4) gives a density for $F_s-\delta_0^{\rm pt}$ bounded by $\|q\|_1\sup_v\|F_v\|$ since each interval density is at most one. The product convolution has the same type of bound. The iterated triangular kernel therefore has a norm bound of the form $C^j(B_0-d)^j/j!$ on ordinary $L^1$, equivalent to the weighted norm here. Invert this block by a series and then the tail block. This proves the assertion, including Lipschitz dependence of the inverse by the resolvent identity.

*Second*, on every fixed bounded set of pairs, $(D_Q-T_Q)h_L$ is $o_X(1)$, with Lipschitz constant $o(1)$ in $Q$. To see this put $H(s)=\int_s^\infty h_L$ for $s\ge0$, with the same bound $e^{\gamma s}|H(s)|\le\delta_L$ also below $d$. For $D_Q-I$, expand one or both nonconstant factors by the first integral in (4). Use the quantity
$$
 \delta'_L=\delta_L+\int_0^\infty e^{\gamma s}|H(s)|\,ds\to0. \tag{6}
$$
This follows from the hypotheses: the integral over a compact interval tends to zero and the tail from $b$ is bounded by $\gamma^{-1}\int_b^\infty e^{\gamma s}|h_L(s)|\,ds$. For $w\ge0$ the convolution density is $H(\max(0,w-v))-H(w)$. Thus its weighted norm is at most $(2+1/\gamma)e^{\gamma v}\delta'_L$. 

For $T_Q-I$, expand the same way. In a single nonconstant term the inner kernel at fixed $v$ is
$$
 \int_0^v h_L(s)\,\delta_s^{\rm pt}*I_{v-s}\,ds .
$$
Its density on $[0,v]$ is $H(0)-H(w)$, so its norm is at most $2\delta'_L e^{\gamma v}/\gamma$. In a double term, for fixed $v,w$ integrate over $0\le s\le\min(v,w)$ against the kernel
$$
 J_s=\mathbf1_{[s,v]}*\mathbf1_{[0,w-s]}
$$
(viewed as a density). Its derivative in $s$ is the sum of $-\delta_s^{\rm pt}*I_{w-s}$ and $-\mathbf1_{[s,v]}*\delta_{w-s}^{\rm pt}$ as measures. Integration by parts gives the term $H(0)J_0$ and the integral of $H(s)J'_s$. These identities hold by ordinary differentiation against smooth test functions. The norm of $J_0$ is at most $e^{\gamma(v+w)}/\gamma^2$, and that of $J'_s$ at most $2e^{\gamma(v+w)}/\gamma$. Hence the result has norm at most $C_\gamma e^{\gamma(v+w)}\delta'_L$. The remaining factors in all these formulas are $q(v)F_v$ or products thereof. Integrating their norms and telescoping differences gives the stated smallness and Lipschitz bounds. The identity terms cancel.

Finally, for $z\in X$ set $Q(z)=(q_L^++z_+,q_L^-+z_-)$ with $z_-=\max(-z,0)$. Solve
$$
 z=T_{Q(z)}^{-1}(D_{Q(z)}-T_{Q(z)})h_L .
$$
On the small fixed closed ball from the first step the right side is bounded by $C\delta'_L$ and has Lipschitz constant at most $C'\delta'_L$. For large $L$ it is a contraction into the ball. This gives a correction tending to zero and preserves nonnegativity. Since $T_Q(h_L+z)=D_Q h_L$, (5) proves (3).

## 4. Positive seeds with the right size

It suffices first to treat strictly feasible measures of the form
$$
 d\nu=w(\theta)|B_0(z)|\,d\sigma,\qquad
 z=e^{i\theta},\quad w=\frac{\sqrt{x}}{1-x},
$$
where $B_0$ is a real-coefficient polynomial with no zeros on the closed unit disk and $B_0(0)>0$. Here the subscript distinguishes this polynomial from the physical average $B(s)$. Strict feasibility means $G(\nu)<\log2$. Section 5 proves sufficiency of this class.

Choose a fixed strictly positive even trigonometric polynomial
$U(v)=1+2\sum_{k=1}^m u_k\cos(kv)$ with $u_1$ arbitrarily close to one, for instance a Fejér kernel mixed with a small positive constant while preserving mean one. Put $N=L+2$ and choose the phase $\phi$ by $e^{i\phi}=z^N B_0(z)/|B_0(z)|$. Start with two envelopes
$$
 b_+=|B_0|U(\phi),\qquad b_-=|B_0|U(\phi+\pi).
$$
They are real and even on the circle. Their difference is
$$
 4\sum_{k\ {\rm odd}}u_k\Re\!\left[z^{kN}
 B_0(z)^{(k+1)/2} B_0(1/z)^{-(k-1)/2}\right]. \tag{7}
$$
For $k=1$ only frequencies of absolute value at least $N$ occur. For each fixed odd $k\ge3$ the factor after $z^{kN}$ is analytic on an annulus containing the circle, so its Laurent coefficients decay geometrically in absolute index. Subtract the Fourier projection of $b_+-b_-$ onto $|j|<N$ from $b_+$ only. The subtracted function tends to zero uniformly, so the adjusted functions $\hat b_\pm$ are positive for all sufficiently large $L$.

Let $q_L^\pm(s)\,ds=3w\hat b_\pm\,d\sigma$ under the change of variable. They are densities, since the coordinate map is a smooth bijection with nonzero derivative in the open interval and there are no endpoint atoms. Each $q_L^\pm ds/3$ converges weakly to $\nu$ by the Riemann–Lebesgue lemma. The envelopes are uniformly bounded, so $e^{\gamma s}w\,d\sigma$ gives an integrable majorant up to a constant. Thus weighted tails are uniformly small. On any compact interval the primitives of the difference tend uniformly to zero by absolute continuity of the common dominating integral and pointwise convergence. Together with the tails this gives the hypotheses of Section 3. The corrected inputs have the same weak limits and tight tails. By continuity of $G$ under weak convergence with tight tails and masses bounded strictly below one, they are physical for large $L$.

For the corrected planets write $\Delta$ for the first value minus the second, and $b_\Delta=\hat b_+-\hat b_-$. By (3),
$$
 \Delta Y_{3+2j}(0)/3=\int\frac{x^{j+2}}{1-x} b_\Delta\,d\sigma .
$$
In $\Delta m_j$ we subtract the expression at $j=0$. The remaining multiplier $-\sum_{i=2}^{j+1} x^i$ has degree at most $L+1$ in $\cos\theta$ when $1\le j\le L$. All these data agree exactly.

For the surface difference only the $1/(1-x)$ part of $x^2/(1-x)$ survives, and $1/(1-x)=(5/3)P_a$. On integrating against $P_a$, the first harmonic in (7) contributes $4u_1 a^N B_0(a)$. The retained terms of order $k\ge3$ contribute $o(a^N)$. Indeed after division by $a^N$ the Fourier weights of all retained modes are at most one and tend to zero for each fixed Laurent offset from $kN$ or $-kN$. Apply dominated convergence to the absolutely summable coefficients. We obtain
$$
 \lim 4^L|\Delta p(0)|=\frac5{12}u_1 B_0(a).
$$
In this construction $U$ is fixed while $L$ tends to infinity.

## 5. Matching the upper constant

The geometric mean of $|B_0|$ under $\omega$ equals $B_0(a)$ by harmonicity of the logarithm. Also
$$
 1-x=(16/25)|1-az|^2,\qquad
 P_a=(1-a^2)/|1-az|^2.
$$
Thus the geometric means under $\omega$ of $\sqrt x$, $1-x$, and $P_a$ are respectively $1/2$, $9/16$ and $16/15$. As $f=w|B_0|/P_a$,
$$
 \mathcal E(\nu)=\frac56 B_0(a).
$$
Sending $u_1$ to one proves the lower half of (1) for this trial class.

To justify density, discard any singular part of a feasible measure, which preserves the objective and cannot raise the cost. A zero objective needs no approximation. Otherwise shrink the measure slightly for strict feasibility. Truncate the density relative to $\omega$ above and away from zero, then approximate in $L^1(\omega)$ by positive continuous functions within the same bounds. Masses and log integrals converge in these successive limits by integrability of the log density. Cost is continuous in total variation on masses uniformly below one by the series in Section 1.

For such a positive continuous density $f$ replace $fP_a/w$ by $\min(M,fP_a/w)$, defined by continuity at $\pi$. The resulting measures with this multiplier of $w$ converge in variation and in log integral as $M\to\infty$ since $\log w$ is integrable. The log of each truncated multiplier is continuous. Approximate it uniformly by real cosine polynomials and exponentiate the corresponding analytic polynomials as in Section 2. Taylor approximation sufficiently close on the closed disk preserves nonvanishing there and positivity at zero, since the exponential has a positive minimum modulus on that compact set. This produces the required $B_0$. All approximations after shrinking can preserve strict feasibility. Hence (1) holds.

## 6. A procedure for certified bounds of arbitrary width

Here is one explicit enclosure algorithm for the supremum in (1). It is intended for computability. Its dimension grows with the desired precision. Let $h=\log2$.

Partition $[0,\pi]$ into dyadic intervals, with a consistent endpoint convention. Write $\omega_i$ for their positive weights. For cell masses $v_i\ge0$ Jensen gives
$$
 \mathcal E(\nu)\le E_{\rm grid}(v)=\prod_i(v_i/\omega_i)^{\omega_i}.
$$
This remains true with singular mass included on the right. For an upper bound use a truncated cost $G^-_J(v)$ through order $J$, retaining the mass term exactly. For each higher cycle use the minimum of the kernel on each cell pair, taking zero whenever the last cell occurs in a factor. For finite cells the extremes follow from the largest and smallest depth differences. Minimize each factor separately. This underestimates the cost. Maximize $E_{\rm grid}$ subject to mass $\le h$ and $G^-_J\le h$. For lower bounds set $d\nu=(v_i/\omega_i)d\omega$ on each cell. Use kernel maxima instead, taking one for any factor touching the last cell, and add the series tail $h^{J+1}/((J+1)(1-h))$ to get $G^+_J$ for masses $\le h$. Any such vector with $G^+_J<h$ gives the actual objective $E_{\rm grid}$ as a lower bound.

These bounds converge as mesh tends to zero and $J$ tends to infinity. For the lower bound take a strictly feasible positive continuous density as approximated above. Its cell averages converge uniformly. For each fixed cycle the upper sums converge by uniform continuity away from $\pi$ and the small mass of the tail cells. The series tails are uniformly small. Strict slack accommodates rational approximation.

For the upper bound take successive near-maximizing vectors and their cellwise constant densities relative to $\omega$. Along a subsequence they converge weakly as measures on the compact interval. Discard the possible atom at $\pi$. Every finite collection of cycle integrals localized by continuous cutoffs away from $\pi$ in each variable is bounded in the limit by the relaxed cost bound $h$, by uniform convergence of the cell minima on compact subintervals. The same conclusion follows for the mass term by the cutoff inequality. Hence the remaining measure is feasible. The entropy functional is upper semicontinuous under the original weak convergence by the infimum formula of Section 2 applied to $\xi=\nu$. Discarding the endpoint atom does not change it. This proves convergence of the upper bounds.

For specificity, each finite upper optimization can use interval subdivision of $[0,1]^{\#\text{cells}}$. Reject a box only when a lower bound on mass or cost exceeds $h$. Bound the objective using the upper endpoints of its coordinates. Elementary constants and kernel values can be enclosed to successively higher precision. At fixed grid and $J$, the largest surviving objective upper bound tends to the finite optimum by compactness and continuity, including at zero. For a lower estimate of this finite optimum enumerate positive rational vectors strictly satisfying the relaxed constraints. These suffice by shrinking any optimizer of positive objective and perturbing slightly. This permits certified termination of each finite upper optimization to any designated accuracy. Run finer grids and longer truncations with accuracies tending to zero, in parallel with enumeration of strictly certified physical lower trials. Multiply bounds by $1/2$ and stop when the requested width is reached.
