# PC-91095. Independent adversarial review of the proposed logarithmic correction

Reviewed 2026-12-27 from 04:25 UTC. I read latest23/91095.json, reset95/zhang-cui-50e3780/proof.tex and reset95/solution.md (SHA-256 f65bccf28d5f3f21a1dfb4db7b651f2b7ff38ce8251c7afc2f869eb0ef22fe07). I checked the proof directly, without relying on other reviews. This is a mathematical review and limited numerical sanity check. It does not certify priority, formal verification, or acceptance.

**Verdict.** I found no substantive gap in either direction. The two bounds as written imply a limit of 2. The construction retains positivity and meets the support budget for sufficiently large M. The argument estimates the objective at an unnormalized positive mixture before rescaling, which is legitimate because the ratio is homogeneous of degree zero. No attainment theorem is needed.

## Upper bound stress tests

1. **The substitution and norm.** Under $s=1+e^t$, $2s^{-3}ds=A(t)dt$ with $A(z)=2e^z/(1+e^z)^3$. The shifted scale gives $\Re s\ge1$ throughout the contour, sufficient even for the stronger $xe^x dx$ norm. For $t\ge0$ and $c=\cos v>0$, the squared norm is at most
\[
 C e^{-4t}\int_0^\infty x(1+e^t x)^2 e^{-2e^t c x}\,dx
 \le C e^{-6t}c^{-4}.
\]
The exponent is consistent on the nearly vertical imaginary limits. For negative $t$ the spare $e^{-x}$ in the squared norm makes the uniform $O(e^t)$ estimate immediate.

2. **Poles, endpoints and contour shifts.** The right endpoint interval has phase length $50/\pi^2>1$. On the horizontal edges the imaginary part has magnitude at least $10d/\pi^2$, enough for uniform geometric bounds for the cotangent remainders. On a vertical edge the real phase lies within $3/8$ of a half-integer. Thus no poles are crossed besides the stated nodes and all weights are positive. Both the vertical cost and the cost of bringing the constant horizontal terms back to the real axis are $O(D^2e^{-D})$. In particular $e^{-3b_1}\le e^{20}e^{-D}$ with an absolute, possibly large, constant.

3. **The power saved by Fourier analysis.** With $x=e^u$, the map to $L^2(du)$ is multiplication by $xe^{x/2}$. This exactly gives the two displayed coefficients in the manuscript. Both are bounded by $C e^{-D}$ on $[0,b_1]$ since $|m(t)|\le C e^{-D+3t}$ and $|A|\le2 e^{-2t}$. The extra $e^{-x/2}$ is a contraction applied after convolution. The multiplier magnitude equals $|\Gamma(j-i\xi)|e^{-v\xi}$, bounded by $C(1+|\xi|)^{j-1/2}e^{-|\xi|/D}$ also for the worse sign of $\xi$. The largest multiplier is $O(D^{3/2})$ for $j=2$. Multiplying by the coefficient norm $O(\sqrt D e^{-D})$ gives the required power two without a logarithmic loss. The kernel belongs to $L^1$ for each fixed $D$. Its growing $L^1$ norm is not used to estimate the convolution.

4. **Cutting the negative side down to linear size.** On the real mesh $\Theta'$ decreases. The distance to the next node or right half-step endpoint is at least $1/(2\Theta'(t))$ and at most $\pi^2/10$. Bounded logarithmic derivative of $A$ implies the total weight estimate directly by integration over these disjoint intervals. Matching moments through degree $N$ includes the normalized total mass. The vector-valued Taylor argument has radius $3/4$ with $\Re s\ge3/4$, and $|s-3/2|\le1/2$ on the support. Hence $(2/3)^N$ follows also by summing the geometric remainder. The stronger pointwise bound for $e^xg_s$ for $x\le4D$ loses at most $C(1+D)e^D$, harmless for $N=\lceil100D\rceil$.

5. **Small denominators.** The indicated moving unit interval has at least $D/\pi^2-1$ nodes, all of which obey $\Theta'(t)=O(D)$, $e^t x\le1$ and $1+e^t\le2$. It gives a uniform lower bound before and after compression on $[0,4D]$. For the complement use
\[
 (q(x)-q(y))^2/(q(x)q(y))\le q(x)/q(y)+q(y)/q(x).
\]
Thus the small extra atom costs only $e^D$, rather than $e^{2D}$, in this part of the estimate. Its norm cost is $O(e^{-D})$. The integral over the tail has the asserted exponential margin. The support count after compression and the extra atom is at most $D^2/(6\pi^2)+100D+4$, and $C_0>300\pi^2$ indeed absorbs the linear term with an additive constant shift in $D$. The large value of $C_0$ is allowed for this asymptotic assertion.

## Cross-check of the lower bound and scope

- The fixed-target renewal reduction agrees with Zhang and Cui. At the selected $y$ the integrand is exactly $e^{-y}\min(x,y)|f|^2/U$. The estimate for $U$ above $b$ follows from monotonicity and $\eta^2\ll b^2$.
- The transform of $K_0$ and the measure $dt=dx/x$ yield $H(\log s)/s$ in the pairing. Thus the continuous mixture contributes $2e^{-3t}dt$, which fixes the exponent. The quotient is analytic in the closed contour range since $\Re(1-i\zeta)\ge1/2$ and $3-i\zeta\ne0$. For the stated windows the uniform shifts needed for each fixed configuration are valid. Stirling and the elementary strip integral give exactly the three powers used in (4). In particular multiplying the reciprocal square by $1+\xi^2$ at $\lambda=1$ leaves power $-3$.
- Singularities of the real logarithmic loss at finitely many nodes are integrable, so both Jensen applications are valid. The translated unit window first gives $R(u)\gtrsim T-u$ outside the logarithmic end region. The area integrals on the left, middle and right are respectively at most $O(D^{-2})$, $O(D^{-2})$, $O(D^{-4}(1+\log D)^5)$ for the first two terms. The third has an exponential margin. There is no need for a lower bound on the pointwise node density inside the final logarithmic end region.
- At $D^2=6\pi^2 M$ the Jensen exponent $3T/2+\pi^2M/T$ is exactly $D$. Squaring the matched orders $D^2e^{-D}$ gives the stated $2\log M$ correction. Zhang and Cui establish the leading exponent with $O(\log M)$ ambiguity. The present proof treats that ambiguity by different arguments on both sides.

## Limited computational check

An uncompressed quadrature sanity test used Python 3.14.11 and NumPy 2.4.2. Choose the first half-integer phase in each stated endpoint window. For interior integers $n$, take $t_n=(D-\sqrt{D^2-6\pi^2 n})/3$, weights $2\pi^2\exp(t_n-3\log(1+e^{t_n}))/(D-3t_n)$ and evaluate $e^xG_0$ on 41 evenly spaced points of $[0,4D]$. The first direct cubing of $1+e^t$ overflowed for large $D$, so the rerun used numpy.logaddexp for the log. Underflow of exponentially small terms is expected.

| D | All initial nodes | Positive log nodes | Minimum sampled $e^xG_0$ |
|---:|---:|---:|---:|
| 40 | 442 | 20 | 0.9999987707 |
| 100 | 2736 | 162 | 1.0000000000 |
| 500 | 67744 | 4215 | 1.0000000000 |
| 1500 | 608529 | 37989 | 1.0000000000 |

The floating-point data only screen for normalization or denominator errors and cannot resolve the predicted asymptotic excess. I did not implement moment compression, solve the optimization numerically or test all rates. Optional editorial improvements are to state the one-sided spacing inequality above and explicitly display the ratio bound on the complementary region.

# Independent mathematical review of PC-91095

**Finding.** I found no blocking mathematical defect in the argument for the limit **2**. In particular the lower estimate is uniform over finite positive mixtures with no lower bound on the active weights and no compactness assumption on the rates. This is an internal AI review of a proof, with numerical checks of a few identities. It is not a formal verification or an external verdict.

I compared the manuscript (SHA-256 f65bccf28d5f3f21a1dfb4db7b651f2b7ff38ce8251c7afc2f869eb0ef22fe07) with the question in [#9621](https://github.com/OpenRSI-Foundation/physics-commons/issues/9621), the PC-091095 local statement and [Zhang and Cui's pinned source](https://github.com/DelicateNorman/brownian-two-stage-reset/blob/50e37807567bc97ad1cb99c69d40c13227726976/proof.tex). Sections 1–2 of that note give the normalization and the symmetric excess-cost identity. Sections 4–5 give a lower bound through derivative recovery and a Cauchy matrix, which loses powers of the large parameter. Sections 6–8 give the quadratic-phase quadrature with further polynomial losses. The new estimates in the manuscript address both losses.

## Lower bound

**Normalization.** At the selected $y\in[1,2]$ the integrand of (1) equals
$$
 e^{-y}\min(x,y)\frac{|U(x)-e^{-x}|^2}{U(x)} .
$$
This verifies (2) over the full half-line. Rates are redrawn independently after failures, so conditioning on the fixed target before averaging is essential and is done correctly. Since $\eta^2\le D^4e^{-2D}=o(b^2)$ for $b=e^{-D/2}$, integrating $U\le |f|^2/U+2e^{-x}$ against $x$ gives $\int_0^b xU\,dx=O(b^2)$. Each basis function is decreasing, so $U(b)b^2/2\le\int_0^b xU\,dx$. This provides the needed uniform bound above $b$ even if $U(0)$ is very large.

**Transform and inverse.** With $s=e^t$ and $x=e^{-u}$ the convolution reads
$$
 (K_0*v_0)(t)=s\int_0^\infty g_s(x)v_0(-\log x)\,dx.
$$
Thus the zeros at the logarithms of *square roots* of the physical rates annihilate the entire mixture, including rates below one. Against the continuous law the resulting integral is $2\int_0^\infty e^{-3t}H(t)\,dt$. The factor $1/s$ in the first pairing is essential. Absolute convergence follows from the $L^2(dx)$ bound on $h$, by pairing $|h|$ with the single-rate functions and with $e^{-x}$.

At $\zeta=\xi+i\lambda$ the gamma shape is $1+\lambda-i\xi$. Hence the squared reciprocal multiplier has polynomial power $-3-2\lambda$ times $e^{\pi|\xi|}$. The horizontal transform of $e^{\lambda z}H(z)$ at height $v$ is $e^{-v\xi}\widehat H(\xi+i\lambda)$. Integration of its squared modulus with $\tau^p$ gives power $-1-p$ times the same exponential. This yields the required matches at $\lambda=0,-1/2,1$, the last after adding two powers of frequency for the squared $H^1$ norm. The products and both proposed windows are analytic for $|\Im z|<\pi$. For fixed finite node sets it is enough to shift to $|\Im z|=3\pi/4$ to justify the inversion and exponential weighting. Configuration-dependent bounds for those shifts do not enter the quantitative norm estimates, which use only $|\Im z|\le\pi/2$.

The three ranges of the dual norm use, in order, $h(x)=O(x\sqrt{I_2(1)})$ below $b$, $dx/x$ up to one and $dx$ above one. Under $u=-\log x$ the last two measures give precisely the unweighted and $e^{-u/2}$ weighted $L^2$ norms of $v_0$. This verifies (4) with the small factor $b^2$ in the squared bound.

**Local tests and endpoint losses.** For the first window $b^2 e^{2u}\le e^{-D/3}$ over $[0,T]$. Uniform domination of $\int_u^{u+1} k(t-t_j)\,dt$ by $C\operatorname{sech}(u-t_j)$ follows by splitting $|u-t_j|\le2$ and its complement. Thus the local lower bound implies
$$
 C R(u)\ge 3(T-u)-2\log D-O(1).
$$
This forces a linear lower density away from the rightmost $O(\log D)$ interval. No count of well-separated nodes or lower weight assumption enters this step. At $t<0$, $\cosh(t-t_j)\le e^{-t}\cosh t_j$ propagates the bound at zero.

For the second window, on the main interval the two majorants integrate to $O(D^{-2})$ as stated. On $t<0$ the polynomial factor in the squared window is bounded by $C(1+|t|)^4$ and the sigmoid cutoff supplies $e^{12t}$. The remaining exponential factors cost at most $e^{-3t}$ for either of the first two estimates, leaving the prefactors $D^{-3}$ and $D^{-2}$. On the right the loss $D^{-4}(1+\log D)^5$ is negligible. The last weighted integral times $b^2$ has size $O(e^{-D/3})$ by integrating relative to $T$. Thus the square root on the right of (4) is $O(D^{-1})$.

The logarithmic singularities at individual zeros of $B$ are integrable and do not prevent Jensen's inequality. The total loss per distinct node is $\pi^2$, including both halves of the line. Because $\pi^2 M=D^2/6$, the exponent $-3T/2-\pi^2M/T$ is exactly $-D$. The interval length contributes another power of $D$, yielding $\eta\ge cD^2e^{-D}$, and therefore the required $M^2$ in the squared loss.

## Upper bound and final comparison

The substitution $s=1+e^t$ keeps the real part of the complex rate parameter at least one in the strip. On the vertical edges the phase changes in real part by at most $3/8$, keeping the cotangent away from its poles. Factoring $xe^{x/2}$ with $x=e^u$ indeed turns the error norm into $L^2(du)$. On the positive horizontal half the coefficients of the two translated kernels are $O(e^{-D})$. The multiplier modulus is bounded by $C(1+|\xi|)^{j-1/2}e^{-|\xi|/D}$, hence the larger $j=2$ term costs $O(D^{3/2})$ times $O(\sqrt D e^{-D})$. This verifies the crucial $O(D^2e^{-D})$ estimate.

The negative log-node half is compressed on $[1,2]$ by positive moment matching. The ratio of the real half-width to the Taylor radius is $2/3$ and the complex disk has $\Re s\ge3/4$. The pointwise error after multiplication by $e^x$ is still negligible up to $4D$. There the stated unit interval in $t$ contains order $D$ nodes, each contributing at least $c/D$ to $e^xG_0$. The extra small atom at $s=1$ protects the far tail. The complement of the square then costs $O((1+D)^2e^{-3D})$. Finally the constant shift in $D$ absorbs $100D+4$ extra nodes without changing the polynomial power of $M$. This proves the comparison at the scale requested.

## Supplementary checks

On 27 December 2026 I used separate SciPy quadrature on $[-110,5]$ to compare the transform of $K_0$ at $\lambda=-1/2,0,1$ and $\xi=0,1.25,4$ with the stated gamma formula. The largest absolute discrepancy was under $3.2\times10^{-15}$. For $K_{j,v}$ with $j=1,2$, $v=\pm1.25$, $\xi=-3,0,3$ the maximum was under $2.3\times10^{-15}$. Integrating twice the positive-half logarithmic kernel up to 46 differed from $\pi^2$ by under $7.2\times10^{-15}$. These floating-point diagnostics test signs and constants only.

## Author response

The two reviews were performed by separate Codex agents. The spacing inequality and complementary region estimate have been added. The numerical checks do not certify the asymptotic theorem. The estimates are proved in the text.
