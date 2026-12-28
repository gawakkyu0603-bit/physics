# Adversarial review of PC-91099

**Editorial clarification, 28 December 2026.** The [original internal review](https://github.com/gawakkyu0603-bit/physics/blob/a5280e4cb44da85e8197d0e691c4bd645b7265f5/OpenRSI-Physics/physics-commons-pc91099/audit.md#L3) used computability as its criterion for completeness. The [accepted submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/10302) settles only part of the question. The scope statement below has been corrected.

**Assessment of 27 December 2026, edited for scope.** I find the characterization of the sharp constant by terminating two-sided approximation valid for [the stated problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/9645). The accepted result is partial. The proof gives computability and bounds. A high-precision evaluation of the sharp exchange and explicit optimal profiles remain open. The proof includes an upper certificate at each stage, a matching sequence of admissible profiles and a test that must stop at any requested positive rational error. The examples in the question allow other ways of identifying the constant. This assessment is independent of any editorial decision.

I reviewed the candidate argument with access to its proposed conclusion. Below are checks of the proof obligations, a strengthened bound using distance-two correlations, and an independent certified calculation of the explicit trial exchange. Together the latter two give

$$
0.26484921322468<U<0.354680.
$$

The trial's narrow interval applies to that pair alone. I did not run the asymptotic vertex programs to high accuracy. Their sizes may be prohibitive. The argument proves the existence of an optimizer without giving a computation of every coordinate of a particular optimizer.

## The input from Zhang and Cui

The stored issue body matched the live issue, and the local TeX source matched the [pinned manuscript](https://github.com/DelicateNorman/giant-atom-exchange/blob/49a59c8a16fa0bab612f58e53adee6ebb941c151/proof.tex) after normalizing line endings. I read the complete manuscript and checked the following dependencies.

- **Physical normalization.** At the carrier the sine kernel is $(-1)^{j+k}$ for $j\le k$ and its negative for $j>k$. A zero of order $m$ of the amplitude at $-1$ gives order $2m$ of its squared modulus since the phase parametrization has nonzero derivative. Vanishing alternating power moments through degree $m-1$ is equivalent to that polynomial condition. The weak-coupling approximation is taken for each finite geometry.
- **Local limits and long separations, pp. 3–4.** The leading coefficient of the difference operator on degree $k$ is $k(k+1)$. After the alternating sign change the local symbol is $4t(1-t)\cos^2(\theta/2)$, which is below $1/4$ on the open gap. At the two gap endpoints continuity of the transform is essential. The inverse on the high-degree subspace bounds the squared norm of the alternating partial sums by $(N+1)^2/[4m(m+1)]$ times the squared array norm. Thus omitting the part with $q_k<\epsilon$ costs $O(\sqrt\epsilon)$ uniformly. This step handles the original nondecaying kernel.
- **Converse, pp. 5–7.** Narrowing the band uses vanishing at both endpoints in the algebra of absolutely summable Fourier coefficients. Convolution of the negative part with a nonnegative kernel taking value one at zero repairs positivity. For the resulting strict margin the half-phase projection has exponentially small weighted error because $\sin^2(\beta'/4)<1/4$. The square of this projection recovers the full phase. For the interior correction the binomially tilted unit vector at its mode gives $B_jW_d(j)\ge1/[4(N+1)]$. For the exterior, successive multiplications by $(2j-N)/N$ stay in the range of the recurrence bound until the last step. The ratio of the growth bound to the exterior threshold is strictly below one. Hence the correction has exponentially small mass even after division by $B_m$. Its degree is at most $2\lfloor N/4\rfloor\le m$, so multiplying by a moment monomial of degree below $m$ stays below degree $N$. This preserves every required finite moment. A diagonal choice of shrinking margins, or first fixing an approximation tolerance, works simultaneously for both profiles.
- **Diagonal bound, pp. 8–10.** The residue restrictions, Parseval identity and peak-deficit argument give $C_0=(4-2A)/9$, where $A=3\sqrt3/(2\pi)$. I checked the order of the numerical cutoffs. With $h(d)=2d/3-2d^2$, $3h(0.043)$ and $2h(0.07)$ both exceed $1/3-C_0$. Thus the range $t<2/15$ required for the concavity step is available before that step is applied. The separation contradiction still has positive margin at $t=0.084$, and $4t<4/3-A$ throughout this range. The explicit profile $p^{(0)}$ is the adjacent-peak case.

## What the finite programs establish

I tried to break the argument at the frequency endpoints, at vanishing local masses, and by separating the two maximizing sequences.

1. **Kernel replacement.** With $P(\theta)=\sum_jp_j e^{ij\theta}$, the sign sum over $j$ satisfies $r_k+r_{k-1}=2p_k$ and vanishes at both infinities. Multiplication by $2/(1+e^{i\theta})$ on the band solves the same recurrence. The extraneous alternating homogeneous solution cannot decay. This verifies the orientation $c_{k-j}$, including the asymmetric one-site offset. Integration by parts on the closed band gives $|c_d|\le4/|d|$ for $d\ne0$. The $K$ tests enforce the entire closed gap in the limit by Fourier uniqueness followed by continuity.
2. **Inner approximation.** The lift is linear and nonnegative. The periodic tent has height $N$ and mean one. Its Fourier coefficients are the stated squared sinc values, so finite Fourier inversion gives the piecewise linear interpolant. Since $3$ divides $N$, the endpoints of the gap are sampled. Periodizing a fixed probability and lifting it gives coordinate convergence with no loss of mass, hence norm convergence. The finite polytope is nonempty because the uniform distribution is feasible. Real algebraic vertex enumeration, interval evaluation of finitely many coefficients and the missing-mass bound all terminate at fixed precision. An exact tie test between transcendental exchange values is unnecessary.
3. **Outer certificates.** Restriction to $[-4N,4N]$ costs at most $1/(2N)$ in each central $K$ test. The rational approximation adds at most $1/(4N)$. Clearing the denominator gives a separately affine inequality of each sign, including the zero-denominator case. Summing all translated versions uses total denominator $2D$. The short-shift plateau overlap and the far-field kernel decay cover all separations. Thus $H_N$ really is an upper bound for each $N$.
4. **Escape of mass.** The normalized numerator is bounded by $4\min(X,Y)$ for the true kernel. If the limiting masses are positive, mark only large entries of the weighted first profile. Every fixed offset from a mark is eventually inside the test range because $N+\sqrt N+O(1)<2N$. The Lipschitz taper becomes constant at fixed offsets. Tails of the gap tests vanish uniformly as their radius grows. For the uncovered first indices, each second index sees at most $2(2M+1)\epsilon+4/M$ in absolute value. This bound allows $\epsilon\downarrow0$ before $M\to\infty$. It rules out both many small peaks and widely split unpaired masses. Dividing the remaining bound by the limiting denominator leaves the factor $2X_*Y_* /(X_*+Y_*)\le1$.
5. **Attainment and stopping.** Recentering at a largest atom prevents the first local mass $a$ from being zero, by the same near/far estimate. If the second local mass is $b$, all separated groups together contribute at most $U(1-a)(1-b)$. The inequality $1\le ab+(1-a)(1-b)$ reduces to $a(1-b)+b(1-a)\le0$. Hence $a=b=1$. Both centered sequences converge in norm on the selected subsequence. Nested coordinate minima on the compact limit set specify an optimizer once the underlying interval routine has been fixed. The value of $U$ is computable regardless of how these minima are selected. The separate finite physical search uses rational vertices and a strict rational threshold below $U$, so the prior limit theorem ensures eventual success with exact moment conditions.

A known rate for the original physical maxima is unnecessary. The decisive extra information is a computable upper sequence converging to the same value as the inner sequence. Taking running minima and maxima gives an observable stopping condition.

## Upper bound with a second neighbor

For a band-limited probability let $s=\sum_jp_j^2$, $v=\sum_jp_jp_{j+1}$ and $z=\sum_jp_jp_{j+2}$. Each class modulo three has mass $1/3$, giving unordered cross-class mass $1/3$. Off the diagonal the same-class kernel vanishes. The neighboring kernel is $-A$ and every other cross-class kernel is at least $-A/4$. This proves the proposed chord bound $0.368432179$ by the argument in the candidate manuscript.

Keeping the exact value $K(2)=A/2$ gives more. Since $\sum_{i,j}p_i p_jK(i-j)=0$,

$$
s\le 2A\left[v+\frac{1/3-v-z}{4}-\frac z2\right],
\qquad v-z\ge\frac{2s}{3A}-\frac19 .
$$

Put $x=\cos\theta$ and $y=\sqrt{2/(1+x)}$. On the band $1\le y\le2$. Substitution gives

$$
\frac{5/3-2x/3-y}{(1-x)(x+1/2)}
=\frac{y^2(3y+2)}{3(y+1)(y+2)}\ge\frac5{18}.
$$

The right side before the inequality is increasing, as seen by factoring out $y/(y+1)$ and $y/(y+2)$. At the endpoints use continuity. Since $(1-x)(x+1/2)=(\cos\theta-\cos2\theta)/2$, integration against $|P|^2d\theta/(2\pi)$ yields

$$
\int_{-\beta}^{\beta}\sec(\theta/2)|P|^2\frac{d\theta}{2\pi}
\le\frac53s-\frac{29}{36}(v-z)-\frac23z
\le\left(\frac53-\frac{29}{54A}\right)C_0+\frac{29}{324}
<0.354680 .
$$

The coefficient of $C_0$ is positive. Weighted Cauchy–Schwarz therefore gives this same universal upper bound for the absolute exchange.

## Independent evaluation of the explicit lower pair

Write $B_k=|\binom{2/3}{k}|$. The alternating signs and monotone convergence give $\sum_{k\ge1}B_k=1$. Thus the definition of $a$ gives exactly unit total mass, and the series defining $f$ and its derivative are absolutely convergent on the closed unit disk. In particular $f(-1)=1/3$. For $|\tau|<\pi/3$, $1+e^{3i\tau}=2\cos(3\tau/2)e^{3i\tau/2}$ has the required principal argument. The differential equation makes the derivative of $e^{-i\tau}f(e^{3i\tau})$ purely imaginary. At $\tau=\pm\pi/3$ its real part equals $1/6$. This proves the whole closed gap for $Q$.

I ran `python -B check.py` with Python 3.14.11. The integer recurrence correctly uses $B_k/B_{k-1}=|3k-5|/(3k)$ with $B_0=1$. Rounding down the partial sum and dividing its complementary mass by $3n+2$ safely bounds the remaining normalization contribution. The signed sum includes the correction for a potentially nonzero alternating total after truncation. The run at $n=50000$ enclosed the trial exchange in $[0.264847987,0.264850440]$.

Here is an independent computation without a lattice cutoff. On $0<t<\beta=2\pi/3$,

$$
Q(t)=\frac13+2\Re[e^{-it}f(-e^{3it})],\qquad
-Q'(t)=\sqrt3\,a[2\sin(3t/2)]^{2/3}.
$$

Indeed the principal argument of $1-e^{3it}$ is $3t/2-\pi/2$. Since $Q(0)=1$ and $Q(\beta)=0$, the derivative density $\rho=-Q'$ has integral one. Its normalizing integral gives

$$
a^{-1}=\sqrt3\,2^{2/3}\frac23\,\mathrm B(5/6,1/2).
$$

For $p^{(0)}$ the reconstruction on page 12 of Zhang and Cui simplifies to $2P(t)/(1+e^{it})=1-\tan(t/2)/\sqrt3$. Integrating against $Q(t)$ and interchanging the two integrals, symmetry of $\rho$ about $\pi/3$ gives

$$
J=\frac13+\frac{2}{\pi\sqrt3}\,\mathbb E_\rho[\log\cos(t/2)].
$$

Set $C_n=\mathbb E_\rho[\cos(nt)]$ here, with $C_0=1$ in this recurrence only. Integrating the derivative of $\sin(3t/2)\rho(t)e^{i(n+3/2)t}$ gives

$$
(n+4)C_{n+3}=(n-1)C_n .
$$

Fourier inversion and integration by parts give $\mathbb E_\rho[\sin(nt)]=\pi n q_n$. Symmetry then gives $C_1=\pi a/\sqrt3$ and $C_2=-2C_1/3$. The uniformly convergent expansion on $0\le t\le\beta$ is

$$
\log\cos(t/2)=-\log2+\sum_{n\ge1}(-1)^{n-1}\frac{\cos(nt)}n .
$$

Uniformity follows by Dirichlet's test since $|1+e^{it}|\ge1$. Beyond $C_1$ its residue class vanishes. For each other residue class the expectation terms alternate with decreasing magnitudes, so each tail is bounded by its first omitted term. At cutoff $90000$ the combined error in $J$ is below $4.65\cdot10^{-14}$. The following code, run with Python 3.14.11 and `python-flint` 0.9.0, uses real ball arithmetic for the remaining operations.

```python
import flint
from flint import arb as B, ctx
ctx.prec = 140
print(flint.__version__)
pi = B.pi()
r = B(3).sqrt()
mass = B(2)**(B(2)/3) * B(2)/3 * (B(5)/6).gamma() * pi.sqrt() / (B(4)/3).gamma()
a = 1/(r*mass)
z = pi*a/r
total = z - B(2).log()
error = B(0)
for first, coeff in ((2, -2*z/3), (3, -B(1)/4)):
    n = first
    while n <= 90000:
        total += (-1)**(n-1)*coeff/n
        coeff = coeff*(n-1)/(n+4)
        n += 3
    error += abs(coeff)/n
trial = B(1)/3 + 2*total/(pi*r)
radius = 2*error/(pi*r)
print(a, trial, radius)
print(trial-radius, trial+radius)
A = 3*r/(2*pi)
C = (4-2*A)/9
print(C, (B(5)/3-4/(9*A))*C+B(2)/27)
tighter = (B(5)/3-29/(54*A))*C+B(29)/324
print(tighter)
assert tighter < B("0.354680")
assert trial-radius > B("0.26484921322468")
assert trial+radius < B("0.26484921322478")
```

## Overlap search and limits of the review

In the Physics Commons GitHub repository, searches for `PC-91099`, `giant-atom-exchange`, `giant atoms` and `0.2641508` returned only the proposal. The padded form `PC-091099` returned no result. Searching the three quoted terms `high-order`, `decay` and `exchange` together also found unrelated questions. The two comments on the proposal covered intake and acceptance.

Web and arXiv searches used these identifiers and terms including giant atoms, braided exchange, high-order decay zeros, finite-pulse interference, positive-definite functions, Turán problems and concentration of band-limited sequences. [Kockum, Johansson and Nori](https://arxiv.org/pdf/1711.08863) and [Kannan et al.](https://arxiv.org/pdf/1912.12233) establish the interaction mechanism and experimental geometry. I checked relevant passages of those papers. The abstracts of [Li et al.](https://arxiv.org/abs/2609.21560) and [Zhou et al.](https://arxiv.org/abs/2611.22358) address scattering zeros and finite-pulse transmission, respectively. [The classical Turán extremal problem](https://arxiv.org/abs/math/0312218) concerns an integral of a supported positive-definite function. The present bilinear exchange has a frequency-dependent complex multiplier and two independently chosen profiles. I found no duplicate solution among the results examined. This search does not establish worldwide priority.

## Response for this edition

The solution incorporates the distance-two improvement. It expressly fixes a deterministic interval procedure and distinguishes a uniquely specified optimizer from computable coordinates. The standard-library check verifies the weaker lower bound quoted in the solution. The optional integral check above yields a narrower bracket for the trial pair.
