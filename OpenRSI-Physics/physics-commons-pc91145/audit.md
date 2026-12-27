The main paper is solution.md. The independent check described in these reviews is independent.py. The second review concerns typical.md. Audit hashes refer to inputs before relative links were adjusted.

# Independent review of the refined ice-margin law

**Verdict.** I found no mathematical correction needed to the revised [proof](solution.md). Its result strengthens the global leading law of [submission 10638](https://github.com/OpenRSI-Foundation/physics-commons/issues/10638). The new conclusions identify all inverse-logarithmic orders, the sharp relative scale of the remaining loss and the entire set of subsequential limits at that scale. This report concerns the main manuscript. Any distributional refinement needs its own estimates.

| Local file | SHA-256 |
|---|---|
| proof.md | 95DF96CAAA44AF3A5277FB557BC429E6A2FC57023D48CC72ECB5AA873F324F6E |
| check.py | 6C8C888FC1A14926E0B8149D01C270997ECA79A73F060EC125B43A3F3277499E |
| independent/check.py | 76E7653ED332B77C1A775C5147BAF3AFC3E9CFD19E31B516591A47730DE378CA |

## 1. Scope and chronology

I read [the original question](https://github.com/OpenRSI-Foundation/physics-commons/issues/10150) and the [Zhang–Cui proposal](https://github.com/DelicateNorman/ice-line-resolution/blob/03ec2a445d3d047b6beb6c45f1358c667563a808/proof.md) (ZC, Git blob 1a73f12a0af6a302cebd91f3d2d51ee11f741d5c). The leading constant, the global lower bound and the theorem for compact latitude ranges appear there. ZC §11 already gives $u_*/d=L-\frac12\log L-\frac12\log(3/2)+o(1)$, and §§16–18 already exhibit the phase $(4N+3)u_*$ and the sinusoidal oscillation of the curvature.

I also read Y. Sultan Abylkairov's [earlier proof](https://github.com/sultan11th/physics-commons-research/blob/157dc01b187366a603adfce52c0e15c927683fc8/pc-91145/proof.md) (A, blob 6330395750e1ffc85b0e7ef1ec5327cc54bf60ef), [README](https://github.com/sultan11th/physics-commons-research/blob/157dc01b187366a603adfce52c0e15c927683fc8/pc-91145/README.md) and relevant parts of the [verification script](https://github.com/sultan11th/physics-commons-research/blob/157dc01b187366a603adfce52c0e15c927683fc8/pc-91145/verify.py). A claims the global law and points out relative corrections of order $\log L/L$ and the effect of integral phase steps. The script illustrates the balance using $e^{-2z}=(3/2)d^2z$ and $[3\pi d^3z(z+1/2)]^{-1}$. As $z-y=O(1/L)$, this illustrative expression would shift the coefficient in (2) by $-1/2$ at order $1/L$. A explicitly leaves the next term open. The revised manuscript credits these observations and correctly distinguishes its own quantitative result.

On 2026-12-27 around 11:00 UTC, searches of the repository for “PC-91145”, “ice margins”, “ice-line-resolution” and “10150” found only the question and submission 10638 addressing this model. I checked both issues and their comments. The intake message on submission 10638 concerned availability of the problem in the list. This has no bearing on the mathematical priority of a publicly posted solution. A web search on angular resolution and Legendre truncation in diffusive ice-line models found related work including [North's spectral model](https://courses.washington.edu/pcc587/readings/north1975.pdf). I found no matching refined law in the sources checked. These searches cannot establish absolute priority.

## 2. Global reduction and hypotheses inherited from A

The posted problem includes the odd modes and counts distinct ordered margin pairs. The symmetric two-sector tests in ZC §6 follow by congruence of the full linearization after weighting the margin equations by $S$ and each temperature equation by the reciprocal of its forcing prefactor. The Schur complement has common and antisymmetric eigenvalues proportional to $F_N'$ and the common derivative less the cross term. The angular factor $\cos u$ is positive on the full open range.

I checked the following dependencies of the use of A with arbitrary fixed $\kappa>0$ and $n=2N\ge2\kappa H$.

* In A Lemmas 2–5 the Riccati approximation $p=\sqrt{1+\delta^2/4}-\delta/2+O(d^2\sin^{-2}\alpha)$, $\delta=d\cot\alpha$, has a damping coefficient bounded below on $[d,\pi-d]$. After differentiation it remains bounded below on $[K_0 d,\pi-K_0 d]$, with one additional inverse sine per derivative. Thus the first three derivatives needed in the fold argument have the prescribed orders. The second derivative bound on $[\alpha_0,\pi/8]$ uses $3\cos(\pi/4)/4>1/2$ and errors $O(d^{2/3})$.
* At caps of order $d$, the first angular Fourier kernel in A Lemma 6a has Wronskian $-W/d^2$, giving the plus sign in $BI+d^2B'I'$. The Bessel comparison uses $\cot t\le1/t$ with a decreasing comparison function. The lower slope bound for the positive cap contribution follows with a fixed positive constant depending on $K_1$. In the finite sums, A Lemma 8(d) uses frequencies $\pi+\{0,\pm\alpha\}+\{0,\pm\beta\}$, uniformly away from $2\pi\mathbb Z$ for $\alpha\le\pi/8$. Splitting at $1/\alpha$ and $1/\beta$ gives the stated first derivative bound even for a very small second cap. For the third derivatives in Lemma 8(a,b), bounded partial sums give derivative bounds for the smooth limit by finite differences. This avoids differentiating a divergent tail as an ordinary convergent series.
* In A Proposition 10 the three ranges are compatible since $nd\to\infty$. In the middle range $K$ can be fixed after the continuum comparison with $K_1$. The first range then gains $\log(nd)$ against the fixed error $C_K$. In the last range the relative tail error against $d/\alpha^2$ is $O((\alpha+\alpha^{3/2})/(d^3n^2))=o(1)$.
* In A Proposition 11 Case A the printed bound of $e^{-1/(2d)}$ by $(d^2n^2\alpha_0)^{-1}$ fails for unbounded $n$ at fixed $d$. The replacement $\eta_0=(d^2(2\kappa H)^2\alpha_0)^{-1}$ in the reviewed manuscript dominates both terms uniformly. The resulting $\Delta=O(d^{11/3}L^4)$ gives $R\Delta^2=O(d^5L^8)$ in the odd difference argument. In the notation of A the sum and difference of the square roots of the two positive diagonal derivatives then yield $(A-D)^2\le C\Delta^2 d^{5/3}L^4$, contradictory to $A-D\ge\Delta/4$. Cases B and C use either a fixed latitude separation, a slope difference of order the width of the open belt, or the positive exponential interaction for the narrowest belts. None needs $\kappa>1/(3\pi)$.
* The initial curvature step in A Proposition 12 uses $1/(d^2n\alpha_0)=O(d^{2/3}L^2)$, also valid for all $\kappa>0$. In the remaining latitude range ZC gives a window $O(d^3L^4)$ for the zeros. The local bound on $F_N'-F'$ divided by the continuum slope variation then gives $4N|u-u_*|=O(H/N)$. Two negative-slope crossings of one level force an interior minimum between them. It cannot occur on the strictly convex polar part because the slope at the later crossing is negative. The converse use of two local downward crossings is justified by the positive cross derivative $\sim3dL/8$ of ZC §19 and by the value and fixed-margin spatial derivative estimates of ZC §20. These sign tests are uniform even when $F_N'$ at the crossing is very small.

## 3. Normalization and derivative precision

With angular logarithmic derivatives $R'/R=-1/d+\tan(u)/2+O_{C^2}(d)$ and $B'/B=1/d+\tan(u)/2+O_{C^2}(d)$, the exact quotient in §3 gives
$$
 A=\frac34 s-\frac d4(s'-s\tan(u)/2)+O_{C^2}(d^2).
$$
Since $s'=-\sin u\cos u$, the derivative of the parentheses at zero is $-3/2$. This accounts for the positive $3d/8$. Near $u=dL(1+o(1))$ the errors from $u^3$ and $du^2$ are $o(d^2)$. At the stationary point the curvature quotient in (4) is $2/d+(-2C_0'/d+C_0'')/(2C_0/d-C_0')=2/d+O(dL)$. Its product with $-A'$ has constant term $-3/4$, canceling the $3/4$ from $-A''$. Hence $\mathcal K=3x/2+O(d)$ and $x=y+O(d)$. The normalized amplitude is
$$
 \frac{s(\epsilon)}{\pi d^2\mathcal K\sin(2\epsilon)}
 =\frac{1+O(d/L+\epsilon^2)}{3\pi d^3y^2}.
$$
The error is $o(\epsilon)$, sufficient for the main theorem. The fixed-point map in §1 has derivative $-1/(2y-1)$, uniformly $O(1/L)$ in a neighborhood of width $O(\log L)$ around $L$, so the claimed arbitrary inverse-logarithmic precision follows.

For $j=2k$, the diagonal weight in ZC (16) doubles to $m/(1+d^2\lambda)$, $m=j+1/2$. Using $P'= (\cos u)^{-1/2}(v'+\tan(u)v/2)$ and $Q'=s\cos u P$ gives
$$
 (PQ)'=s(v^2-(v'/m)^2)+O(u/m^2+m^{-3}).
$$
The correction $-1/(8k)$ in $P_{2k}(0)$ is already in $\sqrt{2/(\pi m)}$. Otherwise a relative $O(m^{-1})$ initial error would leave a tail too large for the lattice question. Variation of constants on the short angular interval gives the required relative $O(u/m+m^{-2})$ instead. The leading weighted summand is $s\cos((4k+1)u)/(2\pi d^2(k+1/4)^2)$. Since
$$
 \frac{e^{i(4N+5)u}}{1-e^{4iu}}=\frac{i e^{i(4N+3)u}}{2\sin(2u)},
$$
the first-derivative tail of $F-F_N$ has the negative sine sign. After multiplying $F_N'$ by $4N/\mathcal K$ the sine term is positive with coefficient $\mathcal B/N+o(\epsilon)$. The relative errors $u^2$, $u/(d^2N)$ and $1/(Nu)$ are respectively $O(d^2L^2), O(d^2L^3), O(d^2L)$, all $o(\epsilon)$. For the second derivative the ZC remainder $O(\epsilon)$ suffices because the curvature is compared on the larger scale $\epsilon^{2/3}$. Using the exact $\epsilon$ in the phase is essential.

## 4. Quartic limit and extremal phases

At a necessary critical point, the derivative equations give $q\ge1-O(\epsilon)$. For bounded $A_N$, $1-\cos(\theta+z)=O(\epsilon^{2/3})$ first implies $z=O(\epsilon^{1/3})$, then the principal phase is $O(\epsilon^{1/3})$. Substituting back into the sine equation sharpens it to $O(\epsilon)$. The factors in (8) give first and second derivatives divided by $\epsilon$ and $\epsilon^{2/3}$ respectively. On a compact scaled interval these converge to $t+aw-w^3/6$ and $a-w^2/2$. A limiting minimum requires $|w|\le\sqrt{2a}$ and therefore $|t|\le(2\sqrt2/3)a^{3/2}$. The strict converse needs only persistence of simple level crossings. No equality case is assumed in the construction.

The maximum rounding error in the principal angle is $2\epsilon$. Changing $N$ by $O(1/\epsilon)$ has relative size $O(d^2L)$, negligible on the required scale. This gives $(3/\sqrt2)^{2/3}$ as a uniform upper limit. For realization, $r=\pi/(2\epsilon)$ gives $\mathcal B/(r^3\log r)\to8/(3\pi^4)$. Continuity suffices to choose the inhomogeneous periods in (11). At every sequence with $N/\mathcal B\to1$, the nearest period number satisfies $j\sim C p^2\log p$. The residual phase divided by $\epsilon$ then belongs to $D+4\mathbb Z+o(1)$, whose least absolute value tends to $D$ for $0\le D\le2$. The construction $N=jp$ has the matching phase $D+o(1)$. Strict slack followed by a limit gives both endpoints as well. Finally $A_M-\ell(d)=O(\epsilon^{2/3})$ by the already established two-sided bound. This verifies the denominator in (10).

## 5. Finite checks

I reran the author's check.py with isolated Python and assertions enabled, including all 76 rational moment checks. The independent [check.py](independent.py) in this folder uses Python, SciPy 1.17.1, NumPy and python-flint 0.9.0. From the ice145 folder use `python -B independent/check.py` with these packages on the module path.

The alternative calculation uses $w=x/d$ and the Ferrers [value and derivative at zero](https://dlmf.nist.gov/14.5#i). If $t=\sqrt{d^{-2}-1/4}/2$, then $R_w(0)=-2d|\Gamma(3/4+it)/\Gamma(1/4+it)|^2$. The homogeneous ODE gives $c_{j+2}=(1+d^2j(j+1))c_j/((j+1)(j+2))$ for the Taylor coefficients. The cap integral follows by integrating $R S$ directly from zero. The finite truncation uses the three-term decomposition of $S P_j$ in Legendre polynomials and integrates each by a difference of adjacent degrees. This bypasses the author's flux formula and hypergeometric iteration.

| $d$ | $N$ | $\epsilon$ | $\mathcal K$ | max first derivative error divided by $\epsilon$ in (6) | corresponding second derivative error |
|---:|---:|---:|---:|---:|---:|
| .02 | 1287 | .0642286668 | 4.7947021 | .064757 | .197491 |
| .01 | 7330 | .0380495138 | 5.6993004 | .058010 | .110415 |
| .005 | 43579 | .0220671799 | 6.6172767 | .045033 | .067287 |
| .0025 | 268070 | .0125826260 | 7.5485799 | .026425 | .031713 |

The four rows reproduce the author's diagnostics up to floating point differences. At these and three smaller diffusivities down to $10^{-18}$, using 400 and 560 Taylor coefficients gave agreement to better than $10^{-35}$ in $\epsilon,\mathcal K$. The ratio of the exact continuum balance to $\mathcal B$ differed from one by less than $1.20\epsilon^2$ in these tests. I also solved numerically for the continuum periods in (11) at $p=10^4,10^7,10^{12}$ and $D=0,1,2$. The resulting candidates with slack $a-s_0=1/2$ all passed the strict limiting inequality. These diagnostics test constants and normalization. The analytical estimates supply the limiting result.


# Independent audit of the random-parameter law

I find [typical.md](typical.md), SHA-256 EE38B988A1B0B73D6EBD59A807617916D132A9DFB4B7EB4743DAA63A40B49E5D, mathematically sufficient for its two tail equivalents and convergence in distribution. This is additional to the [main review](audit.md) and uses the same prior results. [Marklof and Strömbergsson, §6](https://annals.math.princeton.edu/wp-content/uploads/annals-v172-n3-p12-p.pdf) study point counts for lattices under random deformation and shear. Here the lattice center, shear and scaling vary together. The Farey calculation establishes the specific statement needed directly.

## 1. Required precision

At this scale the $O(d/L)$ amplitude error and $O(\epsilon)$ curvature error of the main argument alone would be too large. I checked the stronger estimates in the supplement. With $\eta=\rho+1/d-\tan u/2$, the identity $\eta=d(\eta'+\eta^2+V)/2$ gives $\eta=dV/2+O_{C^2}(d^2)$ from the prior $C^3$ estimate. The reflected difference cancels the even $dV/2$, hence $h=\tan u/2+O_{C^2}(d^2)$. Also $1/(2J)=d/4+O_{C^2}(d^3)$. In particular the remainder in $A'$ at $\epsilon$ is $O(\epsilon^3+d\epsilon^2+d^2\epsilon+d^3)=O(\epsilon^3)$. The exponential ratio in $C_0$ differs from one by $O(d\epsilon)$. In the stationary equation division by $-A'\asymp\epsilon$ thus incurs relative $O(\epsilon^2)$. The curvature remainder is $O(\epsilon^3/d)=O(L\epsilon^2)$, verifying (T4).

Expanding $P''Q+2P'Q'+PQ''$, the leading term $4s\cos u\,PP'$ has sign $-4s\sin(2mu)/\pi$. The remaining $P^2$ and $(P')^2/m^2$ contributions have coefficients $O(u)$, so their orders are $O(u/m)$. Variation of constants adds $O(u/m+m^{-2})$ to the leading product. With the weight and geometric sum this yields the (T3) curvature estimate. The first derivative error of the main proof also becomes $O(d^2L^3)$ with (T4). In particular $d^2L^3\mathcal B^{3/5}=O(d^{1/5}L^{9/5})\to0$. This justifies replacing the quartic scaling parameter by $1/W$ with $W=\mathcal B^{3/5}$.

For $\sigma=\partial_d\rho$, the integrating factor is $\cos(u)R(u)^2$ since $\rho'=\tan(u)\rho+d^{-2}-\rho^2$. Its product with $\sigma$ vanishes at the regular pole for each fixed $d$. Locally the integral for $\sigma$ has factor $e^{-2(t-u)/d}$ with relative error $O(d(t-u))$. Integrating this error gives $O(d^3)$ before the prefactor $2d^{-3}$. The exterior integral is exponentially small by monotonicity. Hence $\sigma=d^{-2}+O(1)$ and $\sigma'=O(1/d)$, yielding the quoted estimates for partial derivatives of $J,h,A,C_0$. The leading term in $\partial_d F'$ at the critical point is $(3dL/4)(2L/d)$, giving $\epsilon'\sim L$ and $dr/dd\sim-r/d$. No differentiation of an uncontrolled asymptotic remainder is needed.

## 2. Translation and lattice convergence

The transformation (T6) has linear columns $(-1/Q,-Qr)$ and $(0,Q)$, determinant $-1$. On a bounded set $N=jr-3/4+t/Q$ and the phase is $4\epsilon t/Q=2\pi t/W$. Bounded critical sequences give exactly $|t|\le\sqrt2\,x^{3/2}/(3\pi)$ by the quartic criterion. The strict converse and closed necessary condition suffice because the limiting boundary has area zero. The revised text makes explicit why $M(d)$ is measurable.

The density of $r$ on each unit interval becomes relatively flat by (T5). Put $n=\lfloor Q(m)\rfloor$ on $[m,m+1]$. The determinant-one Farey adjacency rule gives a unique interval per admissible coprime denominator pair, with length $1/(q_1q_2)$. Using $j=-q_i,N=-a_i$ gives precisely the two columns of (T8). Solving for the coefficients of the offset $(J_0/Q,3Q/4)$ gives (T9), including the opposite signs of the two $3/4$ terms.

Discarding denominators below $\eta_0n$ costs $O(\eta_0)$ in total. Away from those ends the Riemann sums after Möbius inversion have uniformly summable majorant $O_{\eta_0}(k^{-2})$. The continuous density normalizes because $\int_0^1-\log(1-X)\,dX/X=\zeta(2)$. Freezing $J_0$ in a Farey interval changes either offset by $O_{\eta_0}(J_0/(m n^3))=o(1)$, since $J_0\asymp m^2\log m$ and $n\asymp m^{4/5}(\log m)^{3/5}$. The Fourier character slope has prefactor $J_0/n\to\infty$. The exceptional denominator ratios lie near one line for each fixed nonconstant character, with limiting mass tending to zero. On the complement the elementary oscillatory integral estimate is uniform over the compact basis domain. Thus the two offsets become jointly uniform and independent of the basis. Small denominators and the two incomplete end intervals can be restored without affecting the limit.

## 3. Invariant measure and void probabilities

The invariant determinant slice in §5 has density $dX\,dY\,dZ/|X|$. This follows by changing the eliminated variable to the determinant, a coordinate preserved by determinant-one multiplications. The positive and negative slope extrema in the right-hand strip exist after discarding horizontal and vertical vectors. In the absence of vertical vectors, the horizontal-coordinate ratio is irrational, so reduction modulo one basis vector reaches the strip at arbitrarily large multiples of either sign. Primitivity of the extrema and the empty-sector test force them to be a basis. Indeed any additional point in a semi-open parallelogram and its reflection in the center have strictly intermediate slopes, and one has horizontal coordinate at most one. This proves the asserted domain up to null sets. Unfolding to a marked first column permits exactly the shifts $w\mapsto w+kv$. The $Y$ interval has length $|X|$, giving the primitive mean coefficient $1/\zeta(2)$, with both signs counted.

Uniform translation yields the factorial second moment $A_s^2$ after summing over all nonzero differences. For the upper tail a centered reduced cell has covering radius $O(1/\ell)$ with $\ell$ the shortest length. A void therefore requires $\ell=O(1/R)$, with at most one primitive pair for large $R$. The main integral counts both signs divided by two. At spacing $1/z$ the probability of no row meeting the connected projection is $(1-zw)_+$. For fixed transverse offset with an interior crossing, the slice contains an interval of positive length, which eventually exceeds the longitudinal spacing $z/R^2$. This is uniform in the unknown companion-column shift. The radial integral is $1/(6w^2)$ and the angular integral of $w^{-2}$ is $3/b$, giving the stated $1/(4b\zeta(2))$. My separate [tail note](tails.md) develops further terms. The present audit of the supplied result does not depend on those refinements.

## 4. Reproduction

I ran `python -B -I typical.py` on the author's script SHA-256 0FEA2E84344B67AF70B37154EC2D35FA052DE0BCE0445529A311C5202F46BCE1. It passed 2,788 exact coordinate tests. The two computed coefficients were 0.1200421755 and 1.0128558601. The largest absolute CDF difference on the seven reported grid points was below .0054 for the two synthetic sampling methods. Those simulations are diagnostic. I independently checked the stronger continuum balance precision for seven diffusivities in [check.py](independent.py), as recorded in the main audit.


## Separate review of tails.md

The reviewer of the main result developed the two refinements in tails.md. The agent that worked on the main result then checked that refinement, including the primitive-direction counting argument and the tip term. The interval from tails.py was reproduced. Numerical integration gave about 0.00438783905 for the small-end constant and 0.93456132338 for the next coefficient at the large end. The latter is consistent with the formula giving about 0.93456132340. Only the interval check and analytic arguments are used for these claims.
