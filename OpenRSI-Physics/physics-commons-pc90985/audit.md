# Independent adversarial review of PC-90985

**Verdict.** I found no surviving mathematical or computational defect in the partial theorem for every finite real $R\ge 2$, including the classification of equality for all real signed Borel measures. The interval $1<R<2$ remains unresolved by this argument. This is an AI-assisted review with an exact arithmetic rerun and a separate computation. It carries no formal verification or editorial decision.

## Scope and attribution

The [problem and discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/8851) agree with the catalog entry PC-090985 on the full unsigned mass, all three first moments, the normalization of the kernel and the order of summation and absolute value. The [acceptance comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/8851#issuecomment-8099289734) concerns the problem. The two comments available at review contained no solution.

[Zhang and Cui, fixed proposal](https://github.com/DelicateNorman/zero-dipole/blob/b173f089783e0c4122447ae1d9b35161c53bf461/proof.md) already give the sparse reduction, strict convexity, circle and diameter comparisons (§§3–7), exact optimality with uniqueness for $R\ge4096$ (§11), thin-shell asymptotics (§§12–16) and a square enclosure at $5/2$ (§17). The default-branch and pinned texts had the same blob at review. [Yeates, §§2–3](https://doi.org/10.1093/mnras/stag2221) allows a nonzero vector dipole. The extension relative to these sources is the full comparison and equality classification throughout $2\le R<4096$. The essential change to the diameter argument is a correction that averages to zero for an arbitrary fixed chord. Repository issue searches for “90985”, “PC-090985”, “zero dipole”, “four spots” and “open magnetic flux”, plus web searches on the four-spot conjecture, PFSS and zero dipole, turned up no competing resolution. This search cannot establish global priority.

## Attacks on the proof

1. **Compactness and arbitrary measures.** The probability-pair formulation is compact. If a positive optimum wasted variation, rescaling its signed difference and taking the Jordan parts would increase the objective. With a fixed test sign the linear integrand on the labeled sphere is continuous by uniform continuity of the kernel, even if the sign is discontinuous. The two-sided feasible perturbations decompose any finite optimum into sparse optima. To recover the original measure one may preserve one extra continuous observable at a time. Each resulting finite optimum has the same sign test. This argument avoids assuming every maximizer is extreme.
2. **Full series and degeneracies.** The heat-kernel representation in the proposal applies to the stated multipliers. The positive-time second derivative is strictly positive. Hence the residual sign is determined before the Legendre expansion is split. For three distinct sphere points the plane has positive circle radius, the two endpoints are distinct and the second axis can be oriented so $v>b$. A repeated projected endpoint gives a tangent. The apparent pole at $\cos\theta=0$ is removable since $\sin(2\ell\theta)$ vanishes there. Neither $w=0$ nor $|b|=1$ is needed for an actual distinct triple. The polynomial bounds include the limiting faces. The extensions to $v<b$ have no physical sign interpretation and are used only for bounds.
3. **A false stronger claim.** At $(w,b,v)=(1,-1/2,1)$ and $R=5/2$, the degree-40 ratio $J/J_*$ is approximately $1.40511457076022$. This defeats the pointwise comparison without the correction. For a fixed chord, $x=1-|c|^2$ is independent of the third point, and $c\cdot(\mathbb E_N n-c)=0$ since $c\cdot(p-q)=0$. Thus the signed correction in (3) really cancels, including unequal endpoint weights.
4. **Radius and tail.** Successive normalized multiplier ratios decrease with $R$. The prefix weights telescope to one, including at $R=2$ where the final prefix has weight one. The addition theorem bounds the absolute cosine sum by one. The [classical derivative inequalities, §1, (1) and (3)](https://sat.net.technion.ac.il/files/2021/04/19.pdf) apply to the polynomial variables and separately to the two trigonometric factors. The term linear in $\alpha$ must be differentiated as a product. The second derivative bound follows from $72+16+8\pi<114$. After replacing $\alpha$ by $wb(v-b)$, the coefficient of $b^2$ is bounded by $(57\pi^2/4+56)j^4<220j^4$. The remainder correction has the opposite sign to the derivative at the reference, as required. The tail coefficient is at most $0.001195695$, leaving more than $0.00080430$ of the normalized gap coefficient.
5. **Equality.** Zero geometric gap forces a diameter and perpendicular opposite atoms. Two distinct opposite diameters give strictly different residual signs on an open set by the test direction $n+\lambda p$ in §5. The common mean then fixes both weight splits. Two sparse signed squares optimal for one sign test must have identical nodal great circles, since every regular point of either nodal set sees both signs. The unordered normals recover the two diameters by sum and difference, and the sign fixes polarity. This rules out a mixture of inequivalent maximizing squares.

## Exact arithmetic audit

One discrepancy was corrected during review. The original §3 gave Bernstein degree 82 in $b$ while counting 81 basis functions. The checked code uses degree $3(20)+2(8)+4=80$. The revised §3 now matches the code and $20\cdot21\cdot81\cdot21=714420$ per box. Indeed $\deg_b B_\ell\le3\ell-2$ and the added series error contributes at most 18 degrees, so 76 suffices as a bound on the actual polynomial degree. The revised text also explicitly credits the diameter comparison and prior uniqueness result.

Running `python -B check.py` with Python 3.14.11 and NumPy 2.4.2 reproduced both zero-negative counts and the exact tail bound

$$
\frac{212837829596994207375}{178003502402391750213632}<\frac1{500}.
$$

I also rebuilt the polynomial and Bernstein tests from scratch using Python integers and fractions, without importing the checker. For $n=2j$ and $m=2\ell$ I used the Legendre recurrence and the addition theorem in the form

$$
A_{j\ell}(w)=2\frac{(n-m)!}{(n+m)!}P_n^m(\sqrt{1-w})
                 \int_{-1}^1 P_n^m(z)\,\frac{dz}{2}.
$$

For even $m$, $P_n^m(z)=(1-z^2)^{m/2}P_n^{(m)}(z)$ is polynomial in $z^2$. This gives reversed Bernstein indices for the first factor. I retained the unsimplified angular expression with $(1-v^2)U_{\ell-1}(v)+(v-b)T_\ell(v)$ and used explicit binomial Chebyshev coefficients. On $[-1,1]$ I transformed $v^j$ by summing $(-1)^{j-r}\binom{k}{r}\binom{n-k}{j-r}/\binom nj$ over $r$, with $n$ the Bernstein degree. On each half of the $b$ interval I used $|b|$ with the appropriate parity.

| Bernstein degree in $b$ | Tests per box | Negative | Zero per box | Smallest positive bound, rounded |
|---|---:|---:|---:|---:|
| 80 | 714420 | 0 | 40 | 0.000110169749072417 |
| 82 | 732060 | 0 | 40 | 0.000104828788638614 |

All zeros occur at the final $w,v$ indices and $|b|$ indices 0 or 1 for each prefix. The first-order cancellation at the square accounts for both indices. Separately, implementing the moment method of the proposal's §17 through degree 80 with rational Machin bounds for $\pi$ gave

$$
0.5879506000784183941<W_2<0.5879506000784183942,\qquad
0.3973131612191495193<W_{5/2}<0.3973131612191495194.
$$

These enclosures concern the reference square. The variational comparison is essential for transferring them to the maximum.

## Numerical attempts to falsify the result

* I checked all 20 even degrees on eight triples and both azimuth branches by direct Legendre divided differences, using 24 Gauss nodes in $z$ and 88 per azimuth sign interval. The largest absolute discrepancy from the independent coefficient formulas was below $7.1\times10^{-14}$. The cases included $b=-0.999999$, $w=1/12345$, a near-square configuration and $v-b=10^{-6}$.
* At each of $R=2,5/2,4096$ I tested 512 random five-spot configurations from null vectors of the mass and vector moment matrix, with NumPy seed 90985, plus 72 structured chord–triangle configurations. For the latter the positive endpoints were $(\pm\sqrt{1-\rho^2},0,\rho)$ with equal weights. The negative probability placed $\epsilon$ at the north pole and split the rest equally between $(0,\pm\sqrt{1-u^2},u)$ with $u=(\rho-\epsilon)/(1-\epsilon)$. The smallest $\epsilon$ was $10^{-9}$. The largest observed mass, componentwise moment or variation error was below $4.5\times10^{-16}$.
* I summed degrees 2 through 52, including odd modes, before taking absolute values. A 24-node product rule in $z$ and each of four azimuth sectors was refined to 72 nodes for the six leading cases from each family at each radius. No sample exceeded the square. The closest refined relative gaps were approximately $5\times10^{-10}$. These floating-point tests provide diagnostics only. They do not certify any individual gap.

## Revision record

The manuscript now gives degrees (20,80,20) and 20 times 21 times 81 times 21 coefficients in each box. It explicitly credits the diameter comparison and large-radius uniqueness. The certificate is unchanged.
