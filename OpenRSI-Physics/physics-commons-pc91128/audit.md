The reviewed proof.md is distributed as solution.md with the same SHA-256. The translated competitors in Section 4 are for the unrestricted problem. The fixed disk uses the separate argument in Section 6.

# Independent audit of the critical-area coefficient, PC-91128

2026-12-27, 07:37–07:41 UTC. I checked [Issue 9905](https://github.com/OpenRSI-Foundation/physics-commons/issues/9905), the [pinned proposal](https://github.com/DelicateNorman/fault-ellipse/blob/56693b26687e34f37344e300f747c2d591b60dc4/proof.md) and Sections 1–7 of `proof.md` at SHA-256 `358571329E0744448E8BC4021A2ACF00090C13CBEB0BE3C27B0C708B5F0B5E1F`. The local proposal matched the pinned text after newline and outer whitespace normalization.

**Verdict.** No mandatory correction found. The comparison uses scalar slip levels and does not require a boundary expansion of arbitrary open sets. The two-sided characterization is effective in the sense requested by the question. I did not evaluate the limiting constant numerically.

## 1. Reduction and normalization

The angular convolution with $|\cos|/4$ maps $c_2,c_4$ to $c_2/3,-c_4/15$. The determinant-one stretch in the proposal leaves a fourth harmonic $-15e^2 c_4/4$ after mean normalization. The convex bound on the isotropic deficit makes an $O(e^3)$ residual in the kernel contribute only $O(e^5)$ to each normalized deficit. Squaring the stiffness ratio therefore gives exactly $225/(8\lambda)$ multiplying the difference of the two unnormalized second coefficients.

The proposal's ellipse Hessian margin admits a second check. Write $w=\sqrt{1-r^2}$ and $a_*^2=(\int u)^2/\pi$. The trial $w$ gives $\lambda\le2\pi/3$ from the [Dyda–Kuznetsov–Kwaśnicki identity, Theorem 3](https://arxiv.org/pdf/1509.08529). In the radial expansion of the proposal's Section 7, the constant polynomial component has squared weighted norm $(\int u)^2/\int w=3a_*^2/2$, while the total weighted squared norm is at least one. Hence $\lambda\ge\mu_{01}-(\mu_{01}-\mu_{00})3a_*^2/2$ and $a_*^2\ge22/45$. The lower Hessian coefficient on the proposal's page 10 is at least
$$
 \frac34-\frac{(2/3)(23/45)}{2(15/16-2/3)}>0 .
$$
Together with quarter-turn symmetry, isotropic strictness and divergence in thin strips this verifies the disk comparison for all ellipse orientations and eccentricities.

## 2. Positive scale deficits and second variation

Level areas of the kernel give the factor $h_t$ in the squared length of the rearranged Gaussian. I obtain $h_t^{3/2}=1-t^2/12+O(t^4)$. The Mellin integral of $e^{-|z|^2/\rho^2}$ with weight $\rho^{-4}d\rho$ is $\sqrt\pi/(4|z|^3)$. The cross term is doubled on expanding the square. These two factors give $C_0=2/\pi^{3/2}$. At each scale the nonnegative difference is a Riesz rearrangement deficit. Subtracting divergent separate cross integrals after integration in scale would be invalid. The manuscript avoids this by comparing before scale integration.

For smooth transports, the square-difference representation can be applied even to each pair of level indicators. Their nesting means the product of their two differences is nonnegative. Integrating over both levels gives exactly $(u(x)-u(y))^2$. Volume preservation makes both marginal kernel integrals independent of $x,y$ after pullback. Thus derivatives through second order are dominated by an integrable multiple of the isotropic energy density after scale integration. In particular $C_0\int d_{rs}=\lambda/12$ including all measures of (4).

In the radial area coordinate, the derivative of the disk potential is $-s g_1/r$ at zero area offset. This yields the $\pi rs g_1/2$ diagonal term. The double boundary integral of the product of fourth cosines is $\pi g_4$, yielding the cross term with negative sign. Rotation and reflection force only the fourth cosine through $P$. For every other mean-zero mode the pair form is nonnegative, including the common translation mode where equality can occur. This projection can therefore be made before exhausting the boxes. It requires no lower bound on $g_1-g_4$ uniform in all scales.

## 3. Arbitrary domains, translations and the lower limit

* The ground state is bounded by the whole-space potential using the homogeneous energy comparison and $H^{1/2}\subset L^4$. [Ros-Oton and Serra, Corollary 1.6](https://arxiv.org/abs/1207.5985) gives the stated interior derivative estimate at distance $\rho$ by taking Hölder exponent one in their convention. The positive boundary quotient gives dyadic masses. Strict interior radial decrease follows from odd reflection of $-\partial_1u$. At a zero in the right half-plane the paired kernel has strictly negative integral because the right-half derivative is nonnegative and positive on a set of positive measure. The derivative is globally integrable and the eigenfunction has zero exterior trace, so there is no boundary measure in this differentiation.
* The comparison $2H_t-H_{2t}=H_0$ bounds the integrated isotropic deficit by $O(t^2)$ for unrestricted near-minimizers. Rearrangements belong to the disk form domain, and the disk gap gives strong $L^2$ convergence. Compact interior level intervals therefore have radii uniformly in a positive compact interval with uniform convergence to the limiting level radii.
* In [Christ, Theorem 1](https://arxiv.org/abs/1706.02007), lengths are proportional to the square roots of areas and the center relation is $v_3=v_1+v_2$. On a compact radius range $[m,M]$, choosing $|l-\max(r,s)|<m/4$ gives a positive uniform margin in every strict triangle inequality and in the minimum-to-maximum ratio. The Gaussian layer weight is bounded below on these windows for $1\le\rho\le2$. For the triple $(U,-V,B_l)$, reflection in $v_3$ takes $B_l$ to $2v_3+B_l$. If the third ellipse is within $\eta$ in symmetric difference of $B_l$, those two balls are within $2\eta$. For these radii translated-ball difference is comparable to $\min(|v_3|,1)$ uniformly. Thus $|v_3|=O(\eta)$ at small errors. Recentering and area-ratio scaling transfer the common linear distortion bound to the other two ellipses. Negating the second member leaves the two centers $v_1,-v_2$ separated by $|v_3|$. This is why the bound is on a common translation.
* More explicitly, let $D_{\alpha\beta}$ be the infimum of the sum of the two fitting errors over a common center. On a reference interval choose $\alpha_*$ with $\int D_{\alpha_*\beta}^2\,d\beta=O(t^2)$ and fit this level at a center $z_*$ with error $O(|t|)$. This is possible by averaging the pair estimate. For any other pair center, the translated-ball comparison first at $\alpha_*$ and then at $\beta$ bounds the fit at $\beta$ using $z_*$ by $C(D_{\alpha_*\beta}+|t|)$. For an enlarged interval use pairs with one level in the reference interval and average its already controlled error. This uses a single center for each $t$ and all compact intervals in the exhaustion. No measurability of a family of chosen pair centers is needed, as the infimum can be taken over rational centers.
* In (7) the linear potential loss controls the radial distance truncated at one, uniformly on compact boxes. The product error is bounded by $(\int_I\|F_\alpha\|_1\,d\alpha)^2=O(t^2)$. With shell width $\sqrt{|t|}$, the discarded total mass is $O(|t|^{3/2})$. Its interaction with the entire signed error costs $O(|t|^{5/2})$ and its first-order angular forcing costs the same. Thus both disappear at second order. For positive and negative masses per angle $m_+,m_-$ on opposite sides of a circle, the area-coordinate moment is at least $(m_+^2+m_-^2)/2\ge(m_+-m_-)^2/2$. This gives both weak compactness and the sharp diagonal lower bound, even for holes and disconnected shells.
* The projected product kernel converges uniformly on compact boxes, even where the two points coincide. Integration in the compact scale range leaves a Hilbert–Schmidt operator, so its quadratic pairing converges under weak convergence. Diagonal terms use lower semicontinuity. The limiting angular mean vanishes by the discarded-mass estimate and equality of areas. A diagonal subsequence in levels suffices because the extracted shell functions are independent of scale. Nonnegativity holds for the original deficits and separately for the projected second variation. Exhaustion therefore gives the claimed lower bound on the full half-line of scales. The fixed-disk problem is handled by the resolvent at the end of Section 6, avoiding any artificial translation of its boundary.

## 4. Recovery, density and numerical characterization

Near $r=0$, the comparable-radius difference kernel is at most $C/(s|r-s|^2)$. Together with $d\nu\le Cr^2dr$ this gives $O(\delta^3)$ for the squared cutoff derivative term, and the separated radii cost $O(\delta^3(1+|\log\delta|))$. At the outer edge the mass of each dyadic shell is comparable to $2^{-j/2}$. The lower kernel bound on same and adjacent shells yields the series in Section 6. Multiplication by $2^{j/2}$ turns summation of the increments into convolution with $2^{-k/2}$. The resulting weighted square-integrability of the remainder gives precisely the majorant for the edge cutoff. The inner bound $O(\delta^{-3/2})$ for $x\le4\delta$ and the outer bound $O(\sqrt\delta/x^2)$ for $x>4\delta$ are both controlled by $C x^{-3/2}$ near the edge. Consequently the truncation and subsequent mollification justify the smooth divergence-free recovery. For interior displacements the fourth cosine tests arise by dividing by the strictly nonzero $-u'$ on an annulus. Their form density gives $M_0=\lambda(1/12-\chi)$ with the proposal's normalization.

For Section 7, the weighted polynomial trials are a graph core because their images are dense and the sector inverse is bounded. Residual estimates and annular averages compute the required interior measures. The sector-four forcing is given by the proposal's order-changing Hankel identity via the interior input, with a controlled $L^2$ error. For each compact box, $J\ge q/2-d_{rs}$ gives the stated bound $2D/(mV)$ on the squared norm of a minimizer. Integrating the coefficient errors uses $(a-b)^2\le2(a^2+b^2)$ and $|a|+|b|\le1+(a^2+b^2)/2$, giving the stated factor $2V^2+7V\|a\|_2^2$. Jensen cell averaging is valid for the full quadratic on each product cell. Weak compactness on an exhaustion recovers the unrestricted cost. For the upper approximation the radial second coefficient is bounded by $9\|DX\|_\infty^2+1.5\|DY\|_\infty$ relative to the singular kernel, and angular cross terms cost at most $7\|DX\|_\infty$. The chosen larger constant suffices. Subtracting the included positive isotropic integral from the known trial energy then controls both omitted tails and the singular diagonal. The stopping criterion needs no explicit regularity constants.

## 5. Independent scale-level diagnostic

As a check on (3) I used the exactly area-preserving polar radii $\sqrt{r^2+2tra\cos4\theta}$ and $\sqrt{s^2+2tsb\cos4\theta}$. I computed the Gaussian deficits directly with 26 Gauss–Legendre nodes in squared radius and 84 equispaced angles per disk. For $D(h)$ the average of the positive- and negative-step deficits divided by $h^2$, the second column below uses (3) and the third uses $(4D(0.001)-D(0.002))/3$.

| $(r,s,\rho,a,b)$ | Formula | Differenced deficit |
| --- | ---: | ---: |
| $(0.8,0.42,0.62,1.3,-0.4)$ | 0.80426651 | 0.80426426 |
| $(0.6,0.92,0.23,-0.4,-0.47)$ | 0.01345502 | 0.01345293 |
| $(0.44,0.80,1,0.2,0.15)$ | 0.05690043 | 0.05690038 |

These quadratures are diagnostics of signs and angular factors. The arbitrary-domain comparison and effective characterization rely on the analytic arguments.


# Independent review of the density and computability arguments for PC-91128

Reviewed 2026-12-27 UTC. Target [proof.md](solution.md), SHA-256 `358571329E0744448E8BC4021A2ACF00090C13CBEB0BE3C27B0C708B5F0B5E1F`. I compared the [problem statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/9905), the [pinned analytical reduction](https://github.com/DelicateNorman/fault-ellipse/blob/56693b26687e34f37344e300f747c2d591b60dc4/proof.md) and the cited regularity and stability hypotheses.

**Finding.** I found no blocking error. The endpoint density argument works with dyadic mass lower bounds alone. The stopping procedure gives effective enclosures for the limiting coefficient. I did not run a large-scale computation of that coefficient or a formal verification.

## 1. Level-set lower bound and conventions

The original kernel has a fourth harmonic after the determinant-one stretch. The pinned mean-normalized comparison gives $t=-15e^2/4$ with an energy-difference error $O(e^5)$. Thus the factor $2(15/4)^2/\lambda=225/(8\lambda)$ in (1) is correct. The square-difference normalization, Gaussian scale integral $\sqrt\pi/4$, and factor two in the cross term give $C_0=2/\pi^{3/2}$. The circular mean $h_t$ has second-order coefficient $-1/18$, so $h_t^{3/2}$ has coefficient $-1/12$.

For a circle with signed radius displacement $a\cos(4\theta)$ the radial area coordinate gives angular mass $r a\cos(4\theta)$ to first order. The normal derivative of the radial potential is $-s g_1$. The resulting diagonal term is $\pi rs g_1 a^2/2$, and the mixed term is $-\pi rs g_4ab$. This recovers both factors and signs in (3). The comparison for arbitrary amplitudes gives $|\text{linear part}|\le2\sqrt{d_{rs}q}$ by considering the discriminant. In particular $J\ge q/2-d_{rs}$. The smooth-flow extraction uses a domination of the integrated absolute product of nested level differences by the isotropic energy. A direct bound on the absolute value of each individual uncombined double integral would have failed at small scale.

In [Christ, Definition 1 and Theorem 1](https://arxiv.org/abs/1706.02007), the translation relation is $v_3=v_1+v_2$. Thus the triple $U,-V,B_l$ has a common center for $U,V$ up to the error in the third set. The positive window about $\max(r,s)$ is uniformly strictly admissible on every interior box. If the third approximating ellipse differs in area from its disk by $\eta$ in symmetric difference, reflection through its center compares the disk with its translate by twice the offset at cost $2\eta$. This indeed controls the offset for small $\eta$, then the other two centered shapes by dilation. The reference-level argument gives one translation per competitor throughout the compact exhaustion.

On compact levels the discarded shell mass integrates to $O(t^2/\eta_t)$ while the total error mass integrates to $O(|t|)$. Consequently errors in the two-shell product after division by $t^2$ are $O(|t|/\eta_t)$ plus a vanishing modulus of kernel continuity. A single shell against the first perturbation has the same discarded error rate. Since the angular first absolute moment on each side is at least half that side's mass squared, their sum controls half the **signed** mass squared as used in the lower bound. The compact kernel yields a weakly continuous mixed term and the diagonal terms are weakly lower semicontinuous. Restricting the defect first and then exhausting is valid by its sign. This part does not require boundary regularity of competitors.

## 2. Density and the outer endpoint

For [Ros-Oton and Serra, Theorem 1.2 and Corollary 1.6(a)](https://arxiv.org/abs/1207.5985), the disk satisfies the domain hypothesis and the right side $\lambda u$ comes from a Lipschitz nonlinearity. The ground-state bound used before those results follows from $H^{1/2}\subset L^4$ and the Riesz potential with kernel proportional to $|x|^{-1}$. The comparison can be made in the homogeneous form, testing against a compactly supported positive part. There is no need to assert global square integrability of the whole-space potential. The weighted derivative bound follows from the first derivative estimate or the Lipschitz seminorm in the interior, and strict radial decrease follows by the reflected-pair argument for the odd derivative. The positive boundary quotient gives
$$
 \nu(D_j)=\int_{D_j}r\,(-u'(r))\,dr\asymp2^{-j/2}
$$
in the distance coordinate $x=1-r$. In fact the mass of $\mu$ there is the difference of two values asymptotic to $c\sqrt{x}$ at the endpoints, leaving the positive factor $1-1/\sqrt2$.

I checked the following points near the two singular endpoints.

* The angular kernel for $K$ is positive after integration. For nearby positive radii the singular contribution has positive sign on a fixed angular neighborhood, while negative contributions remain bounded after scaling. This gives the lower inverse-square comparison. For $T$ the angular multiplier difference vanishes quadratically at zero, giving only the stated logarithm. Against $x^{-1/2}y^{-1/2}dx\,dy$ this logarithm is integrable, for instance by $y=\tau x$ on $y<x$.
* After clipping to bounded amplitude, the center cutoff costs $O(\delta^3)$ for comparable radii, using $K\lesssim 1/(s|r-s|^2)$, $d\nu\lesssim r^2dr$ and the Lipschitz cutoff. For $r<2\delta$, $s\ge 2r$ the separated majorant integrates to a constant times $\int_0^{2\delta}r^2(1+|\log r|)dr$. The other order is symmetric. The endpoint at zero therefore carries no extra displacement parameter.
* On adjacent and equal dyadic intervals the difference energy controls $2^{2j}\nu(D_j)^2$ times the variance or difference of means squared. This is the required weight $2^j$. The series of increments converges absolutely by Cauchy–Schwarz. Writing $d_j=2^{j/2}(b_j-b_{j+1})$, the sequence $2^{j/2}(b_j-b)$ is a one-sided convolution of $d$ with $2^{-k/2}$, $k\ge0$, hence square summable. The remainder after subtracting the constant trace near the edge satisfies $\int |z|^2x^{-3/2}d\nu<\infty$ there. No pointwise lower derivative estimate has been assumed.
* For the outer cutoff, the inner kernel cost at $x\le4\delta$ is at most $C\delta^{-3/2}$ by scaling $x,y$ by $\delta$. The rescaled integral $\int\min(1,|X-Y|^{-2})Y^{-1/2}dY$ is uniformly bounded for $0<X\le4$. On $4\delta<x<1/4$ the cost is at most $C\sqrt\delta/x^2$, which also has majorant $C x^{-3/2}$ and tends pointwise to zero. The interior contribution is $O(\sqrt\delta)$ with compact-support or bounded-amplitude control. These facts justify the required dominated convergence, including pairs crossing the cutoff.

On a compact annulus the local kernel is equivalent to the $H^{1/2}$ difference kernel, with the $L^2$ component supplied by positive weights. Zero extension across a slightly larger annulus and mollification give the required density. The stream function $ra(r)\sin(4\theta)/4$ yields exactly the prescribed radial speed, vanishes near the center and admits a smooth compact extension outside the unit disk. Its full-plane flow transports every level simultaneously while preserving the full distribution. In particular crossings of different test circles need no separate matching argument.

For the fixed-disk value, a compact interior displacement yields $v=-u'a\cos(4\theta)$. A smooth order-four cosine projection has radial amplitude $O(r^4)$ and gradient $O(r^3)$ at zero. An origin cutoff therefore converges even in $H^1$ for these smooth tests. Division by $-u'$ is safe on the remaining annulus. This proves form density in the required angular subspace. The resolvent formula $M_0=\lambda(1/12-\chi)$ is a valid way to compute the disk quantity without imposing a trace in the discretization of $M$.

## 3. Computability and error propagation

[Dyda, Kuznetsov and Kwaśnicki, Theorem 3](https://arxiv.org/abs/1509.08529) gives the square-root-weighted trial functions with polynomial image in the disk. The images span sector polynomials. For arbitrary sector data $g\in L^2$, approximate $g$ by those polynomials and apply the bounded inverse of $A$. This approximates $A^{-1}g$ in the operator graph norm. Rational-coefficient trials before normalization are sufficient by finite-dimensional continuity.

For $\eta<0.001$ and $2<l<2.02$ the radial second-level bound $9\pi/8$ isolates the lowest eigenvalue. The trial sign follows from its positive mean and the certified strictly positive mean of the ground state in the pinned note. The residual estimate controls the graph error by $2\eta+l\|w-u\|_2$. In particular the energy error follows by Cauchy–Schwarz. Interior values are isolated by the two annular averages because the true ground state is continuous and decreasing. The integral errors divided by the annulus area are bounded by the $L^2$ error divided by the square root of that area. Thus refinement computes the values and the needed interval masses without a modulus of boundary regularity.

For $M_0$, the positive spectral gap in angular mode four is bounded below by $315\pi/256-\lambda$ using the same polynomial identity. Completing the square in the sector form verifies the two residual brackets in Section 7. The angular transform in the pinned note uses only smaller radii and is bounded by the full-plane unitary norm. The input $\lambda u$ can therefore be replaced by radial polynomial approximations with a certified $L^2$ error.

For $M$, on a fixed compact box let $V$ be its radius mass. The integrated quadratic part bounds $2mV\|a\|_2^2$ below. The inequality $J\ge q/2-d_{rs}$ and the zero trial give $\|a\|_2^2\le 2D/(mV)$, as stated. The interval error estimate follows from
$$
 \iint [1+(a-b)^2+(a^2+b^2)+|a|+|b|]\,d\mu(r)d\mu(s)
 \le 2V^2+7V\|a\|_2^2 .
$$
Here $a=a(r)$ and $b=a(s)$. The positive diagonal coefficient allows a strictly positive rational lower bound by compactness and refinement. Jensen applies on product cells, including equal cells, because the step objective is jointly convex. The resulting finite quadratic problem is coercive, with all nonempty cell masses strictly positive and computable. Diagonal weak compactness of approximate minimizers on successively larger boxes therefore establishes convergence from below even without knowing a rate of exhaustion.

For the upper bracket put $e=(x-y)/|x-y|$, $p=(X(x)-X(y))/|x-y|$ and $q=(Y(x)-Y(y))/|x-y|$. The coefficient divided by the unperturbed kernel equals
$$
 \frac{15}{2}(e\cdot p)^2-\frac32 |p|^2-\frac32 e\cdot q
 -3(e\cdot p)c(\arg e)+c'(\arg e)e^\perp\cdot p.
$$
Its absolute value is bounded by $6|p|^2+7|p|+3|q|/2$, so the factor 20 in the draft suffices. The positive isotropic energy on increasing boxes away from the diagonal converges to the computable full energy of the polynomial trial. The difference certifies all omitted pieces, including the two exterior strips. Treating the included integrals with outward bounds and refining gives a valid stopping test. Neither the quantitative rearrangement constant nor unknown boundary regularity constants enter. Dovetailing these upper estimates with the compact-box lower estimates and the independent $M_0,\lambda$ brackets gives arbitrarily small certified intervals.

## 4. Independent numerical check of one shell pair

I used $r=0.71$, $s=0.43$, $\rho=0.60$, $a=0.36$, $b=-0.25$. Computing the constant from the overlap area of two disks and the first potential from rays about its observation point, I found
$$
 d_{rs}\simeq0.02686544912,\quad q\simeq0.10374854788,\quad
 \pi(rp_{rs}a+sp_{sr}b)\simeq0.03268398711,
 \quad J\simeq0.09793000989 .
$$
An independent quadrature of the two deformed domains used squared radii $r^2+2tra\cos(4\theta)$ and $s^2+2tsb\cos(4\theta)$, preserving areas exactly. With 128 periodic angular nodes and 32 Gauss nodes in squared radius the scaled deficits at $t=0.02,0.01,0.005$ were respectively $0.09794099078$, $0.09793255577$ and $0.09793043883$. The convergence supports the normalization and sign conventions. These floating-point values have no role in the proof of the continuum result.
