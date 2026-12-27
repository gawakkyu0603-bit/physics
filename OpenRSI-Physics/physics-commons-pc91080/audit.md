# Independent review of PC-91080, stellar inclination

27 December 2026, UTC. This independent AI review addresses Sections 1–4 of the proposed proof and the upper bound for the limit. The physical realization and lower bound are reviewed separately.

**Verdict.** I found no blocking error in the derivation of the edge operator, the variational definition with $0<K<\infty$, or the assertion
$$
 \limsup_{\delta\downarrow0}\frac{\log(1/\delta)}{\log\log(1/\delta)}\omega(\delta)\le K .
$$
The argument applies to the full stated class, including endpoint parameters and laws without a limit of the curvature at zero. This is a mathematical review, with separate numerical diagnostics.

## Versions and comparison

* The SHA-256 digest of the reviewed file stellar80/proof.md is 6d0108276d20186e6cd8ff765278d5cd42d3f4f59ec22360f992b0dc4103d480.
* The SHA-256 digest of latest23/91080.json is b4e92bfe07419d9644b7d439edba5ce5cc0dc92837a99560dc0b7fc5986f091b. I checked the statement against the [originating issue #9574](https://github.com/OpenRSI-Foundation/physics-commons/issues/9574). The coordinate is $m=\sin^2 i$, the two laws vary independently and the data norm is the supremum norm after convolution by the same Gaussian with standard deviation $1/10$.
* I read the [pinned source by Zhang and Cui](https://github.com/DelicateNorman/stellar-inclination-precision/blob/de80c6669bd2a8a5727fef21253aec6b8f26f20f/proof.tex), Git blob 0a8bd762d3e93767d2f734f0a4da76ee01e04a8b. Its Sections 3–6 already contain the forward identity, the first two edge coefficients, the moment relation, Hermite estimates and two widths of a Fejér test. Sections 9–11 differentiate the nonlocal term and estimate the effect of curvature near a reference star. The proposed paper retains a signed operator uniformly over the parameter rectangle. It also sharpens the sufficient recovered moment degree from $L/(4\log L)$ in the pinned upper bound to $2\gamma\lfloor L/\log L\rfloor+2$ for each fixed $0<\gamma<1$, then derives a limiting spectral constraint. These steps are essential to the proposed constant.
* I checked the visible discussion on #9574 and searched issues in the same repository for “PC-91080”, “PC-091080”, “stellar-inclination-precision” and “inclination” with “broadened”. I found no additional solution there. This comparison makes no general priority claim.

## Endpoint normalization and regularity

The derivative at zero is $a=1-\int_0^1(1-s)q''(s)\,ds$. The analogous formula at one is $q'(1)=1+\int_0^1 s q''(s)\,ds$. These give the required derivative bounds. The latitude change contributes $q'/(2\sqrt q)$ on each hemisphere, and $|\partial_\varphi v|=\sqrt{x-s}$ at $v=\sqrt{1-x}$. Summing the visible weights before applying the Abel integral gives (1), including the factor $1/2$ in $N_1$ from the mean under the arcsine law. The fold singularity is integrable. The total mass is $2\pi\int_0^1\mu(1+\mu)\,d\mu=5\pi/3$, and the evenness of the density gives $B(1)=5/3$.

In the leading $N_0$ integral the derivative of $\int_0^1 F(b(1-z)/z)\,dz$ with respect to $b>0$ is
$$
 \frac1{\pi b}\int_0^{b/(1+b)}\sqrt{b-(1+b)z}\,\frac{dz}{\sqrt z}
 =\frac1{2\sqrt{1+b}}.
$$
Also $\int_0^t(t-s)s^{-1/2}\,ds=4t^{3/2}/3$. This recovers $A=\sqrt{aW}$ and $D=2\sqrt a W/3$. In replacing $H$ by $as$, the relative error is $O(s)$, giving an integral error $O(t^2)$ by the growth bound for $wF'(w)$.

For $p_0=(1-q)/(1-s)$, convexity gives $p_0\ge1$ and $p_0-q'\le0.3(1-s)$. Hence $q'-qp_0=p_0^2(1-s)-(p_0-q')>0$. The lower parabola $q\ge s(0.7+0.3s)$ gives $p_0\le 1+0.3s$ and $H\ge0.7s$. Consequently $S(u)\le 10u/17$. The inverse only uses a compact subinterval away from $s=1$, on which $Z'\ge1$ and $Z',Z''$ are uniformly bounded in essential supremum. In particular $S'$ stays uniformly positive.

Differentiating $N_0'$ before changing variables produces no boundary contribution at $Z(s)=t$ because the moving square root vanishes. Its derivative has an integrable inverse square root there. On $t\ge t_0>0$, the change $Z(s)=tz$ gives a common integrable majorant proportional to $[z(1-z)]^{-1/2}$, so truncation and $C^1$ convergence justify the claimed continuity. In $N_1''$, the quotient $p_0$ extends continuously to one as the average of $q'$ over the remaining interval.

## Curvature transfer without a trace of $q''$

With $f=q''$, $b_0=2a(a-1)$ and $J=q'(S)S'$, the formula for $H''$ gives $f(s)+b_0+O(s)$. Hence in $J'=f(S)(S')^2+q'(S)S''$ the limiting coefficient of $f(S)$ is $\rho^2-a\rho^3/\kappa=\rho^3$. The $R'$ term has the opposite sign and the extra factor $a\rho/\kappa=1-\rho$, since $R(u)=\int_0^1 S'(uv)\,dv$. An explicit check on the scalar term gives
$$
 E=-\frac{c\rho^3 b_0}{\pi}\int_0^1\sqrt{z(1-z)}
 \left[\frac a\kappa G_z(\rho)+\frac{1-\rho}{2}G'_z(\rho)\right]\,dz.
$$
This is continuous even on the closed parameter rectangle. The remaining signed expression is exactly (2).

The key replacement of $S(tz)$ by $\rho tz$ holds under integration. For a density $w$, the pushforward by $U(z)=S(tz)/t$ has density $w(U^{-1}(y))/U'(U^{-1}(y))$ on its image. The image differs from $[0,\rho]$ by length $O(t)$. On the overlap the inverses differ by $O(t)$, $U'=\rho+O(t)$, and the weights here are uniformly bounded and equicontinuous. The resulting $L^1$ error tends to zero independently of the bounded function tested. In the nested integral the same estimate holds at scale $tv$ for every $v>0$, uniformly as $t\downarrow0$. This avoids any claim of pointwise translation continuity for bounded curvature.

The norm estimate $7\rho^3/[32(1-\rho)^{3/2}]$ reaches approximately $0.168511$ at $\rho=10/17$. Dilation of an $L^1$ density is continuous for positive scales and preserves its norm after the Jacobian is included. The nested weight $v\,dv$ is finite and has finite absolute logarithmic moment. Thus the operator is continuous in norm in the parameters and has the stated inverse. The two singular curvature terms from $N_1$ and $g_m(q)$ sum to $3D/(4\sqrt t)$. The integrable singularity preserves the first derivative at zero.

## Limit and Fourier constraint

At fixed $A$, $da/dm=-a(1-a)/(m+2c^2a)$. From $D=2A^2/(3\sqrt a)$ this gives the stated $d>0$, bounded away from zero. The inverse extends smoothly around the closed image. In the finiteness test for $K$ the two leading terms of $V$ are $\alpha |x|^3/4$ and $\beta x^4/8$, so doubling the width multiplies their integrals by 16 and 32, respectively. For positivity, $p=z^{3/2}\cos(4\sqrt z)\psi(2\sqrt z)$ gives $V=x^4\cos(2x)\psi(x)/8$. Its Fourier support stays outside the gap, and subtracting $3/(4\sqrt z)$ from $p''$ leaves a bounded function by even smoothness at zero and rapid decay at infinity.

The Abel moment formula follows by integrating in $t$ first. The inner factor is $(1-x)^{k+1/2}\mathrm B(k+1,1/2)$. The substitution $x=1-v^2$ and evenness yield $M_{2k+2}$ with no extra factor two. On $|v|\le R\sqrt L$ the logarithmic loss in the Hermite estimate is at most $\gamma L+o(L)$. On the complement the polynomial times half the Gaussian exponent costs at most $(C\sqrt j)^j$, again with logarithm at most $\gamma L+o(L)$. The remaining tail contributes an exponential with a rate made arbitrarily large by increasing the fixed $R$. Degree zero is exact. The coefficient growth $7^k$ costs only $\exp(o(L))$. No claim at $\gamma=1$ is required.

The two test degrees are bounded by $N/2$, so any fixed $\gamma>1/2$ suffices here. The dominating function $y^r\min(1,y^{-4})$ is integrable also at $r=2$. The limiting determinant is the product of the two positive leading test integrals times $2^{-5}-2^{-4}$. Thus (9) and $N\Delta m\to\beta/d$ follow, including for limiting parameters on the boundary.

The extended differences of rescaled curvatures are bounded by $1/5$ and admit a weak-star subsequence since the predual $L^1$ is separable. In passing through (2), the preadjoint for $y>0$ is $h(\cdot/y)/y$ of unchanged norm. Variation of each star's kernel contributes $o(1)$ against its own bounded curvature. The scalar difference tends to zero. After removing the two edge terms, integration against $(z-u)_+$ on $u\ge0$ recovers the remainder without any affine ambiguity. The uniform second derivative bound for this remainder gives local equicontinuity. This also excludes a hidden endpoint atom.

For each fixed smooth test with compact spectral support inside the gap the periodization has $O(N)$ coefficients of size $O(N^{-1})$, all with $|j|\le\gamma N$ for some fixed $\gamma<1$. The exponentially small moments therefore survive multiplication by $N^6$. On $0\le x=N\theta\le\pi N$, nonzero translates sum to $O_j(N^{-j})$ for $j>1$, which also gives a Schwartz bound in $x$. Since $dt=\sin(x/N)\,dx/(2N)$, the integral after scaling tends to
$$
 \frac12\int_0^\infty x p(x^2/4)\phi(x)\,dx
 =\frac14\langle V,\phi\rangle .
$$
The bound $C(x^3+x^4+x^5)(1+x)^{-j}$ for large $j$ controls both endpoints. Even tests suffice by parity. At frequencies $\pm1$ no vanishing is asserted. Along a subsequence realizing the limsup, pairs within $o(1/N)$ of the supremum now give the upper bound since $N\sim L/\log L$.

## Numerical checks independent of the limiting derivation

Using Python 3.14.11 and SciPy 1.17.1, I evaluated the integral obtained by differentiating before changing variables. With $z=\sin^2\theta$, $s=S(tz)$, $R=s/(tz)$, it is
$$
 \frac{N_0''(t)}{c}
 =\frac1{\pi t}\int_0^{\pi/2}\frac{q'(s)S'(tz)}{\sqrt{1-R}}
 \left[\frac1{1-zR}-\frac{2(1-z)}{(1-zR)^2}\right]d\theta.
$$
I compared this with $E/c+Tq''(t)$ using adaptive quadrature in $\theta$. For $q(s)=as+(1-a)s^2$, $m\in\{1/4,1/3,1/2\}$, $a\in\{0.7,0.75,0.8\}$, the maximum absolute discrepancies at $t=10^{-3},10^{-5},10^{-6}$ were approximately $4.22\,10^{-6},4.22\,10^{-8},4.28\,10^{-9}$.

For a test without a curvature trace I used $b=i\ell$, $\ell\in\{3,15\}$,
$$
 q(s)=as+\tfrac14s^2+0.1\,\operatorname{Im}\frac{s^{2+b}}{(1+b)(2+b)},\qquad
 a=\tfrac34-0.1\,\operatorname{Im}\frac1{(1+b)(2+b)} .
$$
Here $q''(s)=1/2+0.1\sin(\ell\log s)$ and the nested average at argument $y$ is $1/4+0.1\,\operatorname{Im}(y^b/(2+b))$. I used four Newton iterations from $\rho tz$ for the inverse, $S'=1/(1+H'/\kappa)$, and absolute and relative quadrature tolerances $2\,10^{-14}$. At the two endpoints of the allowed $m$ interval the maximum discrepancies across the four examples were approximately $4.03\,10^{-6},3.40\,10^{-7},2.50\,10^{-8}$ for $t=10^{-3},10^{-4},10^{-5}$. These floating-point diagnostics check signs and normalization. The uniform claim rests on the integral estimates above.

# Independent review of the sharp lower bound for PC-91080

**Verdict.** I found no remaining mathematical obstruction to the lower bound in §§5–8 of the revised paper. For each fixed regularized competitor the construction produces two stars in the required class for every sufficiently large integer $N$. The two profiles realize the full prescribed difference. Their inclinations attain the proposed variational value in the limit as the regularization losses tend to zero. This review focuses on recovery and its prerequisites. The matching necessity argument in §4 is a separate part of the proof.

This is an independent AI mathematical review, including a rerun of the supporting checks. The following SHA-256 digests identify the material reviewed.

| File | SHA-256 |
|---|---|
| stellar80/proof.md | 6d0108276d20186e6cd8ff765278d5cd42d3f4f59ec22360f992b0dc4103d480 |
| stellar80/check.py | 1935a053a4139a7b3f39c8c2d7efc93af1ff3fd31a45a61ceb31d745d729952c |
| stellar80/check-output.txt | e97d98efee5e47caec2224ea28ddc61fc8fe3e0e2dd569f6447630a991803daa |
| latest23/91080.json | b4e92bfe07419d9644b7d439edba5ce5cc0dc92837a99560dc0b7fc5986f091b |

## Physical scope and prior result

The local statement agrees with [issue #9574](https://github.com/OpenRSI-Foundation/physics-commons/issues/9574). In particular the parameter is $m=\sin^2 i$, the speed scale stays fixed, and the rotation laws can vary independently. Physical realizability requires $q(0)=0$, $q(1)=1$ and $2/5\le q''\le3/5$ almost everywhere. The observable uses the entire real velocity axis.

Zhang and Cui's [original §§3–6](https://github.com/DelicateNorman/stellar-inclination-precision/blob/de80c6669bd2a8a5727fef21253aec6b8f26f20f/proof.tex#L104-L252) supply the Abel representation, the two edge coefficients, the transform of polynomial moments and the Gaussian estimates. Their [§§7–12](https://github.com/DelicateNorman/stellar-inclination-precision/blob/de80c6669bd2a8a5727fef21253aec6b8f26f20f/proof.tex#L253-L444) construct a specific small oscillation about one reference star and use a compact fixed point argument. Those steps already give the two-sided order. The additional issue for the sharp constant is whether the limiting curvature constraint can be preserved for arbitrary competitors approaching the variational supremum. This is precisely where the localization, exact residual correction and moving curvature bounds enter.

## The operator and localization

The edge calculation may only replace $q''(S(tz))$ by $q''(\rho tz)$ inside an integral. The change of variables in §2 is sufficient. The maps $S(tz)/t$ have derivatives bounded away from zero, converge in $C^1$ to $\rho z$, and push the continuous weights to densities close in $L^1$. This controls the error uniformly even for oscillatory bounded curvatures. The second average uses the same estimate with $tv$ in place of $t$. The coefficient of $q''(S(u))$ in $J'$ is $\rho^2-a\rho^3/\kappa=\rho^3$. The contribution of $R'$ then has relative coefficient $-(1-\rho)$.

I also verified the alternative expression for (2) underlying the checker. With

$$
A(u)=(1-u)^{3/2}G_u(\rho)/\sqrt u,
\qquad
-A'(u)=(1-\rho)\sqrt{u(1-u)}G'_u(\rho)/u^2,
$$

where the prime on $G$ differentiates its argument $\rho$, substitution $u=zv$ and Fubini reduce the second term to the weight $uA(u)$. Subtraction from the first weight gives

$$
(Tf)(t)=\frac{\rho^3}{\pi}\int_0^1 u\sqrt{u(1-u)}G_u(\rho)f(\rho ut)\,du .
$$

This confirms the sign, the finite logarithmic moment and the small operator norm. In particular $\|T\|\le\rho^3/[16(1-\rho)^{3/2}]$ since the remaining beta integral is $\pi/16$. Even the paper's more conservative (3) is at most $0.168511$ on $\rho\le10/17$. The uniform inverse bounds have ample slack.

For §5 the following points matter.

1. Scaling the amplitude first creates strict slack in the curvature inequality. The change to interior parameters is then legitimate by continuity of the dilation kernels in $L^1$ and of $d(m,a)>0$. The distributional gap is unchanged while $p$ is held fixed. Averaging the dilates $\lambda^{-4}p(\lambda^2 z)$ acts on the regular curvature by dilation alone, since $T$ commutes with dilations. The transformed function is $\lambda^{-5}V(\lambda x)$, so taking $\lambda>1+\eta$ enlarges the gap, and the change in $\beta$ is the factor $1/\lambda$.
2. Multiplication by the Schwartz cutoff transfers to convolution with a smooth function supported in $[-1/R,1/R]$. This is valid for the initial tempered distribution. Choosing $1/R<\eta$ retains a strict gap. The logarithmic derivative bound gives $|h(zy)-h(z)|\le(C/M)|\log y|$, so the commutator estimate is uniform on the entire half-line. No pointwise modulus of continuity of the original measurable curvature is needed.
3. The product-rule correction to $hg$ is

$$
(h-1)\frac{3\beta}{4\sqrt z}+2h'p'+h''p .
$$

Its limit as $z\downarrow0$ is $2\alpha h'(0)$, which need not vanish. The revised §5 gives the correct finite limit. This resolves the endpoint issue, since finite limits at both ends suffice for uniform continuity of that correction in log coordinates. At infinity the correction tends to zero. The inverse Neumann series preserves both uniform continuity in log coordinates and decay at positive infinity. The cutoff has $0\le h\le1$, so its multiplication cannot consume the initial norm slack. The commutator and product-rule errors can be made smaller than that slack by fixing sufficiently large $R,M$ before $N$ is sent to infinity.

## Moment matching and the singular edge

The Jacobian in §6 is $dt=(\sin\theta/2)\,d\theta$, with the sine evaluated at $\theta$. Multiplication by $\theta/\sin\theta$ and the substitution $x=N\theta$ produce exactly $1/(2N^6)$ in front of the positive-half-line cosine integral. Evenness and the enlarged gap make the uncut integral zero for all $0\le j<N$. The discarded part has $x\ge cN$ with fixed $c>0$, so rapid decay makes the residual smaller than every inverse power uniformly over these modes.

For a polynomial $U$ of degree below $N$, the sum of the squared bounds for normalized shifted Legendre polynomials is $N^2$. Hence the two removed strips together carry at most $\|U\|_2^2/2$. On the complement $t(1-t)\ge1/(8N^2)$, giving the explicit coercivity constant $1/128$ in front of $N^{-4}$. The inverse Gram operator therefore costs only a polynomial factor in the $L^2$ norm, regardless of conditioning in monomial coordinates. The cosine coefficient bound, the supremum bound and two applications of Markov's inequality cost only further powers of $N$. Thus the polynomial correction is negligible in $C^2$, and the double zeros of its weight preserve the endpoint values and the initial derivative exactly.

In the leading second derivative, $b(u')^2\sqrt{t/u}=1+O(t)$ at zero controls the coefficient multiplying $1/(N\sqrt t)$. The error in that singular term is bounded uniformly by $O(N^{-1})$. The transformation of $g$ uses $\log(u(t)/t)\to0$ at zero and uniform decay on fixed positive subintervals as $N$ grows. The angular cutoff is identically zero near $\pi$, so the singular derivatives of the inverse angular coordinate at $t=1$ cause no loss. This proves the type of uniform estimate required in (10).

## Realization and fixed point

There are two distinct smallness estimates. The first controls the values of the output. The second preserves the interval of allowed curvatures near the edge.

* For every interior $a$, the constant reference curvature on $(\tau,1)$ tends to $2(1-a)\in(2/5,3/5)$ as $\tau\downarrow0$. Once $\tau$ is fixed, the centers $q_*''+\lambda f_N$ stay strictly inside the permitted interval by amplitude slack on the first piece and decay on the second. For either sign, the constant addition needed to make the right endpoint one is $2(a-a_N)-2\lambda\int_0^1(1-t)f_N(t)\,dt$. This is $O(\eta_N^2)$ and leaves the prescribed value bound intact for large $N$. The resulting set is nonempty, closed under $C^1$ convergence by the distributional curvature bounds, convex and compact.
* In the first variation the terms involving the derivative of the integrand with respect to $q$ cancel on integrating by parts. The lower endpoint term vanishes because $h(s)=O(s)$, and both kernels in (12) have nonnegative sign. The first bound uses $\int_0^t\sqrt{s/(t-s)}\,ds=\pi t/2$. The second gains a factor $\sqrt t\le1$. Their sum is increasing in $m$ and attains about $0.963847815$ at $m=1/2$, below $0.97$. The $O(t/N)$ parameter perturbation fits in the remaining margin because $N\eta_N\to\infty$. This also guarantees positivity of the argument of the local inverse for $t>0$. The right endpoint is exact by $B(1)=5/3$ for every input.
* The leading term in the sum of the last two subtractions in (13) is

$$
\frac{m_N\sqrt{a_N}+c_N^2a_N^{3/2}}{2\sqrt t}
=\frac{3D_N}{4\sqrt t}.
$$

This identity uses the perturbed parameters for each sign. Replacing $D_N$ by its limit here would leave an unbounded error. The construction matches it exactly. The continuous extension of $Q'$ and the uniform bound for $Q''$ then give the required Sobolev regularity.

* Subtracting the reference equation leaves $\lambda g(N^2t)/c$ and $-T(q''-q_*'')$, up to a uniform error tending to zero in the stated joint limit. Since $g=c(I+T)f$, centering by $\lambda f_N$ gives exactly (14). The operator acts only at smaller arguments. One may choose the edge interval first and then $N$ large, without letting the fixed curvature margin shrink. On the complementary interval the nonlinear integral terms are continuous through two derivatives under $C^1$ input convergence. The reference jump in $q_*''$ is harmless because the comparison uses the same $B_*''$ on both sides, almost everywhere.
* The output map is continuous in the weighted value estimate for input differences with zero endpoints. Its image is in the compact $C^1$ set, so convergence of the values determines convergence in $C^1$. Schauder's theorem applies. The two fixed points are individually admissible. In particular their derivatives lie between $0.7$ and $1.3$ by the endpoint and curvature conditions. The recovered angular speed is positive, equals one at the equator, and extends at $s=1$ with value $1/\sqrt{q'(1)}$. The construction thus returns to the stated surface model.

## Lower constant and checks

The two signs $\lambda=\pm1/2$ give difference $R_N$ with no extra factor of two. The moment relation then gives exact matching through degree $2N+1$ by evenness and the common mass. Integrating the Fourier remainder against the fixed Gaussian gives the factorial in §8. For $N=\lceil(1+\epsilon)L/\log L\rceil$, its logarithm is $-(1+\epsilon+o(1))L$. The change in $A$ is only $O(N^{-2})$ and the change in $D$ is $\beta/N$, so $N|\Delta m|\to|\beta|/d(m,a)$. This order of limits gives the full lower variational bound. Attainment of the supremum and uniformity of the realization threshold over all competitors are unnecessary.

I reran the supplied checker with NumPy 2.4.2 and SciPy 1.17.1. Its output agrees with the saved text. It passed the rational margins, 45 exact weighted moment cancellations, 36 operator comparisons and the moving-root diagnostics. The last maximum discrepancy was $8.11\times10^{-7}$ at $t=1/8192$. The finite Gram tests verify cancellation on the stated synthetic inputs. They do not certify asymptotic decay of a gap profile or solve the infinite-dimensional fixed point problem. Those conclusions rely on the analytical estimates above.

## Release response

Section 5 now gives the finite limit of the curvature residual at the origin. Uniform continuity in the logarithmic coordinate needs finiteness only. Section 6 specifies the combined width of the discarded strips. Both reviews refer to this revision. No numerical value for the variational constant is claimed.
