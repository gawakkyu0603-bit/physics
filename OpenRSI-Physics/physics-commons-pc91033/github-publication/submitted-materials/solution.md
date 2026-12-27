# The additive Brownian pursuit exponent as a Poisson boundary energy

**Yohtaro Soga** (Independent researcher)

## 1. Answer

For [Physics Commons PC-91033, proposal #9206](https://github.com/OpenRSI-Foundation/physics-commons/issues/9206), the answer is **yes**. Let $\eta$ have Poisson law $P$ on the line with intensity $\mu(du)=e^{-u}du$. Its maximum $T$ has distribution function $\exp(-e^{-t})$ and mean $\gamma_E$. Use the moving-point derivative
$$
 G_v(t,\eta,u)=\partial_u v(t,\eta+\delta_u).
$$
Take real measurable functions $v(t,\eta)$, zero for $t\le T$, locally square integrable in $t$ with values in $L^2(P)$. Require the indicated one-dimensional weak derivatives for almost every choice of the other variables, including across the killing surface, and finite energy
$$
 \mathcal E(v)=\int_{\mathbb R} E\left[
 |v_t-{\bf1}_{t>T}|^2+\int|G_v(t,\eta,u)|^2\,\mu(du)\right]dt .
 \tag{1}
$$
Then
$$
 \boxed{\lim_{N\to\infty}(\beta_N-\rho(m_N))=\tfrac14\inf_v\mathcal E(v).} \tag{2}
$$
This specifies a single constant independent of the original sequence. The slope subtracted in (1) is that of the normalized prey profile at the moving wall. The infimum needs no prescribed value at infinity.

We build on Zhang and Cui [ZC], in particular their energy decomposition, decorrelation and local derivative estimate. Their upper bound uses a specific response to the front and their lower bound tests one projection of the discrepancy. We retain the entire extreme process in a weak limit and construct a matching reverse approximation.

## 2. Scaling and inputs

Set $N\overline\Phi(b)=1$ for $N>2$, with standard normal density and distribution $\phi,\Phi$. For prey coordinate $x$ and pursuer coordinates $y_i$ let
$$
 M=\max_i y_i,\quad t=b(x-b),\quad u_i=b(y_i-b),\quad
 \eta_N=\sum_i\delta_{u_i},\quad T_N=\max\eta_N .
$$
Under Gaussian product measure the point intensity is
$$
 \mu_N(du)=c_b e^{-u-u^2/(2b^2)}du,\qquad c_b=N\phi(b)/b\to1 .
$$
On each upper half-line the densities converge in $L^1$. Conditioning on the count shows convergence of the restriction in total variation, also with one prespecified particle removed. We use
$$
 E\sum_{u\in\eta} h(\eta-\delta_u,u)=E\int h(\eta,u)\,\mu(du). \tag{3}
$$
For nonnegative functions this follows by conditioning on the count in a finite window and singling out one point, then exhausting the line. It ensures that inserted evaluations in (1) are independent of the representative. The finite analogue uses $\mu_N$ and the other $N-1$ particles.

Here are the precise inputs from [ZC]. By §§1–3, after taking the long-time limit for each fixed $N$ and conjugating just the prey coordinate, $\beta_N$ is the minimum of
$$
 \int(\tfrac12 f_x^2+V(x)f^2+\tfrac12|\nabla_y f|^2)\,dx\,d\gamma_N(y),
 \qquad V(x)=x^2/8-1/4
$$
at unit norm in the Dirichlet form domain on $x>M$, with zero extension. Here $\gamma_N$ is Gaussian product measure. Let $\psi_c$ denote the normalized positive wall ground state extended by zero. Then
$$
 \rho(b)-\rho(m_N)\to-\gamma_E/4,\qquad
 P_b(t)=\sqrt{2b}\,\psi_b(b+t/b)\longrightarrow t_+ .
$$
The derivatives converge locally off zero to the step function and are uniformly bounded globally. With wall $b+s/b$, the corresponding derivative converges uniformly to one on bounded $s,t$ with $s<t$, by the boundary slope and scaled ODE in §3. Also $V(b+t/b)-\rho(b)=O(b^{2/3}+|t|+t^2/b^2)$.

For a nonnegative ground state write $a(y)=\|f(\cdot,y)\|_2$, $q=a^2$ and
$$
 A=\tfrac12 E\int|\nabla_y f|^2 dx,\qquad
 B(y)=\int(\tfrac12 f_x^2+(V-\rho(M))f^2)\,dx .
$$
In finite systems $E$ uses $\gamma_N$. By [ZC, §§4–7], $A+EB=O(1)$, $E|\nabla a|^2\le2A$, $E q\log q=O(1)$ and
$$
 \beta_N-\rho(m_N)=A+EB+E[q(\rho(M)-\rho(m_N))],
 \quad \liminf E[q(\rho(M)-\rho(m_N))]\ge0. \tag{4}
$$
Indeed the upper trial gives bounded total excess. The negative wall shift has uniform exponential moments of all fixed orders and Gaussian log-Sobolev bounds entropy by $4A$. The entropy inequality absorbs the negative part and gives its uniform tail control.

The decorrelation used in (4) extends to the entire upper process. Under $q\,d\gamma_N$ the restriction above any fixed floor $l$ still converges to the Poisson restriction in total variation. For any test of the restriction bounded by one, the variance of its Gaussian semigroup smoothing at time $s>0$ equals the covariance of two copies at coordinate correlation $e^{-2s}$. The joint restrictions converge to independent ones. Indeed a pair exceeds $b+l/b$ simultaneously with probability $o(1/N)$ by the tail of its sum. The variation distance of a censored pair from independent censored copies is bounded by a constant times that probability plus the squared marginal tail, by separating the four censoring cases. Sum over pairs. The variance thus vanishes uniformly. Bounded entropy gives uniform integrability of $q$, so the smoothed tests have asymptotically unchanged expectations under the tilt. Removing the smoothing costs at most $2\sqrt{2s E|\nabla a|^2}$ by reversibility and the Gaussian Dirichlet estimate in [ZC, §7]. Send $s$ to zero.

## 3. The lower limit

Put $F_N(t,y)=\sqrt{2b}\, f(b+t/b,y)$ and $\partial_{u_i}=b^{-1}\partial_{y_i}$. Then
$$
 E\int\sum_i |\partial_{u_i}F_N|^2dt=4A.
$$
On $|t|\le R$, $T_N\ge-R$, put $H_N=\partial_t F_N-a{\bf1}_{t>T_N}$. We have
$$
 E\int_{-R}^R{\bf1}_{T_N\ge-R}|H_N|^2dt\le4EB+o_R(1). \tag{5}
$$
Here $R$ is fixed. For $T_N>R$ the terms vanish. Otherwise decompose $f=d_1\psi_M+r$ fiberwise. Positivity gives $0\le d_1\le a$, and $(a-d_1)^2\le\|r\|_2^2\le C_R b^{-2/3}B$ by the wall gap. By [ZC, §8, (11)] the squared derivative cost of $r$ within $2R/b$ of the wall is at most $(2+\delta)B$ for every fixed $\delta>0$ and sufficiently large $N$. This follows by separating finitely many low modes with small coefficients and bounded local derivative norms, then bounding high modes using $V\ge V(M)$ and the diverging Airy eigenvalues. Rescaling gives a factor two. The remaining slope error vanishes in mean square by §2. Let $\delta$ decrease. Integration from $T_N$ also bounds $F_N$ in the same local $L^2$ regions.

Take a subsequence attaining the lower limit of the gap, further extracting so $A,EB$ tend to $A_*,B_*$. Test $F_N,H_N$ against $a$ times bounded functions of $t$ and the upper process on the regions of (5). By Cauchy–Schwarz and tilted convergence the resulting functionals have subsequential limits represented by $v,h$ in ordinary Poisson $L^2$ there. Explicitly, extract diagonally for a countable dense set of tests depending on restrictions above finite floors. Their squared norms weighted by $q$ converge. The norm estimates and density extend convergence to every fixed bounded test of this kind. Integer windows suffice and the representations agree on overlaps. Thus
$$
 v=0\ (t<T),\quad \partial_t v=h+{\bf1}_{t>T},\qquad \int E h^2 dt\le4B_* .
$$
For the derivative, integrate by parts in $t$ with compact support using that $T_N\ge-R$ is independent of $t$. One-dimensional continuity gives zero trace.

Test $\partial_{u_i}F_N$ by $a\,\xi(t,\eta_N-\delta_{u_i},u_i)$ and sum over $i$. Take bounded tests compactly supported in $t,u$, depending on the remaining points above a finite floor below that support and vanishing if their count there exceeds a fixed bound. The sum of squared test components without $a$ is bounded. As above, using (3), obtain a limit $G$ with $\int E\int G^2\,d\mu\,dt\le4A_*$. These tests are dense by count truncation and exhaustion. Integrate by parts for tests smooth in the last variable. The term differentiating $a$ tends to zero by $E\sum_i|\partial_{u_i}a|^2=O(b^{-2})$, bounded multiplicity and the local bound for $F_N$ (the tested point supplies a lower bound on $T_N$). The remaining scalar test is the sum of $(1+u_i/b^2)\xi-\partial_u\xi$. Scalar convergence and (3) give
$$
 \int E\int G\xi\,d\mu\,dt=\int E\int v(t,\eta+\delta_u)(\xi-\partial_u\xi)\,d\mu\,dt .
$$
Hence $G=G_v$. Indeed on compact $u$ intervals the inserted point anchors the maximum, and (3) with a count cutoff ensures local square integrability. More explicitly, for a compact interval $I\subset(l,\infty)$, (3) gives
$$
 E\int_I {\bf1}_{\{\eta((l,\infty))\le m\}}|v(t,\eta+\delta_u)|^2\mu(du)
 \le(m+1)E[{\bf1}_{\{T\ge l\}}|v(t,\eta)|^2].
$$
Use product tests, exhaust counts of the remaining points on each upper half-line and use a countable determining set of smooth tests in $u$. The density is smooth and positive. No jump at $u=t$ is allowed.

## 4. A Poisson estimate and removal of the lower anchor

Here is a useful elementary bound. For bounded $w(\eta)$ with square integrable inserted derivative $G_w$,
$$
 \operatorname{Var}w\le E\int |w(\eta+\delta_u)-w(\eta)|^2\,\mu(du)
 \le 4 E\int |G_w|^2\,\mu(du). \tag{6}
$$
For the first inequality condition on a finite window. Split the Poisson process there into $k$ independent parts of equal intensity. Bound variance by the sum of conditional variances over parts (by successive conditional expectations). Each conditional variance is bounded by the second moment of the change from the part being empty. The total contribution of multiple points tends to zero by boundedness. For exactly one point, the other parts together converge in total variation to the window process. This yields the first bound on the window, with add-one differences of the conditional expectation. Jensen bounds this by the full right integral there. Exhaust the line and use martingale convergence.

For the second, regard $D(u)=w(\eta+\delta_u)-w(\eta)$ as an $L^2(P)$ vector. It has strong limit at minus infinity since
$$
 \int_{-\infty}^a\|D'(u)\|du\le e^{a/2}
 \left(\int_{-\infty}^a\|G_w(u)\|^2 e^{-u}du\right)^{1/2}.
$$
Local absolute continuity in this Hilbert space follows by integrating the weak derivative. The limit is zero. Indeed pair the average of $D$ with respect to normalized intensity on $I=[a-1,a]$ against any bounded function of the process above a fixed floor higher than $a$. By (3) this pairing equals the expectation of $w$ times the test times $(\eta(I)/\mu(I)-1)$, hence tends to zero as $a\to-\infty$. Such tests are dense. Now $e^{-u/2}D(u)$ is the convolution of $e^{-u/2}D'(u)$ with ${\bf1}_{r>0}e^{-r/2}$, of $L^1$ norm two. This proves (6).

Apply (6) to $v(t,\cdot)$ clipped to $[-K,K]$. It is zero on $T\ge t$, an event of uniformly positive probability on compact time intervals. Thus the second moment is bounded by the variance divided by this probability, by Cauchy–Schwarz. Integrate and let $K$ increase. This gives the missing local square integrability even for arbitrarily low fronts. Equations (4)–(5) and the inserted derivative estimate now give the lower bound in (2).

## 5. Approximating the contact problem

Use the bounded Lipschitz ramp $\chi(r)=\min(1,r_+)$ and reference $v_0=t_+\chi(t-T)$. This is admissible. Its slope error and moving derivatives for positive $t$ are supported where $T\ge t-1$ and have size at most $1+t$ (use (3) and the unique largest point). The probability is at most $e^{1-t}$. For negative $t$ the only slope error occurs with probability $\exp(-e^{-t})$.

For any admissible $v$, the difference $w=v-v_0$ has square integrable derivatives. It can first be cut to compact $t$ support in derivative norm. Indeed $\|w(t)\|_{L^2(P)}=o(\sqrt{|t|})$ at either end by integrating $w_t$ from a fixed distant point and bounding by its tail norm times the square root of the distance. Hence a cutoff with derivative $O(1/R)$ on $R<|t|<2R$ has vanishing extra cost. Then clip the values to get bounded $w$ by the Sobolev chain rule and dominated convergence. Both steps preserve the killing condition. For such $w$, (6) makes the add-one difference square integrable also in $dt\,dP\,d\mu$.

We explain how to replace $w$ by a function of points above a finite floor, without introducing jumps as points cross it. Let $r(u)$ be a smooth switch from zero to one on $[-K-1,-K]$ with uniformly bounded derivative, with $-K$ below the time support. Retain independently each point with probability $r(u)$ and replenish by an independent Poisson process of intensity $(1-r)\mu$. Write $Q_r$ for conditional expectation of the resulting function given the original process. The output process has law $P$, by Poisson splitting, so $Q_r$ contracts $L^2$. It converges strongly to the identity as $K\to\infty$, first on functions of upper restrictions then by density. It preserves the zero condition since every offending high point is retained. Time differentiation commutes, and
$$
 G_{Q_rw}(t,\eta,u)=r(u)Q_rG_w(t,\eta,u)
       +r'(u)Q_r[w(t,\cdot+\delta_u)-w(t,\cdot)](\eta).
$$
This follows by conditioning on retention of the inserted point and differentiating weakly, with $Q_r$ acting only on the background. The second term vanishes in norm in the limit by the integrable difference bound. The first converges in norm by contraction and density, also with the parameters $t,u$. This proves convergence of both derivatives.

Finally fix such a switch with floor $l=-K-1$. Multiply $Q_rw$ by a smooth cutoff of $\sum_{u\in\eta}\theta(u)/m$, one below one and zero above two, with $0\le\theta\le1$ smooth, one above $l$ and zero below $l-1$. Take $\theta$ the square of a smooth switch so $|\theta'|^2\le C\theta$. The squared sum of the cutoff's point derivatives (sum of squares) is at most $C/m$ on its transition. By (3), boundedness and dominated convergence this last operation costs arbitrarily little as $m\to\infty$. Denote a resulting approximation by $w_0$. It and its derivatives vanish when more than $2m$ points exceed $l$. Its time support is compact. It depends only on the process above $l-1$.

## 6. Recovery and cancellation of the wall shift

Use the same $w_0$ on $\eta_N$. We give some details concerning Sobolev representatives in this transfer. On a finite upper window $(l-1,\infty)$, conditional on $k$ points, their positions have a positive product density. The lifted function of these $k$ variables is symmetric. By (3), its separate weak derivatives are the inserted ones with the remaining points held fixed. Equivalently, condition the inserted identity on $k-1$ other points there and use Fubini. The same assertion through the floor follows by allowing the inserted point to range on both sides, the function being independent of points below the floor. Thus the separate Sobolev slices have matching traces there. The time derivative follows by conditioning as well. These assertions remain true under the finite laws by absolute continuity on the upper restriction, also for the background of one tagged point. On bounded sets the finite-dimensional densities are positive and locally comparable to Lebesgue measure, so the slice derivatives give the usual weak gradient by Fubini.

Expectations of the squared derivatives and values of $w_0$ converge. To see domination, the density ratio on $k$ upper points relative to the Poisson law is, for $k\le N$ and $\lambda_N=\mu_N((l-1,\infty))$, $\lambda=\mu((l-1,\infty))$,
$$
 e^\lambda \frac{(N)_k}{N^k}(1-\lambda_N/N)^{N-k}\prod_{j=1}^k c_b\exp(-u_j^2/(2b^2))
$$
by the binomial formula with falling factorial $(N)_k$. It is zero for $k>N$ and tends to one for fixed positions and count. It is uniformly bounded on the support in question. Indeed exceeding $2m$ points above $l$ is excluded, and on the strip $(l-1,l]$ the pointwise intensity ratio is at most one for large $b$ if $l<-2$, since $c_b\le1+b^{-2}$ by the Gaussian Mills bound. We may always take $l<-2$. Thus the ratio is at most $e^\lambda 2^{2m}$ for large $b$, regardless of the strip count. The same domination applies to the sum of squared point derivatives viewed as a function of the configuration. These facts justify integration and convergence also for cross terms with the reference on compact time intervals, by (3) and Cauchy–Schwarz. Enlarge the negative floor if necessary by choosing it below the time support minus two.

Take the finite trial
$$
 \sqrt{2b}\,f_N(b+t/b,y)=U_N(t,y)=P_b(t)\chi(t-T_N)+w_0(t,\eta_N).
$$
It vanishes for $t\le T_N$ and is in the form domain by the preceding argument and the wall estimates. Its norm squared is $1+O(b^{-2})$ by comparison with $P_b$, since the norm factor is $1/(2b^2)$ and for $t>0$ the reference differs only when $T_N>t-1$, of probability at most $C e^{-t}$. Subtract $\rho(b)$ times the squared norm before normalizing. Subtracting the zero excess of the pure wall state gives
$$
 \frac14 E\int \left(|\partial_t U_N|^2-|P_b'|^2+
                         \sum_i|\partial_{u_i} U_N|^2\right)dt
 +\frac{1}{2b^2}E\int (V(b+t/b)-\rho(b))(U_N^2-P_b^2)dt .
$$
The last term tends to zero by the potential estimate in §2, the uniform Lipschitz bound on $P_b$ and the exponential upper tail. The same tail controls both reference derivative differences with integrable bound $C(1+t)^2e^{-t}$ for positive $t$. On compact intervals the maximum has no ties and the reference converges with its derivatives almost everywhere on each fixed upper configuration, except for irrelevant kink values in $t$. For the reference alone one can use total variation above the lower endpoint minus two. Together with §5 and the transfer just proved this yields the limit
$$
 \frac14 E\int\left(U_t^2-{\bf1}_{t>0}+\sum_{u\in\eta}
 |G_U(t,\eta-\delta_u,u)|^2\right)dt,\qquad U=v_0+w_0.
$$
For each configuration $U=t$ far to the right and vanishes to the left of $T$. Consequently $\int(U_t-{\bf1}_{t>T})dt=T$. Expanding the square and using $\int({\bf1}_{t>T}-{\bf1}_{t>0})dt=-T$ shows that the displayed limit is $(\mathcal E(U)+\gamma_E)/4$. These integrals are absolutely integrable in expectation by the reference bounds, compact time support of the perturbation and the finite first moment of $T$. The shift from $\rho(b)$ to $\rho(m_N)$ cancels $\gamma_E/4$. Letting the approximations of §5 converge proves the upper bound and (2).

## 7. Quantitative improvements

Put $D_*=\inf_v\mathcal E(v)/4$. The proof of (6) also gives a direct anchor. Fix almost every $t$ and clip $v(t,\cdot)$ at levels $\pm K$. For this clipped function $w$ the inserted value at $u=t$ has trace zero, since it is zero above $t$. Hence $D(t)=-w$ in the notation of §4. Using the zero limit at minus infinity, Cauchy–Schwarz there and then monotone convergence as $K$ increases gives
$$
 e^{-t}E|v(t,\eta)|^2\le E\int |G_v(t,\eta,u)|^2\mu(du).
$$

For the lower estimate apply the direct anchor to $v$ and integrate in $t$. For each configuration set $z=e^{-T}$, $g(s)=v(T+s,\eta)$ for $s\ge0$, and $h=g'-1$. Then $g(0)=0$ and the lower cost before division by four is the expectation of
$$
 \|h\|_2^2+z\int_0^\infty e^{-s}g(s)^2\,ds .
$$
Project onto the span of $s$ and $1$ with weight $e^{-s}$. The vector of moments is $b+Kh$ with $b=(2,1)^\top$ and the kernels of $K$ equal to $(s+1)e^{-s}$ and $e^{-s}$ by Fubini. The weighted Gram matrix and the ordinary kernel Gram matrix are
$$
 M=\begin{pmatrix}2&1\\1&1\end{pmatrix},\qquad
 KK^*=\begin{pmatrix}5/4&3/4\\3/4&1/2\end{pmatrix}.
$$
The projection bounds the weighted square integral below by $(b+Kh)^\top M^{-1}(b+Kh)$. Minimizing this quadratic cost including $\|h\|^2$ gives $z b^\top(M+zKK^*)^{-1} b$ at $h=-zK^*(M+zKK^*)^{-1}b$. Since $z$ has unit exponential law,
$$
 D_*\ge\frac14\int_0^\infty e^{-z}
 \frac{z(2+z/4)}{1+3z/4+z^2/16}\,dz .
$$
The rational part exceeds $2z/(1+5z/8)$ by $z^3/[32(1+5z/8)(1+3z/4+z^2/16)]$ for positive $z$.

For the upper estimate let $\sigma=\pi/\sqrt6$, $a=1/(2\sigma)$, $d=\gamma_E+1/(2a)$, $x=T-d$ and $s=t-T$. Use $U+\epsilon W$ on $s>0$, extended by zero elsewhere, where
$$
 U=t-d-x e^{-as},\qquad W=z s e^{-as}.
$$
Both pieces vanish at contact. The moving-point energy for a function of the maximum is the expected squared $T$ derivative at fixed $t$, by the unique maximum and the insertion identity. The residual pair for $U$ equals $(ax,-1-ax)e^{-as}$ and the perturbation gradient equals $z(1-as,-1-(1-a)s)e^{-as}$. Using $E z=1$, $E z^2=2$, $E(zx)=-1-1/(2a)$, and the mean and variance of $T$, direct integration gives
$$
 \mathcal E(U+\epsilon W)=
 \sigma-\frac{2\epsilon B}{4a^2}
       +\epsilon^2\frac{1+2a^2}{2a^3},
 \qquad B=2a^2+a-\tfrac12 .
$$
The mixed moment follows by differentiating the gamma integral at two. Choosing $\epsilon=aB/[2(1+2a^2)]$ gives
$$
 D_*\le \frac{\sigma}{4}-\frac{B^2}{32a(1+2a^2)}.
$$
The gain is strictly positive since $a>1/3$. The new bounds are approximately $0.25707505$ and $0.31832832$, compared with the bounds $0.2528154$ and $0.3206375$ of [ZC]. Only the analytic formulas enter the proof.

## References and scope

- **[ZC]** Xinglang Zhang and Zhiqing Cui, [The cost of a fluctuating capture front](https://github.com/DelicateNorman/leader-gap/blob/a8a5e3df9ddf355c54a3d5514a1a0a8c66b70345/proof.md), §§1–10, linked from [#9206](https://github.com/OpenRSI-Foundation/physics-commons/issues/9206).
- G. Molchan, [Leadership exponent in the pursuit problem for 1-D random particles](https://arxiv.org/abs/2003.01550), background on the leading law.

The answer is a variational characterization, not a numerical evaluation of the infimum. The accompanying checks test finite identities and report numerical diagnostics. OpenAI Codex assisted with research, derivation, verification and writing.
