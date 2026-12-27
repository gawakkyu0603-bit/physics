# Sharp wave resistance on a disk by a subharmonic obstacle

**Answer to [PC-91098, Issue 9639](https://github.com/OpenRSI-Foundation/physics-commons/issues/9639).** The following algorithm produces certified rational brackets of arbitrarily small prescribed width. It can be slow. The upper certificates use finitely many circle averages and the lower certificates use finite positive loads with a smoothing factor. The central point is to prove that the two tests have the same threshold.

For a complex parameter $t=x+iy$, set
$$
 w=1+t^2,\qquad k=(\sqrt w,t\sqrt w),\qquad
 H(t)=|\operatorname{Im}k|
 =\left(\frac{|w|(1+|t|^2)-\operatorname{Re}(w^2)}{2}\right)^{1/2}.
$$
The common square root may have either sign. Throughout, vector lengths are Euclidean. For $\xi\ge0$ define
$$
 B_\xi(t)=\min\{H(t),-\xi+2(\xi+3+2|t|^2)|y|\}.
$$
List the positive rational radii $r_j$ so each occurs infinitely often, for example by concatenating finite lists of all $a/b$ with $1\le a,b\le n$. Write $A_r$ for normalized circular averaging on radius $r$ about the argument. Starting at $V_0=B_\xi$, set
$$
 V_j=\min(V_{j-1},A_{r_j}V_{j-1}).
$$

**Theorem.** An exact specification of the answer is
$$
 \boxed{\displaystyle
 \Xi=\sup\{\xi\ge0: V_j(i)=0\ \text{for all }j\ge0\}.} \tag{1}
$$
For a positive rational $\xi$, strict negativity at any finite step certifies an upper bound. Run these tests together with the lower tests in §7 until a bracket has the requested width. No estimate on a convergence rate for (1) is needed.

We use the [proposal by Zhang and Cui, pp. 2–4](https://github.com/DelicateNorman/wave-resistance-disk/blob/6eecb5be8a651eabb41233a3c0eacee95c60c313/proof.tex) for the reduction to uniform attenuation and its analytic upper bound principle. The quoted pages refer to its numbered sections. We include the reduction for clarity. The new part is the converse to the subharmonic bound, including the construction with nonnegative pressure, and the resulting two-sided procedure. The numerical bounds of the proposal are unnecessary.

## 1. The upper tests

Let $\mu$ range over probability measures in the radius-$R$ disk. Write $M(\mu)=\sup_{t\in\mathbb R}|\widehat\mu(k(t))|$ and $m(R)=\inf_\mu M(\mu)$. Averaging a measure with its reflections in both coordinate axes cannot increase $M$, by reality and $t\mapsto-t$. Its transform on the curve becomes
$$
 f(t)=\int\cos(\sqrt w X_1)\cos(t\sqrt w X_2)\,d\mu(X).
$$
This function is entire and even by the power series, with $f(\pm i)=1$. Hence $M(\mu)>0$, and $v=R^{-1}\log|f|$ satisfies
$$
 v\ \text{subharmonic on }\mathbb C,\qquad
 v\le H,\quad v(\pm i)=0,\quad v|_{\mathbb R}\le-\xi,
 \qquad \xi=-R^{-1}\log M(\mu). \tag{2}
$$

For any $v$ satisfying (2) we have $v\le B_\xi$. Indeed, in the upper unit half-disk centered at $x\in\mathbb R$, use the diameter bound $-\xi$ and the arc bound $3+2x^2$, since $H(t)\le 1+|t|^2$. At height $y\in(0,1)$ on the central vertical, the harmonic measure of the arc is $4\arctan(y)/\pi\le 2y$. This follows by mapping the translated half-disk to a quadrant by $(1+z)/(1-z)$. The lower half-disk gives the same estimate. At $|y|\ge1$ the second entry of the minimum already dominates $H$. Applying the half-disk comparison also at $i$ with radius two and arc bound 5 gives a finite universal bound on $\xi$.

Every $V_j$ is continuous, symmetric under $t\mapsto-t,\bar t$ and bounded below by $-\xi$. The submean inequality gives $v\le V_j$. Conversely, the decreasing limit $V$ is upper semicontinuous and satisfies $V\le A_rV$ for each rational radius by recurrence and bounded convergence. For general radii use rational radii tending to them and upper semicontinuity under the integral, with a common compact upper bound. Thus $V$ is subharmonic. Since $B_\xi(i)=0$, feasibility in (1) is equivalent to (2), and in the feasible case we can always choose $v=V$ bounded below and symmetric. Let $\Lambda$ be the right side of (1). In particular $m(R)\ge e^{-\Lambda R}$.

The uniform attenuation exponent is
$$
 \xi_*=\lim_{R\to\infty}\frac{-\log m(R)}R
       =\sup_{R,\mu}\frac{-\log M(\mu)}R \le \Lambda.
$$
This follows by taking convolution powers of a fixed measure as many times as its radius fits. For the integral in the issue, convolution with a fixed smooth probability bump on the unit disk gives $D(R+1)\le C m(R)^2$ by rapid Fourier decay. Conversely let $D_p$ be the integral for an individual admissible pressure, which is positive by continuity and $M>0$. For $D_p\le1$ and any fixed integer $n\ge1$, take an interval starting at $t$ and going away from zero of length
$$
 \ell=D_p^{1/(2n+1)}/[(1+R)(1+|t|)] .
$$
The $n$th derivative of the restricted transform is bounded there by $C_n[(1+R)(1+|t|)]^n$ by differentiation. The degree-$(n-1)$ Taylor error is $O_n(D_p^{n/(2n+1)})$. For polynomials of this degree endpoint evaluation is bounded by $C_n\ell^{-1/2}$ times the interval $L^2$ norm, by rescaling. Hence the original endpoint value in modulus is at most
$$
 C_n\left(\ell^{-1/2}(1+t^2)^{-3/4}\sqrt{D_p}
             +D_p^{n/(2n+1)}\right)
 \le C'_n (1+R)^{1/2}D_p^{n/(2n+1)} .
$$
The final bound holds also for $D_p>1$. Taking infima gives $\limsup(-\log D(R))/(2R)\le(1+1/(2n))\xi_*$. Thus $\Xi=\xi_*$ by letting $n$ grow and using the bump bound.

## 2. The recovery problem and a minimum estimate

Fix feasible $\xi>0$, $0<a<\xi$ and a real band $[-T,T]$, $T>1$. We will construct smooth probabilities on the radius-$(R+1)$ disk with uniform attenuation $\le e^{-aR}$ on this band for all sufficiently large $R$. We may allow a small extra radius for a separate tail filter in §7.

The obstacle $H$ is continuous and subharmonic, by convexity of the norm of imaginary parts on local holomorphic branches and removable bounded singularities at $\pm i$. Two useful facts are
$$
 H(t)^2-(\operatorname{Im}w)^2
 =\frac{2|w|\,y^2}{1+|t|^2+|w|},\qquad
 H(t)\asymp |t-i|^{1/2}\quad (t\to i). \tag{3}
$$
The identity follows by rationalizing $1+|t|^2-|w|$. The same comparison holds at $-i$. The minimum estimate below handles the borderline exponent $1/2$.

**Lemma.** If $v$ is subharmonic near zero, $v(0)=0$ and $v(z)\le C\sqrt{|z|}$, then for every $c>0$ there are arbitrarily small radii $r$ with $v\ge-c\sqrt r$ on the whole circle.

Suppose every small circle has a point of strict failure. Take any closed interval of $s=\log r$ in this range. Regularize by convolution with a smooth nonnegative radial probability of sufficiently small support. Denote the result by $v_h$. The strict failure persists at some point on every circle of this interval. Indeed the strict inequalities hold on open neighborhoods by upper semicontinuity, with positive local slack. Shrinking those neighborhoods and using a finite subcover of the radii proves the assertion for small $h$. Also $v_h(0)\ge0$, and on the annulus $v_h\le 2C e^{s/2}$ for small $h$, increasing $C$ if necessary.

Set
$$
 F(s,\theta)=v_h(e^{s+i\theta})+c e^{s/2},\quad U=F_+,\qquad
 M(s)=\left(\int_0^{2\pi} U^2\,d\theta\right)^{1/2}.
$$
Then $\int U\ge 2\pi c e^{s/2}$ by the submean inequality and $M\le C_1 e^{s/2}$ independently of the interval. Each circle has a zero of $U$, so $\int U_\theta^2\ge\frac14\int U^2$ by the Dirichlet inequality on an interval of length $2\pi$. In logarithmic polar coordinates $F_{ss}+F_{\theta\theta}\ge c e^{s/2}/4$. Differentiating $\int U^2$ twice and integrating by parts in $\theta$ gives
$$
 MM''+(M')^2\ge \int U_s^2+\int U_\theta^2+
                      (c e^{s/2}/4)\int U.
$$
These derivatives hold almost everywhere, with $M$ locally $C^{1,1}$ since $(F_+)^2$ is and $M$ stays positive. Since $(M')^2\le\int U_s^2$, we get $M''\ge M/4+c_1 e^{s/2}$ for a fixed $c_1>0$. Thus $m=e^{-s/2}M$ is bounded and $m''+m'\ge c_1$. Test against a fixed nonnegative smooth bump dilated to the interval length. Integration by parts bounds the left integral uniformly on long intervals, whereas the right integral grows with their length. This contradiction proves the lemma.

## 3. A positive reference and its growth

Use the unnormalized spatial density
$$
 p_R^0(X)=\mathbf1_{|X|<R}\, I_0(\epsilon\sqrt{R^2-|X|^2}),
 \qquad I_0(u)=\frac1{2\pi}\int_0^{2\pi}e^{u\cos\theta}\,d\theta,
$$
where $\epsilon>0$ will be small and fixed. Project normalized surface measure of the radius-$R$ sphere in $\mathbb R^4$ onto the first two coordinates. This gives uniform probability in the disk with a uniform conditional circle in the other coordinates, as follows by polar coordinates in each plane. Tilting by $e^{\epsilon X_3}$ gives $p_R^0/(\pi R^2)$ on projection. Write $L_R(\zeta)$ for the spherical average of $e^{i\zeta X_1}$. By rotation for real vectors and then the power series in the bilinear square for complex vectors, the transform on the curve is
$$
 T_R(t)=\pi R^2 L_R(\sqrt{w^2-\epsilon^2}),\qquad
 |T_R(t)|\le\pi R^2 e^{R B(t)},\qquad
 B(t)=|\operatorname{Im}\sqrt{w^2-\epsilon^2}|.
 \tag{4}
$$
The spherical average is even and entire, so $T_R$ is entire. For $|w|\ge 2\epsilon$ we have
$$
 B(t)\le (1+C\epsilon^2/|w|^2)|\operatorname{Im}w|.
 \tag{5}
$$
Indeed expand $w(1-\epsilon^2/w^2)^{1/2}$ and use $|\sin(n\theta)|\le n|\sin\theta|$ for its inverse powers. On each compact set avoiding $\pm i$, (3) gives $|\operatorname{Im}w|\le(1-c_K)H$ for some $c_K>0$, including the real line where both sides vanish. This follows by bounding the coefficient of $y^2$ in (3) below and using $\operatorname{Im}w=2xy$. Thus $B$ has a strict fractional saving over $H$ on that compact set for sufficiently small $\epsilon$.

## 4. Constructing the weight

We need a cutoff $\chi$ equal to one near the real band, zero near $\pm i$ and outside a compact set. The correction to $-\chi T_R$ will solve a weighted $\bar\partial$ equation. Consequently the weight must permit the growth of $T_R$ where the cutoff changes, while being strictly negative on the band.

Here are precise targets. For some $a<b<\xi$, $0<d<1$ and $\epsilon>0$, and **arbitrarily small** $\eta>0$ after fixing these numbers, we construct a smooth cutoff $0\le\chi\le1$ of the indicated kind and a continuous subharmonic weight $W$ on $\mathbb C$ with
$$
 \begin{aligned}
 W&<-b &&\text{on }[-T,T],\\
 W&\le (1-d)H+\eta &&\text{everywhere},\\
 B&\le (1-d)H &&\text{on }\operatorname{supp}\chi,\\
 W&\ge B &&\text{on }\operatorname{supp}\bar\partial\chi .
 \end{aligned} \tag{6}
$$
Here and below $B$ is from (4), distinct from the initial obstacle $B_\xi$.

First construct an auxiliary subharmonic function $U$ on the $w$-plane. For any required depth $C_0>0$, choose a smooth $0\le b_0\le1$ supported in $[-2,2]$ and equal to one on $[-1,1]$. Put $b_M(u)=C_0 b_0(u/M)$ with $M>1+T^2$ large, and let
$$
 U(u+iv)=|v|-(P_{|v|}*b_M)(u),\qquad
 P_s(u)=\frac{s}{\pi(s^2+u^2)}
$$
with continuous boundary values $-b_M$ at $v=0$. The inward normal derivative of the Poisson extension in the upper half-plane at the real line is $O(C_0/M)$ uniformly, by rescaling and the integrable Fourier transform of the derivative multiplier $|\omega|\widehat b_0(\omega)$. Hence the upward derivative of $U$ jumps by a positive amount across the real line. This proves subharmonicity since $U$ is harmonic on either side. We have $U\le|\operatorname{Im}w|$, $U=-C_0$ on $[1,1+T^2]$ and, for $|w|\ge4M$,
$$
  U(w)\ge (1-C C_0 M/|w|^2)|\operatorname{Im}w|.
 \tag{7}
$$
This last inequality follows directly from the kernel.

Take symmetric $v$ from (2), $C_0=\xi$ and a small $0<\lambda<1$ with $(1-\lambda)\xi>b>a$. Set
$$
 W_0=(1-\lambda)\max\{v,U(w)\}+\lambda H .
$$
This is subharmonic and at most $H$. We select two types of transition region.

* For a sufficiently large fixed $L>2T+4$, throughout $L\le|t|\le 2L$ we have $W_0\ge(1+\gamma)|\operatorname{Im}w|$ for some $\gamma>0$. In fact (3) gives $H\ge(1+c/L^2)|\operatorname{Im}w|$ there with an absolute $c>0$, and the loss in (7) is $O_{\xi,M}(L^{-4})$.
* Apply the lemma at $i$ with a small enough constant, using (3) and evenness. On a pair of arbitrarily small circles of the same radius $r<1/4$ about $\pm i$ we can arrange $W_0\ge(\lambda/2)H$. Take $r$ small enough that $|\operatorname{Im}w|\le(\lambda/16)H$ there, since $|w|=O(r)$ and $H\asymp\sqrt r$.

Let $K=\{|t|\le 2L,\ |t-i|\ge r/2,\ |t+i|\ge r/2\}$. Choose a small $\delta>0$ such that $W_*=(1-\delta)W_0$ still satisfies $W_*<-b$ on the real band, still has outer gain at least $\gamma/2$ and inner lower bound at least $(\lambda/3)H$, and $|\operatorname{Im}w|\le(1-2\delta)H$ on $K$. Now choose $\epsilon>0$ so small that (5) gives
$$
 B\le(1-\delta)H\ \text{on }K,\qquad
 B\le W_*\ \text{on the outer annulus},\qquad
 B<W_*\ \text{on the two small circles}.
$$
Set $d=\delta/2$. These choices precede $\eta$.

We explain the continuous regularization, to preserve the global type bound even near the real axis at infinity. Construct $U_2$ by (7) with a fresh depth and scale. Choose $0<\alpha<1$ with $(1-d)(1-\alpha)>1-\delta$, and put
$$
 W_2=(1-d)\big[(1-\alpha)H+\alpha U_2(w)\big]+\eta.
$$
Take the depth large enough for $W_2<-b$ on the band for $\eta\le1$. On a fixed sufficiently large annulus $L'\le |t|\le 2L'$, $L'>3L$, (7) ensures $U_2(w)\ge0$, so $W_2\ge(1-\delta)H+\eta$ there. Inside $|t|\le 2L'$ convolve $W_*$ with a sufficiently small smooth radial probability kernel. Its convolution $W_h$ satisfies
$$
 W_*\le W_h\le(1-\delta)H+\eta/2,\qquad W_h<-b\ \text{on }[-T,T].
$$
The first inequality uses the submean property, the second uniform continuity of $H$ on the enlarged compact disk. The band inequality uses upper semicontinuity and compactness. Take $W=\max(W_h,W_2)$ inside, continuing by $W_2$ outside. They agree in the required collar since $W_h\le W_2$ there.

Thus $W\ge B$ throughout the outer annulus and on open neighborhoods of the two small circles by strictness and continuity there. Take a radial cutoff in the outer annulus times two cutoffs around the nodes transitioning in sufficiently thin annuli about the chosen circles. Its support is in $K$. This proves (6).

## 5. Entire correction on the curve

We use [Hörmander's weighted estimate, Theorem 4.4.2, (4.4.5)](https://www.math.ens.psl.eu/~benoist/refs/Hormander.pdf#page=103). On $\mathbb C^n$ with plurisubharmonic $\phi$, a $\bar\partial$-closed $(0,1)$ form $g$ with finite right side admits $\bar\partial u=g$ and
$$
 \int |u|^2 e^{-\phi}(1+|z|^2)^{-2}\,dV
 \le \int |g|^2 e^{-\phi}\,dV . \tag{8}
$$
In one dimension use $\phi=2RW$, $g=T_R\bar\partial\chi/w$. The right side is $O(R^4)$ by (4) and (6) since the support is compact away from the zeros of $w$. Then
$$
 G=-\chi T_R+w u
$$
is entire by the distributional Cauchy–Riemann equation. Near the nodes $u$ is holomorphic, so $G(\pm i)=0$. Near the real band $T_R+G=wu$ with $u$ holomorphic there. By (6), (8) and the mean inequality on fixed small disks around points of the band,
$$
 \sup_{[-T,T]}|T_R+G|\le C R^2 e^{-bR}. \tag{9}
$$
On the whole plane there are constants $C,N$ independent of $R\ge1$ such that
$$
 |G(t)|\le C(1+R+|t|)^N
            \exp\big(R[(1-d)H(t)+\eta]\big).
 \tag{10}
$$
Indeed apply the mean inequality for $|G|^2$ using (8) for $u$ and (4), (6) for $\chi T_R$. Disks of radius $(1+R)^{-2}(1+|t|)^{-4}$ have $O(1/R)$ oscillation of $H$ because $H^2$ has Lipschitz bound $C(1+|t|)^3$ on a unit neighborhood by its formula. All reciprocal areas and weight factors other than the exponential are polynomial. Average $G$ under $t\mapsto-t$ and $G(t)\mapsto\overline{G(\bar t)}$. This preserves (9)–(10), the node zeros, and gives an even entire function real on the real line.

## 6. Extension to two variables and positivity

Write $z=(z_1,z_2)\in\mathbb C^2$,
$$
 P(z)=z_1^4-z_1^2-z_2^2,\qquad
 G_0(z)=G(\sqrt{z_1^2-1}).
$$
Evenness makes $G_0$ entire. On $P=0$ it represents the desired curve data. In particular $G_0(0)=0$. Simply extending by this formula gives no useful global estimate away from the curve. Instead, on the tube $|P|\le R^{-2}$ one has
$$
 |G_0(z)|\le C(1+R+|z|)^N e^{R[(1-d)|\operatorname{Im}z|+\eta]}.
 \tag{11}
$$
Indeed one can choose $t=\pm\sqrt{z_1^2-1}$ so $|z_2-z_1t|\le R^{-1}$ by factoring $P$. Then $H(t)=|\operatorname{Im}(z_1,z_1t)|\le|\operatorname{Im}z|+R^{-1}$ and $|t|\le1+|z|$.

Take a smooth function $\rho$ on $\mathbb C$, equal to one near zero and supported in $|\zeta|\le1$. Put $\beta(z)=\rho(R^2P(z))$. Use (8) on $\mathbb C^2$ with
$$
 \phi=2R(1-d)|\operatorname{Im}z|+m\log(1+|z|^2),\qquad
 g=G_0\,\bar\partial\beta/P .
$$
Here $m$ is a sufficiently large fixed integer. The weight is plurisubharmonic by convexity for its first summand and the standard logarithmic potential for its second. The form is smooth and closed, vanishing near $P=0$. Where its numerator has nonzero cutoff derivative, $1/|P|\le C R^2$ and $|\bar\partial\beta|\le C R^2(1+|z|)^3$. By (11) the right side of (8) is bounded by $C(1+R)^{N'}e^{2R\eta}$, for instance with $m>N+6$. The exponent $N$ here is from (11). Let $u_2$ be a solution from (8). Then
$$
 F=\beta G_0-Pu_2
$$
is entire and agrees with $G_0$ on the whole curve, including the singular point, since $u_2$ is holomorphic near $P=0$. Using (8), (11) and the mean inequality for $F$ on balls of radius $(1+R)^{-1}$ gives
$$
 |F(z)|\le C(1+R+|z|)^{N''}e^{R[(1-d)|\operatorname{Im}z|+\eta]} .
 \tag{12}
$$
Replacing $F$ by its average with $\overline{F(-\bar z)}$ preserves its curve values by the symmetry of $G_0$ and gives the Fourier symmetry of a real correction.

Choose a fixed smooth nonnegative probability bump $\psi$ on the unit disk. The inverse transform of $F\widehat\psi$ is a real smooth function $q_R$ supported on $|X|\le (1-d)R+1$, with
$$
 \int q_R=0,\qquad \|q_R\|_\infty\le C(1+R)^{N''}e^{R\eta}.
 \tag{13}
$$
Indeed the integral follows from $F(0)=0$ and the norm bound from the real-axis Fourier integral. For support, integration by parts gives $|\widehat\psi(z)|\le C_j(1+|z|)^{-j}e^{|\operatorname{Im}z|}$ for every $j$. Shift the inverse integral to $\operatorname{Im}z=-sX/|X|$ and let $s\to\infty$ for $|X|>(1-d)R+1$. The same decay justifies each contour shift and smooth inversion.

On the whole support of $q_R$, every translate $X-Y$ with $|Y|\le1$ satisfies $|X-Y|\le(1-d/2)R$ for large $R$. The angular integral in §3 gives $I_0(u)\ge e^{u/2}/3$ for $u\ge0$. Consequently
$$
 (p_R^0*\psi)(X)\ge \tfrac13 e^{cR},
 \qquad c=\tfrac{\epsilon}{2}\sqrt{1-(1-d/2)^2}>0
$$
there. Take $\eta<c$ in (6). By (13), $p_R^0*\psi+q_R$ is nonnegative everywhere for sufficiently large $R$. It is smooth, supported in the radius-$(R+1)$ disk and of total mass $\int p_R^0\ge\pi R^2$. On the band its Fourier transform is $(T_R+G)\widehat\psi(k(t))$. Equation (9) gives attenuation $\le e^{-aR}$ after division by the mass, as claimed.

## 7. The tail and the two-sided algorithm

Given any $\gamma>0$ choose $T>1$ large enough that $\gamma(1+T^2)/2>a$ before the band construction. Use a second independent sphere projection as in §3, now with radius $\gamma R$ and tilt parameter $1+T^2$, normalized to a probability. For $|t|\ge T$ its unnormalized transform in the spherical probability convention has modulus at most one, since $w\ge1+T^2$ makes the spherical frequency real. Its normalizing mass is at least $c_0 e^{\gamma R(1+T^2)/2}$ by restricting to $X_3\ge\gamma R/2$, a cap of fixed positive probability $c_0$. Convolving with the band probability therefore gives $M\le e^{-aR}$ on the entire real axis for large $R$. Each probability factor separately has transform bounded by one there. The radius is $(1+\gamma)R+1$. This proves $\xi_*\ge a/(1+\gamma)$. Letting $\gamma$ decrease to zero and $a$ increase to the feasible $\xi$ proves (1).

We finish by specifying the finite tests and termination. For a rational input tolerance $e>0$ enumerate the tests below with increasing precision and size, interleaving all finite tasks. Keep 0 as an initial lower bound. Stop once certified rational upper and lower bounds differ by less than $e$.

**Upper.** Enumerate positive rationals $\xi$ and indices $j$. Compute enclosures of $V_j(i)$ to arbitrary absolute precision. If the upper endpoint is strictly negative, keep $\xi$ as an upper bound. This succeeds eventually for every rational $\xi>\Xi$ by (1) and monotonicity of feasibility. Here are concrete precision rules. Put $Q=1+\sum_{l=1}^j r_l$. On the disk of radius $Q$, a modulus of continuity for $B_\xi$ is
$$
 \omega(h)=\sqrt{10(1+Q)^3 h}+(2\xi+6+12Q^2)h .
$$
This follows by estimating each factor in $H^2$ and the second polynomial expression with $|y|$. Through the recursion, the same modulus holds for $V_l$ on radius $Q-\sum_{m=1}^l r_m$, since averaging translates and minimum preserve it on these nested disks. Replace each circle average of radius $r_l$ by $n$ equidistant points. Each such step adds at most $\omega(7r_l/n)$ to the uniform error since both operations are nonexpansive. Choose $n$ so their sum is small, and evaluate the resulting finite expression with rational interval arithmetic. Square roots use the nonnegative domain, clipping lower bounds at zero as needed. Trigonometric functions and $\pi$ can be enclosed by their convergent series with remainder bounds.

**Lower.** Enumerate rational $S,b>0$ and rational finite probability lists of rational atoms in the open disk of radius $S-\sqrt2 b>0$. Convolve the atomic probability with the uniform probability on $[-b,b]^2$. This is a probability supported within radius $S$. For positive rational $a'$ certify, whenever strict, the inequality
$$
 \sup_{t\in\mathbb R}
 \left|\sum_j p_j e^{ik(t)\cdot X_j}
 \operatorname{sinc}(b k_1(t))\operatorname{sinc}(b k_2(t))\right|
 < e^{-a'S},\qquad
 \operatorname{sinc}(z)=\frac{\sin z}{z},\quad\operatorname{sinc}(0)=1 .
$$
Then keep $a'$ as a lower bound by §1. The tail $|t|>A$ is bounded by $1/(b\sqrt{1+A^2})$. On $[-A,A]$ use a rational grid with Lipschitz bound $S(2+2A)$ from the support and $k'$, and enclose the evaluations by elementary series. Enumerate increasing $A$, mesh refinements and precisions to detect strict inequality.

For every $0<a'<\Xi$ the definition of $\xi_*$ gives a radius $R$ and a probability with $M<e^{-a'R}$. Increase the radius slightly to a rational $S$ keeping the strict inequality. Choose a sufficiently small rational $b>0$ so $R<S-\sqrt2 b$. Convolution with the box preserves the strict bound and gives the same uniform tail bound for every atomic approximation. On the fixed remaining compact frequency set one can approximate the original measure uniformly in its transform by rational atoms and masses, by subdividing the disk and using uniform continuity. Thus a strict lower witness occurs. Both sides of the algorithm converge in the required sense, completing the certified procedure.

