# A dilation criterion for finite optimal trapping

This is a partial result for [PC-91550](https://github.com/OpenRSI-Foundation/physics-commons/issues/15677). Use the [fixed continuum reduction of Zhang and Cui, §§1–2](https://github.com/DelicateNorman/impulse-trapping-mass-budget/blob/332d2554842cfd1adfaf49a32f4ffa2df0a0f985/proof.md). For a finite nonnegative Borel measure $\mu$ on $[0,\infty)$ let
$$
 H_\mu=-\partial_x^2-4\mu \quad\text{on }\mathbb R,\qquad
 J(\mu)=\sum_i|\psi_i(-1)|^2,\qquad
 D(\mu)=\sum_i(1-2\kappa_i)|\psi_i(-1)|^2 ,
$$
where $H_\mu$ is defined by its form on $H^1$, and the normalized bound states have energies $-\kappa_i^2<0$. Let $V(T)=\max_{\mu([0,\infty))\le T}J(\mu)$ for $T>0$. The original budget is $T=1$. Zhang and Cui show that the original question is equivalent to existence of a finite-support maximizer for that budget. They show that any such maximizer uses all the mass and satisfies $D\ge0$. The reduction and compactness for other fixed budgets follow from the same argument or by scaling the exterior observation distance.

**Theorem.** Let $\mu$ be any maximizer at a fixed budget $T>0$.

1. At the origin its point spectral measure $\sigma$ satisfies
$$
 \sum_{n=0}^\infty
 \left(2^n\sigma([-4^{-n},-4^{-n-1}))\right)^3<\infty,\qquad
 \sigma([-r^2,0))=o(r)\quad(r\downarrow0).
 \tag{1}
$$
2. If $D(\mu)>0$, then $\mu$ has finite support. In particular the answer to the original question is affirmative if even one maximizing measure at $T=1$ has $D>0$.
3. The function $V$ is locally Lipschitz. At any budget where $V'(T)>0$ exists, **every** maximizer has finite support. This gives finite attainment at a set of budgets of positive Lebesgue measure.

The argument treats unbounded support and bound states accumulating at threshold. It does not prove $D>0$ at the specific budget in the question.

## 1. Basic estimates and dilation

Write $R(z)=(H_\mu-z)^{-1}$ and take point kernels by the $H^{-1},H^1$ pairing. For a point $b$ in a free exterior half-line, including its endpoint, the diagonal $m_b(z)=R(b,b;z)$ satisfies
$$
 m_b(z)=\int\frac{d\sigma_b(E)}{E-z},\qquad
 \operatorname{Im}m_b(z)=(\operatorname{Im}z)\|R(z)\delta_b\|_2^2
 \ge -\operatorname{Im}\sqrt{-z}\,|m_b(z)|^2
 \tag{2}
$$
in the upper half-plane, taking $\operatorname{Re}\sqrt{-z}>0$. Indeed on the free exterior side the kernel is $m_b(z)\exp(-\sqrt{-z}\,|x-b|)$. The measure is obtained by applying the spectral theorem to $(H_\mu+c)^{-1/2}\delta_b$ with $c$ large and multiplying by $E+c$. The one-dimensional form estimate $\|u\|_\infty^2\le\|u\|_2\|u'\|_2$ makes this vector well defined. In particular for $z=i r^2$, (2) gives
$$
 \sigma_b([-r^2,r^2])\le 2\sqrt2\,r,\qquad
 \int_{[0,\infty)}\frac{d\sigma_b(E)}{E+r^2}\le C/r .
 \tag{3}
$$
The second assertion follows by dyadic summation. The constant is independent of the exterior endpoint and the potential. For $\sigma=\sigma_0$, the negative part is discrete, of weights $|\psi_i(0)|^2$, and
$$
 J(\mu)=\int f(E)d\sigma(E),\qquad
 f(E)=e^{-2\sqrt{-E}}\mathbf 1_{\{E<0\}},
$$
with the exponential evaluated only at negative energies. There is no eigenvalue at zero, by the free left side and uniqueness for the equation with a measure coefficient.

Define $\mu_s$ by multiplying all masses by $s$ and dividing positions by $s$. Dilation gives
$$
 J(\mu_s)=s\sum_i e^{-2s\kappa_i}|\psi_i(0)|^2,\qquad
 \left.\frac{d}{ds}J(\mu_s)\right|_{s=1}=D(\mu).
 \tag{4}
$$
On bounded mass sets the expansion near 1 has a uniform quadratic error by (3) and $\kappa_i\le2\mu([0,\infty))$, which follows from the form estimate. Thus $D\ge0$ at any maximizer. The functionals $J,D$ are continuous under vague convergence at bounded mass, by the point-resolvent argument in §2 of the fixed paper. For $D$ the negative spectral test merely has an additional bounded factor $1-2\sqrt{-E}$ on the common bounded negative spectrum. This also gives existence at all fixed budgets.

## 2. A threshold estimate forced by optimality

Write $\sigma_t$ for the origin measure of $H_t=H_\mu-4t\delta_0$, $t>0$. Scaling back by $T/(T+t)$ and using (4) shows
$$
 J(\mu+t\delta_0)\le (1+t/T)J(\mu).
 \tag{5}
$$
We claim
$$
 \int_{E<0}\int_{s\ge0}
      \frac{d\sigma(E)\,d\sigma(s)}{s-E}<\infty .
 \tag{6}
$$
Here and below the letter $s$ in spectral integrals is a spectral variable.

Use the rank-one divided difference first for $f_\epsilon=f\chi_\epsilon$, where $0\le\chi_\epsilon\le1$ decreases continuously from 1 on $(-\infty,-2\epsilon]$ to 0 on $[-\epsilon,\infty)$. Then
$$
 \int f_\epsilon\,d(\sigma_t-\sigma)=
 4t\iint\frac{f_\epsilon(E)-f_\epsilon(s)}{s-E}\,
                  d\sigma_t(E)d\sigma(s).
 \tag{7}
$$
Set the quotient to zero on the nonnegative diagonal. For a normalized eigenstate $\phi$ of $H_t$ at $E<0$,
$\phi=4t\phi(0)(H_\mu-E)^{-1}\delta_0$. Indeed $E$ cannot also be a negative eigenvalue of $H_\mu$, as testing against its eigenstate would give a zero product of two nonzero left amplitudes. Thus $1=4t\int d\sigma(s)/(s-E)$. The analogous formula with the roles reversed uses $-4t$. Multiplying these identities by the corresponding spectral weights times $f_\epsilon$ proves (7). Each of the two outer sums before subtraction is finite.

On $E,s<0$ the divided difference in (7) is bounded below by $-2/(\sqrt{-E}+\sqrt{-s})$, since $f$ is increasing there and the cutoff is decreasing. This lower bound is uniformly integrable against the two negative measures for $0<t\le1$. In fact the mass of the square $\max(\sqrt{-E},\sqrt{-s})\le r$ is $O(r^2)$ by (3), so the dyadic annuli sum geometrically. Both opposite-sign portions in (7) are nonnegative. Letting $\epsilon\downarrow0$, (5), (7) and Fatou give a uniform upper bound on
$$
 \int_{E<0}\int_{s\ge0}\frac{f(E)}{s-E}\,d\sigma(E)d\sigma_t(s).
$$
In this expression the roles of $E,s$ have been exchanged. By the rank-one resolvent identity the measures $\sigma_t$ converge vaguely to $\sigma$ as $t\downarrow0$, also following from form convergence. Restrict first to continuous compact cutoffs inside $s>0$, then increase to that half-line. There is no mass at zero, and $f$ is bounded below by a positive number on the bounded negative spectrum. This proves (6).

Set $N_r=\sigma([-r^2,-r^2/4))$, $Q_r=\int_{s\ge0}d\sigma(s)/(s+r^2)$. We need
$$
 Q_r\ge c\,N_r^2/r^3 .
 \tag{8}
$$
Take a fixed nonnegative smooth test $\chi$ supported inside $(1,2)$ with integral one, and average $m_0(r^2u+i\epsilon r^2)$ against $\chi(u)du$ for $0<\epsilon<1$. The negative spectral part has real part at most $-c_1N_r/r^2$, and its imaginary part tends to zero for fixed $r$. The absolute value of the averaged positive spectral part is at most $C Q_r$. Indeed
$$
 \left|\int\frac{\chi(u)}{v-u-i\epsilon}\,du\right|\le C/(1+v)
 \quad (v\ge0).
$$
For $v\le4$ this follows by subtracting $\chi(v)$ on $|u-v|\le1$ and integrating the constant on that symmetric interval. For $v>4$ use separation. If $C Q_r\ge c_1N_r/(2r^2)$, (8) follows from $N_r\le C' r$. Otherwise the average has modulus at least $c_1N_r/(2r^2)$. Averaging (2) and using Cauchy–Schwarz shows that its imaginary part is at least $r(c_1N_r/(2r^2))^2$. Let $\epsilon\downarrow0$ and use the positive-part bound to get (8).

Finally (6) dominates $\sum_{r=2^{-n}}N_r Q_r$ for $n\ge0$. This proves the series assertion in (1), and geometric summation of the shells gives the little-oh assertion.

## 3. Truncation if there are infinitely many bound states

Write $M(R)=\mu([R,\infty))$ and $\nu_R=\mu|_{[0,R)}$. We prove that if there are infinitely many negative eigenvalues, there are $R\to\infty$ with $M(R)>0$ such that
$$
 J(\mu)-J(\nu_R)\le o(M(R)).
 \tag{9}
$$
First, $\limsup_{R\to\infty}R M(R)>0$. Otherwise on a sufficiently distant half-line the form with Dirichlet boundary at $b$ is nonnegative. In fact if $M(x)\le\delta/x$ for $x\ge b$ and $u(b)=0$, integration of $(|u|^2)'$ and the half-line Hardy inequality give
$$
 \int_{[b,\infty)} |u|^2d\mu\le
 2\delta\|u'\|_2\|u/(x-b)\|_2\le4\delta\|u'\|_2^2.
$$
The Hardy bound follows by integration by parts and Cauchy–Schwarz. Imposing Dirichlet conditions at $0,b$ costs at most two dimensions and the bounded interval has only finitely many negative eigenvalues by compact embedding and the form bound. This contradicts infinitude.

We can choose $R\to\infty$ with
$$
 RM(R)\ge c>0,\qquad M(R/2)\le4M(R).
 \tag{10}
$$
Indeed the dyadic values $b_n=2^nM(2^n)$ have positive limsup. Infinitely many satisfy $b_n\ge c$ and $b_n\ge b_{n-1}/2$, since otherwise every sufficiently late exceedance of $c$ forces all its predecessors back to a fixed index to increase at least geometrically. This proves (10).

Let $k_0=64M(R)$ on this sequence. For each dyadic shell $k\le\kappa_i<2k$ with $k=2^j k_0$, $j\ge0$, we have
$$
 \sum_{\text{shell}}|\psi_i(x)|^2\le C k e^{-kR}
 \quad(x\ge R).
 \tag{11}
$$
To verify this, put $b=R/2$. The decaying solution at $\kappa\ge k_0$ on $[b,\infty)$ is proportional to a positive solution $u_\kappa$ with
$$
 \tfrac12\le e^{\kappa(x-b)}u_\kappa(x)\le2.
$$
Indeed the terminal Volterra equation for $h=e^{\kappa(x-b)}u_\kappa$ is
$$
 h(x)=1-\frac2\kappa\int_{(x,\infty)}
                (1-e^{-2\kappa(y-x)})h(y)\,d\mu(y).
$$
The integral operator has norm at most $2M(b)/\kappa\le1/8$. The fixed point solves the differential equation by differentiation in distributions and decays with its derivative. It spans the square-integrable solutions, for instance by the constant Wronskian and square integrability of both solutions and their derivatives. Hence on $[b,b+1/k]$ each $\psi_i(x)\psi_i(b)\ge c'|\psi_i(b)|^2$ on the shell. By orthonormality the squared norm of $\sum_{\text{shell}}\psi_i(b)\psi_i$ equals $\sum_{\text{shell}}|\psi_i(b)|^2$. Integrating over this interval gives $\sum_{\text{shell}}|\psi_i(b)|^2\le C k$. The exponential estimates now give (11).

Let $P_R$ be the negative spectral projection of $H_{\nu_R}$. Bessel's inequality and $|a-b|^2\ge |a|^2-2|a b|$ yield
$$
 J(\nu_R)=\|P_R\delta_{-1}\|_2^2
 \ge\sum_{\kappa_i\ge k_0}\left(
 |\psi_i(-1)|^2-2|\psi_i(-1)|\,|[(1-P_R)\psi_i](-1)|\right).
$$
Since $(H_{\nu_R}+\kappa_i^2)\psi_i=4\mu|_{[R,\infty)}\psi_i$, the latter evaluation is bounded by
$$
 |[(1-P_R)\psi_i](-1)|
   \le \frac C{\kappa_i}\int_{[R,\infty)}|\psi_i(x)|\,d\mu(x).
$$
Indeed the spectral multiplier $\mathbf 1_{\{E\ge0\}}/(E+\kappa_i^2)$ for $H_{\nu_R}$ has point kernel from $-1$ to any $x\ge R$ bounded by $C/\kappa_i$ by (3) and Cauchy–Schwarz. Both points lie on free exterior half-lines. The multiplier acts from $H^{-1}$ to $H^1$ at each fixed $\kappa_i>0$ by the shifted form norm, so pairing against the measure is legitimate. The equality at a possible negative eigenvalue of the truncated operator causes no division there.

By (11) and Cauchy–Schwarz the error sum on one shell is at most
$$
 C M(R)e^{-kR/2}
       \left(\sigma([-4k^2,0))/k\right)^{1/2}.
$$
For each fixed $j$ the square root tends to zero by (1), and it is bounded by (3). The exponential is at most $\exp(-32c\,2^j)$ by (10). Summation gives $o(M(R))$. The ignored states $\kappa_i<k_0$ have total objective at most $\sigma([-k_0^2,0))=o(M(R))$. This proves (9).

If $D(\mu)>0$, rescale $\nu_R$ by $s=T/(T-M(R))$ using (4). It remains admissible, and $D(\nu_R)\to D(\mu)$. The resulting gain is $M(R)D(\mu)/T+o(M(R))$, contradicting (9) and optimality. Thus positive dilation derivative implies finitely many negative eigenvalues.

## 4. From finitely many bound states to finite support

Suppose there are finitely many negative eigenvalues and $D(\mu)>0$. In particular the budget is saturated by (4). Take positively oriented small disjoint contours $\Gamma$ about the negative eigenvalues in the open left half-plane, and write
$$
 \mathcal I[g]=-\frac1{2\pi\mathrm i}\int_\Gamma g(z)\,dz,\qquad
 q_z(x)=R(-1,x;z),\qquad
 G(x)=4\mathcal I[q_z(x)^2].
$$
For a real signed finite measure $\eta$ let $J_\Gamma(\mu+t\eta)$ be the contribution of just the spectral clusters inside those contours. At small real $t$ it is bounded above by $J$ and equals it at zero. The resolvent Neumann expansion in the form scale gives
$$
 J_\Gamma(\mu+t\eta)
 =J(\mu)+t\int G\,d\eta+
 16 t^2\,\mathcal I\left[\iint q_z(x)R(x,y;z)q_z(y)\,
                                    d\eta(x)d\eta(y)\right]+O(t^3).
 \tag{12}
$$
This follows from boundedness of $\eta:H^1\to H^{-1}$ and uniform boundedness of $R(z):H^{-1}\to H^1$ on the contours. The products use the symmetric kernel, without complex conjugation at fixed $z$. Thus $G$ is real, continuous, and tends to zero at infinity since the $q_z$ form a compact subset of $H^1$.

For any $x\ge0$, take $\eta=\delta_x-\mu/T$. Optimality gives $G(x)\le\lambda=\int G\,d\mu/T$, with equality throughout the support by continuity. In fact
$$
 \lambda=D(\mu)/T .
 \tag{13}
$$
For this, perturb by $t\mu$ and then dilate by $1/(1+t)$. The result has budget $T$ for both signs of small $t$. Track the finite original clusters through this perturbation. In the contour formula at the origin, the old clusters stay away from zero, so the weight $s e^{-2s\sqrt{-z}}$ with $s=1/(1+t)$ is smooth in the perturbation and the form resolvent is differentiable there. Their contribution is differentiable and cannot increase to first order in either direction, even if an extra state appears near zero. By (4) and (12) this derivative is $\int G\,d\mu-D(\mu)$, proving (13). Therefore the support is compact.

Assume now that it has an accumulation point $x_0$. On arbitrarily short intervals $I$ containing $x_0$ choose a nonzero signed measure $\eta$ of total mass zero supported there with bounded density relative to $\mu$. This is possible by taking normalized restrictions to two disjoint subsets of positive mass and subtracting. Both signs are feasible for sufficiently small $t$. Write $N(x)=\eta((-\infty,x])$, supported up to endpoints in $I$. The key local estimate, uniform for $z\in\Gamma$, is
$$
 \iint q_z(x)R(x,y;z)q_z(y)\,d\eta(x)d\eta(y)
 =\int_I q_z(x)^2 N(x)^2dx +O\left(|I|\int_I N(x)^2dx\right).
 \tag{14}
$$

Here is a kernel justification including possible atoms. With $R_0$ the free resolvent,
$$
 R=R_0+4R_0\mu R_0+16R_0\mu R\mu R_0 .
$$
The free kernel is $\exp(-\sqrt{-z}|x-y|)/(2\sqrt{-z})$. It and its first partial derivatives are uniformly bounded on the contours. The kernel of $R$ is bounded by the form estimate and the uniform $H^{-1}$ norm of point evaluation. The last two terms therefore have bounded weak first and mixed partial derivatives, differentiating the two outer free factors separately. The free mixed derivative is the diagonal delta plus a bounded function. The same calculation with one argument fixed shows that $q_z$ is uniformly Lipschitz. Thus
$$
 \partial_x\partial_y\big(q_z(x)R(x,y;z)q_z(y)\big)
     =q_z(x)^2\delta_{x=y}+B_z(x,y),\qquad |B_z|\le C.
$$
The identity follows by the product rule, or approximation of the Lipschitz factors by smooth ones. Integrating twice by parts against $N$ yields (14), since $\|N\|_1^2\le |I|\|N\|_2^2$. One may mollify $\eta$ first. Its primitives converge in $L^2$ on a common compact interval and the continuous kernel pairs converge by weak convergence and bounded total variation.

The first variation in (12) vanishes. By (14) its quadratic coefficient is
$$
 4\int_I G(x)N(x)^2dx+O(|I|\|N\|_2^2)>0
$$
for sufficiently short $I$, since $G(x_0)=\lambda>0$ and $N$ is nonzero in $L^2$. This contradicts maximality. The compact support has no accumulation point and hence is finite.

## 5. Varying the budget

Formula (4) on the unit budget class represents $V(T)$ as the maximum of a family of functions of $T$ with uniformly bounded derivatives on compact subsets of $T>0$. Thus it is locally Lipschitz. At a differentiability point the graph obtained by dilating any maximizing measure touches $V$ from below, giving $T V'(T)=D(\mu)$. This proves part 3. The function is nondecreasing, tends to zero at the origin by (3)–(4), and is strictly positive at every positive budget by the single atom. Absolute continuity on compact intervals therefore gives a positive-measure set of budgets with $V'(T)>0$.

A useful test for the remaining case follows from Jensen's inequality. If a maximizer at budget 1 has $D=0$, its objective weights have mean decay rate $1/2$. Hence
$$
 V(T)\ \ge\ T e^{1-T} V(1)\qquad (T>0).
 \tag{15}
$$
Indeed divide (4) by $T J(\mu)$ and average $\exp(2(1-T)\kappa_i)$ with those weights. An upper bound at even one budget violating (15) would suffice. No such upper bound is claimed here.

**Status.** This rules out both infinitely many negative states and infinitely many support points when the dilation derivative is positive. The fixed paper proves the continuum reduction, the one-defect optimum, a strict improvement by two defects, and necessary conditions for finite maximizers. The criterion above leaves open whether all maximizers at $T=1$ could have zero derivative and infinite support.
