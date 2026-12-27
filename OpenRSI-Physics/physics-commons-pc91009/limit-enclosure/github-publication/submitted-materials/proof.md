# Supplement to the limiting surface ambiguity from consecutive Love numbers

This note gives details for [the submitted solution of PC-91009, issue 9878](https://github.com/OpenRSI-Foundation/physics-commons/issues/9878) to [Zhang and Cui's question, issue 9001](https://github.com/OpenRSI-Foundation/physics-commons/issues/9001). Sections 1–6 below expand the existing proof, including the oscillation lemma from [Zhang and Cui, §§2–5](https://github.com/DelicateNorman/tidal-envelope-inference/blob/ff0f82435c6cf0ea3935fcf36efb35ccdd2c3657/proof.tex), the exact inverse step and computability. The proposal established the exponential scale and separate bounds. The variational identity and convergence were already given in the submitted solution. Sections 7–9 include the numerical derivation in the mathematical text and give a tighter enclosure with a new cell estimate.

## Result and notation

All planets have unit radius and mean density. Their positive absolutely continuous nonincreasing densities are constant on $[4/5,1]$, with central density at most twice the surface density. Write $D_L$ for the supremum of the absolute surface density difference at identical potential Love numbers of degrees $2,\ldots,L+1$. Use depth $s=-\log r$, $d=\log(5/4)$ and
$$
 x=e^{-2s}=\frac8{25}(1+\cos\theta),\qquad z=e^{i\theta},\qquad
 0\le\theta\le\pi,\qquad a=\tfrac14,\qquad
 d\sigma=\frac{d\theta}{\pi},\quad d\omega=P_a\,d\sigma,\quad
 P_a=\frac{1-a^2}{|1-az|^2}.
$$
The interval for $\theta$ parameterizes depths $d\le s\le\infty$. Let $\nu$ be a finite positive measure on the finite depths, equivalently on $[0,\pi)$. Define
$$
 K(s,t)=e^{-3|s-t|/2},\qquad
 G(\nu)=\sum_{j=1}^\infty\frac1j
 \int\prod_{i=1}^j K(s_i,s_{i+1})\,d\nu^{\otimes j},\qquad s_{j+1}=s_1,
$$
$$
 \mathcal E(\nu)=\exp\int\log\!\left(\frac{d\nu_{\rm ac}}{d\omega}\right)d\omega,\qquad
 b=\log 2.
$$
The geometric mean is zero if the log integral is $-\infty$. The result, with the improved interval, is
$$
 \boxed{\displaystyle
 C=\lim_{L\to\infty}4^L D_L=\frac12\sup_{G(\nu)\le b}\mathcal E(\nu),
 \qquad 0.298599786<C<0.298599787 .}                                  \tag{1}
$$
The interval bounds the limit. It supplies no error rate at a fixed finite degree.

## 1. From physical densities to the cost

Write
$$
 p(s)=\rho(e^{-s}),\qquad
 B(s)=3\int_0^\infty e^{-3v}p(s+v)\,dv,\qquad q=3p'/B,\qquad
 d\nu=q(s)\,ds/3 .
$$
Thus $B(0)=1$, $B\ge p$ and $\nu$ has mass at most $\int p'/p\le b$. For $n=3+2j$ the normalized data in the question are
$$
 Y_n(s)=\int_s^\infty e^{-n(t-s)}(q(t)+Y_n(t)^2)\,dt,\qquad
 m_j=p(0)+Y_n(0)/3.                                                   \tag{2}
$$
For $j\ge1$, $m_j=n k_{j+1}/(3(1+k_{j+1}))$. Since $B'=3(B-p)$, the function $Y_3=3(1-p/B)$ solves $Y_3'=3Y_3-Y_3^2-q$ and vanishes at infinity. It is between zero and $3/2$, so integration gives (2) at $n=3$ and $m_0=1$. For $n\ge3$ iteration from zero is increasing and bounded above by $Y_3$. Two solutions tending to zero have a difference satisfying a homogeneous linear equation with coefficient eventually at least $n/2$, hence coincide. Integration of $Y_n'=nY_n-Y_n^2-q$ gives
$$
 (n-3/2)\int_0^R Y_n\le Y_n(R)-Y_n(0)+\int_0^R q.
$$
In particular $Y_n$ is integrable and the physical measurements and the data $m_j$ for $j=1,\ldots,L$ are equivalent since $3m_j\le3<n$.

Conversely let $\nu$ be absolutely continuous, supported in $[d,\infty)$, of mass $m<1$. Set the central value temporarily to one. The mapping
$$
 p\ \longmapsto\ 1-\int_s^\infty B(v)\,d\nu(v)
$$
is a contraction in supremum norm preserving $1-m\le p\le1$. Its fixed point has the desired monotonicity, central limit and envelope, and $p'=B\,d\nu/ds$. Returning to radius preserves absolute continuity including the center, since the integral of $p'$ transforms into the primitive of the integrable radial derivative. Division by $B(0)$ sets the mean to one and leaves $\nu$ and the density contrast unchanged.

To check the contrast exactly, insert the equation for $p$ into the integral for $B$,
$$
 B(s)=1-\int_s^\infty(1-e^{-3(v-s)})B(v)\,d\nu(v).
$$
Substitute successively in $p(0)$ before mean normalization. On $s_1<\cdots<s_j$ the order-$j$ term has sign $(-1)^j$ and integrand $\prod_{i<j}(1-e^{-3(s_{i+1}-s_i)})$. This is $\det[K(s_i,s_k)]$ by subtracting $K(s_i,s_{i-1})$ times row $i-1$ from row $i$ in decreasing order. Thus the integral equals $1/j!$ times the full determinant integral. For finite atomic measures the determinant integrals, with repeated points giving zero, produce $\det(I-W^{1/2}KW^{1/2})$ with $W$ the diagonal of masses and $K$ evaluated at those atoms. The principal minors show positivity of the weighted kernel, whose trace is $m<1$. Expanding the negative log determinant gives exactly $G$. Determinants lie in $[0,1]$, and the cost tail after $J$ is at most $\sum_{j>J}m^j/j$. Finite approximation on compact depth intervals and then removal of the depth cutoff prove
$$
 \frac{p(0)}{p(\infty)}=e^{-G(\nu)}.                                   \tag{3}
$$
The contrast constraint is therefore $G\le b$.

The cost increases in the order on measures by its series. For the same finite support, interchange the factors in the determinant to use $K^{1/2}WK^{1/2}$, linear in the masses. Convexity of minus log determinant follows from the second derivative $\operatorname{tr}(A^{-1}H A^{-1}H)\ge0$ for a symmetric direction at a positive definite matrix. Joint atomic approximation proves convexity of $G$ on all measures with mass below one. Two continuity facts will be useful.

* If masses are at most $m_0<1$, telescoping each cyclic product of measures gives
$$
 |G(\nu)-G(\mu)|\le\frac{\|\nu-\mu\|_{\rm TV}}{1-m_0}.
$$
Weak convergence with uniformly small depth tails also suffices, by cutting off each fixed cycle on a compact depth interval, then using the uniform series tail.
* For weak convergence in the compactified angle interval, discard any atom of the limit at $\pi$. The remaining cost is at most the liminf of the costs. Indeed localize finitely many cycles by a product of continuous cutoffs in $[0,1]$ supported away from $\pi$. Their integrands are bounded continuous on the compact product, and the product measures converge weakly by approximation with sums of separated continuous functions. Then increase the cutoffs to one on the open end and let the number of cycles increase.

## 2. Uniform oscillation and the upper bound

**Oscillation lemma of Zhang and Cui.** In the notation of (2), the data are moments of an atom of mass $p(0)$ at $x=1$, the pushforward of $e^{-3s}d\nu(s)$ under $x=e^{-2s}$, and the pushforward of $\mathcal N/3$ under the same map. The positive nonlinear measure $\mathcal N$ is supported on $[d,\infty)$, has mass at most $3/2$, and satisfies
$$
 \left|\int\chi'(s)\,d\mathcal N(s)\right|\le9\|\chi\|_\infty
 \quad(\chi\in C_c^\infty(\mathbb R)).
$$
For every fixed polynomial $P$ with real coefficients and $P(-1)=0$,
$$
 \sup_{\rm planets}\left|
 \int\Re(e^{iL\theta(s)}P(e^{-i\theta(s)}))\,d\mathcal N(s)
 \right|\longrightarrow0.                                             \tag{4}
$$

Here is the proof from the [fixed proposal, §§3–4](https://github.com/DelicateNorman/tidal-envelope-inference/blob/ff0f82435c6cf0ea3935fcf36efb35ccdd2c3657/proof.tex) in the current notation. Write $\tau_c$ for translation of a measure by $c$ and $*$ for convolution. Starting at zero, iterate
$$
 \mu_s(dt)=\mathbf1_{t\ge s}e^{-3t}q(t)\,dt+
 \int_s^\infty e^{3u}\tau_{-u}(\mu_u*\mu_u)(dt)\,du .
$$
Each iterate is supported above $\max(s,d)$ because the translated sum of the two delays is at least each one. At every iteration the transform against $e^{-2jt}$ equals $e^{-ns}$ times the corresponding iterate of (2). Translation supplies $e^{2ju}$, convolution squares the transform, and $3+2j=n$. The increasing limit exists by the mass bound $y(s)=\mu_s(\mathbb R)\le(3/2)e^{-3s}$ at $j=0$. Taking the second term at $s=0$ as $\mathcal N$ gives the representation.

The measures $\mu_s$ decrease in the measure order and vary continuously in total variation, since differences are integrals over shrinking intervals. For $A(u)=e^{3u}(\mu_u*\mu_u)$,
$$
 \operatorname{Var}_{\rm TV}(A)
 \le\int_0^\infty 3e^{3u}y(u)^2\,du
 +\int_0^\infty e^{3u}(-d(y(u)^2))\le 9/4+9/2.
$$
The convolution measures also decrease, and their total variation increments equal the drops in mass. The second integral is bounded by integration by parts using $y(0)^2\le9/4$. Pair $A(u)$ with $\chi(t-u)$ and integrate by parts in $u$. The boundary cost is at most $9\|\chi\|_\infty/4$ and the remaining cost at most $\operatorname{Var}_{\rm TV}(A)\|\chi\|_\infty$. This proves the derivative inequality. One may use finite partitions to justify the product rule for this pairing.

Convolving $\mathcal N$ with compactly supported smooth probability kernels therefore gives integrable smooth functions with derivative $L^1$ norm at most 9 by duality. Their suprema are at most 9, so the limiting measure has density bounded by 9. A small interval at $d$ has uniformly small contribution to (4). At infinity use the mass bound and $P(-1)=0$. On the remaining compact interior interval use a smooth cutoff, absorb it and $P(e^{-i\theta})$ into an amplitude $g$, and take $\chi=e^{iL\theta}g/(iL\theta')$. The derivative is $e^{iL\theta}g+O(1/L)$ there since $\theta'>0$. This proves the uniform assertion.

For the upper bound, pass to nearly extremal pairs along a limsup sequence, with errors $o(4^{-L})$. Take a weak limit of their average measures $\nu$ on the compactified interval and discard any atom at $\pi$. Convexity and §1 give feasibility. The matching moments, including $m_0$, annihilate the difference tested by
$$
 F_L(x)=\sum_{k=0}^{\deg P}[z^k]P\ T_{L-k}(25x/8-1),
$$
where $T_i$ denotes the Chebyshev polynomial and $L\ge\deg P$. This is the test in (4) on the data interval. At $x=1$ its value is $(4^LP(a)+4^{-L}P(4))/2$. Thus for $P(a)>0$ the sum of the two direct terms gives
$$
 \limsup 4^LD_L\le 4\int x^{3/2}|P(z)|\,d\nu/P(a).                    \tag{5}
$$
The nonlinear errors vanish by (4), and the discarded atom has zero integrand. Choosing the pairs and the limit before $P$ keeps the same measure for all these inequalities.

For continuous real $v$ on $[0,\pi]$ approximate its even extension uniformly by cosine polynomials. Each is the boundary real part of a real-coefficient analytic polynomial, whose value at $a$ equals its $\omega$-mean. Exponentiate the analytic polynomial and approximate by Taylor polynomials uniformly on the closed disk. Multiplying by $1+z$ permits in (5) the modulus $|1+z|e^v$ and denominator $(1+a)e^{\int v\,d\omega}$ by passage to the limit.

For any finite positive $\xi$ on the compact angle interval, with $f=d\xi_{\rm ac}/d\omega$,
$$
 \inf_{v\in C([0,\pi];\mathbb R)}
 \frac{\int e^v\,d\xi}{\exp\int v\,d\omega}=\exp\int\log f\,d\omega. \tag{6}
$$
Jensen gives the lower bound. For the other direction clamp $-\log f$ to $[-N,N]$, using $N$ where $f=0$ and overriding with $-N$ on a null support of the singular part. The numerator has limsup at most one by domination by $1+f$ on the absolutely continuous part. The denominator tends to the reciprocal on the right, possibly infinity, because $\log^+ f$ is integrable. At each fixed $N$, approximation in $L^1(\xi+\omega)$ by continuous functions clamped to the same interval preserves both integrals in the limit. This proves (6), and shows upper semicontinuity under weak convergence since each test gives a continuous linear functional of $\xi$.

Use (6) for $d\xi=x^{3/2}|1+z|d\nu$. The mean under $\omega$ of $\log|1+z|$ is $\log(1+a)$ by the Poisson formula and radial approximation, dominated near $\pi$ by an integrable logarithm. Since $\sqrt x=(2/5)|1+z|$ has geometric mean $1/2$, (5) gives $\limsup 4^L D_L\le\mathcal E(\nu)/2$.

## 3. Exact correction with a possibly large common input

Fix $0<\gamma<1$. Let $X=L^1([d,\infty),e^{\gamma s}\,ds)$ and extend its elements by zero below $d$. For signed delay measures on $[0,\infty)$ use $\|\mu\|_\gamma=\int e^{\gamma t}\,d|\mu|(t)$. Translation by $s\ge0$ multiplies this norm by $e^{\gamma s}$, and convolution is submultiplicative. Write $\delta_s$ for a unit atom and $I_l$ for Lebesgue measure on $[0,l]$.

**Correction lemma.** Let nonnegative $q_L^\pm\in X$ be bounded in norm with uniformly small weighted tails. Write $h_L=q_L^+-q_L^-$. Assume
$$
 \varepsilon_L=\sup_{s\ge d} e^{\gamma s}
          \left|\int_s^\infty h_L(v)\,dv\right|\longrightarrow0.
$$
For all large $L$ one can change $q_L^\pm$ by $o_X(1)$, maintaining nonnegativity and support, so that when the changed inputs are physical,
$$
 Y_n^+(0)-Y_n^-(0)=\int e^{-ns}h_L(s)\,ds
 \qquad(n=3,5,7,\ldots).                                               \tag{7}
$$
The same two changes work for every indicated $n$. The right side uses the original seeds.

### 3.1. Volterra representation and Wronskian

For any real $q\in X$ solve
$$
 F_s=\delta_0-\int_s^\infty q(v) I_{v-s}*F_v\,dv .                     \tag{8}
$$
Iteration gives a series. The term of order $j$ integrates $(-1)^j\prod q(v_i)$ times the convolution of the $I_{v_i-v_{i-1}}$ over $s=v_0\le v_1\le\cdots\le v_j$. Its norm is bounded by $(\|q\|_X/\gamma)^j/j!$, using $\|I_l\|_\gamma\le e^{\gamma l}/\gamma$ and bounding each gap by $v_i$. For two inputs bound each unchanged factor by $|q|+|\widehat q|$ and telescope. Summing over the positions of the difference gives
$$
 \sup_s\|F_s(q)-F_s(\widehat q)\|_\gamma
 \le \gamma^{-1}\exp((\|q\|_X+\|\widehat q\|_X)/\gamma)
              \|q-\widehat q\|_X .
$$
Indeed for $j$ factors the single marked variable is unrestricted and the other $j-1$ stay ordered, giving the factorial $(j-1)!$. These estimates justify all measure integrals by testing against compactly supported bounded functions and using absolute variation. Every term after the unit atom has a density.

At Laplace parameter $n$ the equation becomes
$$
 F_s(n)=1-\int_s^\infty q(v)(1-e^{-n(v-s)})F_v(n)\,dv/n.
$$
For a physical input this equals $\exp(-\int_s^\infty Y_n)$, since the latter satisfies $F'=Y_n F$, $F''=nF'-qF$, $F(\infty)=1$ and $F'(\infty)=0$. Integrating the differential equations gives the displayed integral equation, and bounded solutions are unique by the ordered iteration. In particular $F_0(n)>0$. For two physical inputs $\tilde q^\pm$, differentiation gives
$$
 [e^{-ns}((F^+)'F^--F^+(F^-)')]'=
 -e^{-ns}(\tilde q^+-\tilde q^-)F^+F^- .
$$
Integration and division by the two initial values relate the difference of the two $Y_n(0)$ to a linear expression in the input difference with factors depending on both inputs.

For a trial pair $Q=(q^+,q^-)$ set
$$
 D_Q h=(F^+_0*F^-_0)*h,\qquad
 T_Q h=\int h(s)\,\delta_s*F_s^+*F_s^-\,ds=(I+K_Q)h .                \tag{9}
$$
Here $h$ inside a convolution denotes the measure $h(s)\,ds$. The unit-atom terms give $h$ in both expressions. All other terms are densities and every output delay is at least $d$. The two operators are bounded and Lipschitz in $Q$ on every bounded set by (8). For physical $Q$ the integrated Wronskian gives
$$
 (Y_n^+(0)-Y_n^-(0))F_0^+(n)F_0^-(n)=
        \mathcal L_n[T_Q(q^+-q^-)],
$$
where $\mathcal L_n$ is evaluation of the Laplace transform. We will solve an identity in $X$ before taking transforms.

### 3.2. Uniform inverse on a neighborhood of the seeds

Choose $B_0>d$ large, then a fixed neighborhood radius so small that the tail norms beyond $B_0$ of all trial inputs there are below $\epsilon$ with $e^{2\epsilon/\gamma}-1<1/2$. This is possible by the uniform tail assumption. For $s\ge B_0$ the ordered series for each $F_s^\pm$ has nonconstant part bounded by $e^{\epsilon/\gamma}-1$. Thus the block of $K_Q$ from the tail to itself has norm below $1/2$. No tail input can contribute to the initial interval.

On the initial interval, $K_Q$ has a uniformly bounded density kernel supported on $d\le s\le t\le B_0$ for input $s$ and output $t$. For example $F_s-\delta_0$ has density bounded by $\|q\|_1\sup_v\|F_v\|_\gamma$ since each interval density in (8) is bounded by one. The product of the two delay factors has the same type of bound by expanding one nonconstant factor at a time. A bound $A$ on the restricted kernel yields the $j$th power bound $A^j(B_0-d)^j/j!$ in ordinary $L^1$ by integrating over the ordered output simplex. This norm is equivalent to the weighted norm there. Thus the initial diagonal block of $T_Q$ has a uniformly bounded series inverse. If the two diagonal blocks are $T_1,T_2$ and the initial-to-tail block is $U$, solve $x_1=T_1^{-1}y_1$ and $x_2=T_2^{-1}(y_2-Ux_1)$. The bound on $U$ follows from (9). The inverse on $X$ is uniform, and the identity
$$
 T_Q^{-1}-T_{\widehat Q}^{-1}=T_Q^{-1}(T_{\widehat Q}-T_Q)T_{\widehat Q}^{-1}
$$
also gives a uniform Lipschitz bound.

### 3.3. The applied operator difference, including its Lipschitz constant

Write $h=h_L$, $H(s)=\int_s^\infty h(t)\,dt$ on $s\ge0$. The bound $e^{\gamma s}|H(s)|\le\varepsilon_L$ continues below $d$ since $H$ is constant there. Put
$$
 \eta_L=\varepsilon_L+\int_0^\infty e^{\gamma s}|H(s)|\,ds=o(1).
$$
Indeed the integral up to $B$ is at most $B\varepsilon_L$ and the rest at most $\gamma^{-1}\int_B^\infty e^{\gamma v}|h(v)|\,dv$ by interchanging the integrals. We show on every ball of pairs that
$$
 \|(D_Q-T_Q)h\|_X\le C\eta_L,\qquad
 \|[(D_Q-T_Q)-(D_{\widehat Q}-T_{\widehat Q})]h\|_X
             \le C\eta_L\|Q-\widehat Q\|_{X\times X}.                 \tag{10}
$$
Use the sum norm on pairs. Set $A_q(v)=q(v)F_v(q)$, a signed measure in the delay coordinate at fixed $v$. For $\|q\|_X,\|\widehat q\|_X\le R$ the estimates from (8) give
$$
 \int_0^\infty e^{\gamma v}\|A_q(v)\|_\gamma\,dv\le R e^{R/\gamma},\quad
 \int_0^\infty e^{\gamma v}\|A_q(v)-A_{\widehat q}(v)\|_\gamma\,dv
 \le(e^{R/\gamma}+R e^{2R/\gamma}/\gamma)\|q-\widehat q\|_X .
 \tag{11}
$$
For the second inequality split the difference into $(q-\widehat q)F_v(q)$ and $\widehat q(F_v(q)-F_v(\widehat q))$.

Expanding the two factors of $F$ once in (9) by (8) produces the identity, two single terms with minus signs, and one double term with plus sign. Each single term is an integral of a kernel at $v$ convolved with $A_{q^\pm}(v)$. Each double term is integrated in $v,w$ with factors $A_{q^+}(v)*A_{q^-}(w)$. The four types of kernels are as follows.

* For $D_Q$ the single kernel is $h*I_v$. Its density at $t\ge0$ is $H(\max(0,t-v))-H(t)$. Integrating the first term over $[0,v]$ costs at most $|H(0)|e^{\gamma v}/\gamma$, and over $[v,\infty)$ costs at most $e^{\gamma v}\eta_L$. The other term costs at most $\eta_L$. The double kernel is $(h*I_v)*I_w$, at most $1/\gamma$ times the single bound with the extra factor $e^{\gamma w}$.
* For $T_Q$ the single kernel is $\int_0^v h(s)\delta_s*I_{v-s}\,ds$. Its density is $\mathbf1_{[0,v]}(t)(H(0)-H(t))$. The weighted norm is at most $(1+1/\gamma)e^{\gamma v}\eta_L$.
* For $T_Q$ the double kernel is $\int_0^{v\wedge w}h(s)J_s\,ds$ with
$$
 J_s=\mathbf1_{[s,v]}*I_{w-s},\qquad
 J_s'=-\delta_s*I_{w-s}-\mathbf1_{[s,v]}*\delta_{w-s}.
$$
The indicator denotes Lebesgue density. The first interval has fixed upper endpoint $v$ after translation. The second has moving upper endpoint $w-s$. Differentiating against smooth test functions gives these signs and no other terms. Since $J_{v\wedge w}=0$, integration by parts gives $H(0)J_0+\int_0^{v\wedge w}H(s)J_s'\,ds$. The norm of $J_0$ is at most $e^{\gamma(v+w)}/\gamma^2$, and the derivative norm at most $2e^{\gamma(v+w)}/\gamma$ by the interval and translation bounds. Thus the double kernel costs at most $(\gamma^{-2}+2/\gamma)e^{\gamma(v+w)}\eta_L$.

Integrate these estimates using (11). For a difference in $Q$ the kernels are unchanged. In a double term the new factors are a sum of $(A_+-\widehat A_+)*A_-$ and $\widehat A_+*(A_--\widehat A_-)$ evaluated at the original $v,w$. Applying (11) to each factor retains the same small $\eta_L$. This proves both bounds in (10).

### 3.4. Solve for the correction

For real $z\in X$ let $z_\pm=\max(\pm z,0)$ and put $Q(z)=(q_L^++z_+,q_L^-+z_-)$. The map into the pair space is Lipschitz with constant one since the sum of the two pointwise absolute differences is the absolute difference of the arguments. On the fixed closed ball from §3.2 consider
$$
 \Phi(z)=T_{Q(z)}^{-1}(D_{Q(z)}-T_{Q(z)})h_L .
$$
The uniform inverse gives $\|\Phi(z)\|_X\le C\eta_L$. Splitting a difference of $\Phi$ at the inverse and at the applied operator gives Lipschitz constant at most $C'\eta_L$ by (10) and §3.2. For all large $L$ this is a contraction into the ball. At its fixed point $z=o_X(1)$, the corrected pair $Q=Q(z)$ is nonnegative and
$$
 T_Q(h_L+z)=D_Q h_L .
$$
The Wronskian identity and the nonzero initial factors prove (7) whenever the pair is physical. The smallness required here is that of the primitives and tails. No small norm of the common background is assumed.

## 4. Constructing matched physical pairs

Take a strictly feasible trial
$$
 d\nu=w(\theta)|B_0(z)|\,d\sigma,\qquad
 w=\frac{\sqrt x}{1-x},                                                 \tag{12}
$$
where $B_0$ now denotes a real-coefficient polynomial without zeros on the closed disk and with $B_0(0)>0$. The approximation argument in §5 will treat all measures. Fix an even trigonometric polynomial $U(v)=1+2\sum_{k=1}^m u_k\cos(kv)$ with a strictly positive minimum and $u_1$ close to one. A Fejér kernel of increasing degree mixed with a small positive constant, keeping mean one, allows $u_1$ arbitrarily close to one from below. For $N=L+2$ define
$$
 e^{i\phi}=z^N B_0(z)/|B_0(z)|,\qquad
 b_+=|B_0|U(\phi),\qquad b_-=|B_0|U(\phi+\pi).
$$
Both functions are even and real. Their difference equals
$$
 4\sum_{k\ {\rm odd}}u_k\Re\left(
 z^{kN}B_0(z)^{(k+1)/2}B_0(1/z)^{-(k-1)/2}\right).                  \tag{13}
$$
Remove the Fourier projection of this difference onto $|j|<N$ from $b_+$ alone, obtaining $\hat b_\pm$. The $k=1$ term has no such frequencies. The factors after $z^{kN}$ for fixed odd $k\ge3$ are analytic on an annulus around the circle since $B_0$ has no zeros there. Their absolutely summable Laurent tails outside $|j|\le(k-1)N$ bound the low projection in supremum norm. It vanishes as $L\to\infty$. Since $B_0,U$ are fixed with positive minima of their moduli, both adjusted functions stay positive.

Define $q_L^\pm(s)\,ds=3w\hat b_\pm\,d\sigma$. They have densities in $s$ by change of variables on the open interval, with no endpoint atoms. The measures $q_L^\pm ds/3$ converge weakly to $\nu$ by the Riemann–Lebesgue lemma applied to the finitely many nonconstant harmonics of $U$ and the uniform low projection estimate. Moreover $e^{\gamma s}w$ is integrable in angle, behaving as a constant times $(\pi-\theta)^{1-\gamma}$ near $\pi$. The bounded envelopes give uniformly small weighted tails. For each finite $s$ the unweighted primitive difference tends to zero by weak convergence and absence of atoms. On a compact depth interval these primitives have a common modulus of continuity by the absolutely continuous dominating integral. A finite mesh therefore yields uniform convergence there, also after multiplying by the bounded weight on that interval. The weighted tail estimate controls the remaining supremum. This verifies §3. The corrected inputs divided by three still converge to $\nu$ with tight tails. As $G(\nu)<b$, the continuity from §1 makes them physical for all sufficiently large $L$.

Write $\Delta$ for first minus second and $b_\Delta=\hat b_+-\hat b_-$. By (7),
$$
 \frac13\Delta Y_{3+2j}(0)=\int\frac{x^{j+2}}{1-x} b_\Delta\,d\sigma .
$$
Since $\Delta m_0=0$, subtract the $j=0$ expression. The multiplier in $\Delta m_j$ is $-\sum_{i=2}^{j+1}x^i$, of degree at most $L+1$ in $\cos\theta$ for the measured indices. The Fourier gap therefore gives exact equality of all the measurements.

In $\Delta p(0)=-\Delta Y_3(0)/3$ only the $1/(1-x)$ part of $x^2/(1-x)$ remains. As $1/(1-x)=(5/3)P_a$, the first harmonic of (13) contributes $4u_1a^N B_0(a)$ to the integral against $\omega$. For each higher odd harmonic the retained Laurent offset $j$ has weight $a^{|kN+j|-N}$ after division by $a^N$, with weight zero if $|kN+j|<N$. It is bounded by one and vanishes for fixed $j$. The same argument applies to the conjugate terms. Dominated convergence for the absolutely summable coefficients gives
$$
 \lim_{L\to\infty}4^L|\Delta p(0)|=\frac5{12}u_1 B_0(a).             \tag{14}
$$

## 5. Matching constants and density of the trial class

The geometric mean of $|B_0|$ for $\omega$ equals $B_0(a)$ by the Poisson formula for its harmonic log modulus. Since
$$
 1-x=(16/25)|1-az|^2,\qquad P_a=(1-a^2)/|1-az|^2 ,
$$
the geometric means of $\sqrt x$, $1-x$ and $P_a$ are respectively $1/2$, $(16/25)(1-a^2)^2=9/16$ and $1/(1-a^2)=16/15$. Hence $\mathcal E(\nu)=5B_0(a)/6$. Taking $u_1\uparrow1$ **after** the limit in (14) proves the matching lower bound for every trial (12).

Here are the details for passing to all feasible measures. We seek convergence both in total variation of the absolutely continuous inputs and in the integral of the logarithm of their densities relative to $\omega$.

1. Remove the singular part. It contributes nothing to the geometric mean and removal cannot increase $G$. The lower bound is automatic for a zero geometric mean. Otherwise $f=d\nu_{\rm ac}/d\omega$ is positive almost everywhere and $\log f$ is integrable since $\log^+ f\le f$. Replace $f$ by $(1-\epsilon)f$, $\epsilon>0$. The cost drops to at most $(1-\epsilon)b$, while the log integral changes by $\log(1-\epsilon)$. Fix this slack during the next approximations.
2. Clamp this shrunken density to $[1/M,M]$. Its $L^1$ error tends to zero by domination by one plus the density, and its log error by integrability of the log. With $M$ fixed, approximate in $L^1(\omega)$ by continuous functions and clamp again. This only decreases the error, and $\log$ has Lipschitz constant at most $M$ on that interval.
3. For a positive continuous density $f_0$ now obtained, the multiplier $b_0=f_0 P_a/w$ is positive with a positive lower bound and grows like $(\pi-\theta)^{-1}$ at the infinite end. The functions $b_M=\min(M,b_0)$ extend continuously there. The measures $w b_M\,d\sigma$ tend to $f_0\,d\omega$ in variation by monotone convergence. The missing log integral is $\int(\log b_0-\log M)_+\,d\omega$, tending to zero since the endpoint logarithm is integrable.
4. Approximate the even extension of $\log b_M$ uniformly by a cosine polynomial, the real part of an analytic polynomial $A$ with real coefficients. The function $e^A$ is zero-free with a positive minimum modulus on the closed disk. A Taylor polynomial within less than half this minimum is also zero-free there and positive at zero. By increasing the accuracy we obtain $B_0$ whose log modulus approximates $\log b_M$ uniformly. The corresponding densities differ by factors between $e^{-\eta}$ and $e^\eta$ for arbitrarily small $\eta$, giving both required approximations.

After the first step all errors can be made small enough to keep the mass bounded below one and the increase of $G$ below the reserved slack by the total variation bound of §1. Letting the initial shrinkage tend to zero proves the lower bound for all feasible measures. With §2 this proves the limit identity in (1).

## 6. A terminating procedure for arbitrary accuracy

This section justifies approximation of the supremum without requiring a known optimizer or a known rate of convergence. Use dyadic cells in the $y$ coordinate (19), of equal $\omega$-measure $\omega_i=2^{-r}$ at level $r$. Take intervals closed on the left and open on the right except for the final interval, which includes 1. For masses $v_i$ define
$$
 E_r(v)=\prod_i(v_i/\omega_i)^{\omega_i}.
$$
If a cell mass is zero the product is zero. For any measure with these masses, Jensen on each cell, allowing any singular mass on the right, gives $\mathcal E\le E_r(v)$. Spreading the masses uniformly in $y$ realizes $E_r$ exactly.

At level $r$ truncate the cost at order $J=r+1$. Keep the first term equal to $\sum_i v_i$. For higher products replace each individual kernel by its infimum on the associated cell pair, using zero if either cell is final. This gives a polynomial $G^-_{r,J}$ with nonnegative coefficients. For an upper cost use the corresponding suprema, taking one when either cell is final, and add
$$
 \frac{b^{J+1}}{(J+1)(1-b)}
$$
for masses at most $b$. Write the latter function as $G^+_{r,J}$. Each coefficient can be enclosed to arbitrary accuracy since the extrema away from the final cell are given by endpoint depth differences or by one. Thus
$$
 \begin{aligned}
 U_r&=\max\{E_r(v):v_i\ge0,\ \sum v_i\le b,\ G^-_{r,J}(v)\le b\}
           \ \ge\ 2C,\\
 E_r(v)&\le2C\quad\text{if }\ v_i>0,\ \sum v_i<b,\ G^+_{r,J}(v)<b .
 \end{aligned}                                                         \tag{15}
$$

For convergence from below, §5 permits strictly feasible positive continuous densities in $y$ approaching the optimal value. Their cell averages converge uniformly, also after taking logs. For each fixed cycle length the upper sums converge to the actual cycle integral. Indeed on any compact subinterval of $[0,1)$ the kernel is uniformly continuous, and products involving a point beyond that subinterval have total integral bounded by the number of vertices times the small tail mass, since the total mass is below one. End cells straddling the cutoff have vanishing mass. The series tail is uniformly small, so all sufficiently fine trials pass the upper cost test with strict slack. At a fixed such grid, rational approximations preserve the strict inequalities and approximate the objective.

For convergence from above, choose maximizing vectors along a subsequence realizing the limsup of $U_r$ and spread their masses uniformly within cells. Extract a weak limit on $[0,1]$ by compactness and the mass bound. For any fixed number of cycles and any continuous cutoff $0\le\chi\le1$ supported in $[0,1)$, multiply each integrand by the product of the cutoffs over its vertices. On their compact support the cell minima converge uniformly to the kernel. Thus the limit of this localized sum is at most $b$ by (15) and weak convergence on each finite product. Increasing the cutoffs and number of cycles proves feasibility of the limit with its possible atom at 1 removed. By (6) the objective is upper semicontinuous under the original weak convergence, and dropping this atom does not change it. Hence $\limsup U_r\le2C$.

For clarity, each fixed finite optimization can be certified without any decision about an exact equality of real numbers.

* Subdivide the unit cube into closed boxes of mesh tending to zero. Evaluate lower bounds on the two constraints at each lower corner and upper bounds on $E_r$ at each upper corner. Use increasing arithmetic precision so the maximum evaluation error at each subdivision tends to zero. The objective uses roots of nonnegative rationals and has value zero at a zero coordinate. Reject only when a strict constraint violation has been certified. The largest surviving upper bound converges to $U_r$. Otherwise taking a convergent subsequence of the corresponding shrinking boxes would give a feasible point above the optimum by continuity.
* In parallel enumerate positive rational vectors with strictly satisfied **relaxed** constraints and compute lower bounds on their objectives. Interleave the tests at successively higher precision, so a trial with an exact tie cannot stall the enumeration. These values approach $U_r$ from below. The maximum is positive by taking all masses sufficiently small and positive. A maximizing vector thus has every coordinate positive, and multiplying it by $1-\epsilon$ creates strict slack since the cost polynomial has no constant term and contains the mass. Rational approximation then suffices.
* Stop this finite optimization when the upper and lower estimates on $U_r$ differ by less than $2^{-r}$. Retain the upper estimate for $2C$. Independently enumerate rational trials at all grid levels satisfying the **upper cost** test of (15), again interleaving the arithmetic precisions. These are actual lower estimates on $2C$. Include zero as an initial lower bound. Keep the best bounds so far. For any prescribed positive tolerance the half-width test
$$
 \frac{\text{upper estimate on }2C-\text{lower estimate on }2C}{2}
         <\text{tolerance}                                             \tag{16}
$$
eventually succeeds by the two convergence arguments. This proves computability. The next sections give a more economical numerical certificate.

## 7. Two numerical inequalities and the previous enclosure

For a reference measure $\eta$ of mass $m<1$, denote its cost derivative at $s$ by $g(s)$. In the series for $G$ fix one vertex at $s$ and integrate the remaining vertices against $\eta$. Each cyclic position contributes the same integral, cancelling $1/j$. In particular
$$
 g(s)=1+\sum_{j\ge2}
 \int K(s,t_1)K(t_1,t_2)\cdots K(t_{j-1},s)\,d\eta^{\otimes(j-1)} .
$$
The terms are bounded by $m^{j-1}$, justifying the derivative along any segment of measures of mass uniformly below one. Thus $1\le g\le1/(1-m)$. By convexity, for every feasible $\nu$,
$$
 \int g\,d\nu\le b-G(\eta)+\int g\,d\eta .
$$
Applying Jensen to $g\,d\nu_{\rm ac}/d\omega$ and retaining any singular contribution on the right proves
$$
 2C\le\left(b-G(\eta)+\int g\,d\eta\right)
              \exp\left(-\int\log g\,d\omega\right).                 \tag{17}
$$
For the lower bound take any trial $\mu$ of mass below one and $G(\mu)\le B$. For $0<S\le1$ with $SB\le b$, convexity and $G(0)=0$ give
$$
 2C\ge S\mathcal E(\mu).                                               \tag{18}
$$
The trials for the two sides can differ.

Here is the derivation of the earlier $0.2985891<C<0.2986529$ certificate in the [original materials](https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91009). In both calculations use the uniform coordinate
$$
 y=\frac2\pi\arctan\!\left(\frac53\tan(\theta/2)\right),\qquad
 d\omega=dy,\qquad
 s(y)=d+\tfrac12\log\left(1+\tfrac9{25}\tan^2(\pi y/2)\right).
 \tag{19}
$$
These identities follow by differentiation and $\sqrt x=(4/5)\cos(\theta/2)$. For the earlier calculation let $\eta=\mu$ have positive masses $w_i$ spread uniformly in $y$ on successive intervals of length $1/N$. Write $u_i=e^{3(s(i/N)-d)/2}$ and $v_i=1/u_i$ at the left endpoints $0\le i<N$, and $v_N=0$. On cells $i\le j$ a lower bound for $K$ is $u_i v_{j+1}$. On $i<j$ an upper bound is $u_{i+1}v_j$, and on the diagonal use one. Reflect these bounds to obtain two symmetric matrices. All entries are between zero and one, so entrywise products bracket the cycles for both $G$ and $g$, including on the final cell. For the length-one term always use one.

For either comparison matrix $Y$, with $W=\operatorname{diag}(w_i)$, the finite cycle sum to all orders equals $-\log\det(I-W^{1/2}YW^{1/2})$ before the length-one correction. Indeed the absolute quadratic form of the weighted matrix is bounded by $m\|x\|^2$ at $x$ by Cauchy–Schwarz, even for an indefinite comparison matrix. Its cost derivatives in the $w_i$ are the corresponding estimates for $g$. On the lower side add $\sum_i w_i(1-Y_{ii})$ to the cost and $1-Y_{ii}$ to derivative $i$.

For explicit evaluation write $Y_{ij}=U_iV_j$ for $i<j$ and $Y_{ii}=E_i$. For the final unused $U_i$ take zero if needed. During elimination, the matrix on the remaining indices has the same form with $Y_{jk}$ replaced by $Y_{jk}+T V_jV_k$. Start at $T=0$. At index $i$ put
$$
 d_i=E_i+T V_i^2,\quad p_i=1-w_i d_i,\quad H_i=U_i+T V_i,\qquad
 T_{\rm next}=T+w_i H_i^2/p_i .
$$
The pivot is $p_i$ and the cross entry in column $j>i$ is $-\sqrt{w_iw_j}H_i V_j$, giving the indicated rank-one Schur update. The cost is $-\sum_i\log p_i$. Differentiate backwards, starting with derivative $D=0$ of the remaining cost with respect to the last $T_{\rm next}$. The derivative in $w_i$ and the derivative passed to the preceding step are respectively
$$
 \frac{d_i}{p_i}+D\frac{H_i^2}{p_i^2},\qquad
 \frac{w_i V_i^2}{p_i}+D\left(1+\frac{w_i V_iH_i}{p_i}\right)^2 .
$$
Thus with resulting lower and upper values $G_\pm,g_i^\pm$, (17) uses $G_-$ in the subtracted term, $\sum_i w_i g_i^+$ for the integral against $\eta$, and $\sum_i \log g_i^-/N$ for the log integral. Equation (18) uses $B=G_+$ and $\mathcal E(\mu)=\exp(\sum_i\log(Nw_i)/N)$. This is the endpoint calculation in the original checker with $N=16384$. The following certificate implies that earlier bracket as well.

## 8. Improved cell estimates

The endpoint method charges a first-order spacing error throughout the interval. Here we center each cell in $y$. We use atomic masses for (17) and spread them uniformly for (18).

Partition $[0,1]$ into successive cells $I_i$ of lengths $l_i$, midpoints $y_i$, and gaps $b_i=1-\sup I_i$. Write $s_i=s(y_i)$ and let $w_i>0$ have total mass $m<1$. Set
$$
 \eta=\sum_i w_i\delta_{s_i},\qquad d\mu=(w_i/l_i)\,dy\quad(y\in I_i).
$$
Let $n$ denote the final cell. For each $i<n$ require $r_i=l_i/b_i\le1/2$. With $Y$ uniform on this cell put $X=s(Y)-s_i$. We have
$$
 |X|\le r_i/2,\qquad
 \mathbb E |X|\le r_i/4,\qquad
 \mathbb E X^2\le r_i^2/12,\qquad
 |\mathbb E X|\le r_i^2/8.                                            \tag{20}
$$
Indeed $0\le s'(y)\le(1-y)^{-1}$ and $|s''(y)|\le3(1-y)^{-2}$. To check, put $t=\tan(\pi y/2)$, $c=9/25$. Then $s'=(\pi/2)f(t)$ with $f(t)=t-(1-c)t/(1+ct^2)\le t$. Use $\cot u\le1/u$ for the first derivative. For the second, $0\le f'(t)\le1+(1-c)/8$ and $\cos(\pi y/2)\ge1-y$. This gives (20) by the mean value bound and the second-order Taylor remainder after averaging the centered linear term. Consequently, for $|a|\le3$,
$$
 \mathbb E e^{aX}\le1+\tfrac38(1+e^{3/4})r_i^2
                  \le1+\tfrac54 r_i^2 .                                \tag{21}
$$

**Continuous cost from an inflated atomic cost.** Put
$$
 \eta'=\sum_{i<n} w_i(1+5r_i^2/4)\delta_{s_i}.
$$
If this has mass below one, then
$$
 G(\mu)\le G(\eta')+\frac{w_n}{1-m}.                                  \tag{22}
$$
For a cycle of length $j$, any visit to the final cell costs at most $j w_n m^{j-1}$ before the factor $1/j$, simply by replacing all kernels by one. For a sequence of the other cells, draw an independent uniform point at each vertex, including repeated cell indices. For an edge from $i$ to $k$ with separate deviations $X,X'$ we have
$$
 |s_i-s_k+X-X'|\ge |s_i-s_k|+\operatorname{sign}(i-k)(X-X')
$$
with zero sign for equal cells. For the length-one loop the same bound holds with identical deviations. Thus the product is bounded by its midpoint product times one exponential for each vertex, with coefficient of the deviation of absolute value at most 3 from its two incident edges. Apply (21) separately at every vertex. The resulting sum over the earlier cells is exactly bounded by $G(\eta')$, proving (22).

**Logarithmic derivative average.** Use $g$ from the atomic $\eta$ and $g_i=g(s_i)$. For $i<n$,
$$
 \frac1{l_i}\int_{I_i}\log g(s(y))\,dy
 \ge \log g_i-\tfrac38 r_i^2-\frac{3 w_i r_i}{4(1-m)}.                \tag{23}
$$
To verify this inequality, expand $g_i$ in cycles rooted at $s_i$ and normalize their individual nonnegative contributions by $g_i$ to make a probability distribution. Include the constant term as a path with no incident edges. At $s_i+X$ only the distances along the two incident edges change. For an endpoint in another cell the distance change is $\pm X$, since the point cannot cross the neighboring center. For an endpoint at $s_i$ the change is $|X|$. Repeated endpoints count twice. Jensen bounds $\log(g(s_i+X)/g_i)$ below by the average of the log changes of these products. Averaging in $Y$, the two linear changes cost at most $3|\mathbb E X|$. For each incident position the probability of an endpoint at $s_i$ is at most
$$
 g_i^{-1}\sum_{j\ge2}w_i m^{j-2}\le w_i/(1-m)
$$
by bounding every edge by one. This costs at most $3w_i\mathbb E|X|/(1-m)$ in total, proving (23). The final cell uses $\log g\ge0$.

Write $E$ for the sum of the right sides of (23) weighted by $l_i$, $i<n$. The two computable bounds are therefore
$$
 \frac S2 \exp\left(\sum_i l_i\log(w_i/l_i)\right)
 \le C \le \frac{b-G(\eta)+\sum_i w_i g_i}{2}\,e^{-E},              \tag{24}
$$
where $S$ is a positive lower rounding of $\min(1,b/(G(\eta')+w_n/(1-m)))$.

## 9. Evaluation and reproducibility

Use a grid parameter $N=131072$. For $j=N-1,N-2,\ldots,8$ the cell endpoints in increasing $y$ are
$$
 1-(j+1)^3/N^3,\qquad 1-j^3/N^3 .
$$
The remaining length $8^3/N^3$ is the final cell. Thus there are 131065 cells and every ratio used in (20) is at most $(9/8)^3-1<1/2$.

For an ordered atomic list define $a_i=e^{-3(s_{i+1}-s_i)}$ between consecutive centers. Start $d_1=1$ and perform the shorter form of the above elimination,
$$
 p_i=1-w_i d_i,\qquad
 d_{i+1}=1+a_i(d_i/p_i-1),\qquad G=-\sum_i\log p_i .
$$
Indeed with $U_i=e^{3(s_i-d)/2}$, $V_i=1/U_i$ and $E_i=1$, the previous $H_i$ is $U_i d_i$ and $a_i=V_{i+1}^2/V_i^2$. In reverse order, starting at $z_{n+1}=0$, set
$$
 z_i=w_i/p_i+z_{i+1}a_i/p_i^2,\qquad
 g_i=d_i+d_i^2 z_i.
$$
Here $z_i$ is the derivative of the cost from cell $i$ onwards in $d_i$, and $g_i=d_i/p_i+z_{i+1}a_i d_i^2/p_i^2$ by direct differentiation. The last update of $d$ is unused. This also applies to the shorter list for $\eta'$.

Run `python -B check.py` with python-flint 0.9.0. There are no input files. The script first tests these recurrences against exact rational dense determinants and inverses. A floating iteration proposes only the positive integers specifying the cell densities in units of $10^{-11}$. Starting at $w_i=l_i/2$, it replaces each density by $(b-G+\sum_j w_jg_j)/g_i$ fourteen times. Neither convergence nor optimality of this selection is required. The script validates the trial, recomputes the spacing ratios using (19), and verifies the pivots, estimates and final inequalities with integers and 144-bit Arb balls. Equation (24) gave the approximate lower and upper certificate values
$$
 0.29859978600439066258,\qquad 0.29859978699831439386.
$$
The final comparisons use the exact rational endpoints in (1) with outward slack. The computation verifies the interval for the variational problem. Its identification with the Love number limit is the analytic argument of §§1–6.
