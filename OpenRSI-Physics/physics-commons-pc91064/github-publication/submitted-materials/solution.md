# One locally regular profile suffices for logarithmic plasma recovery

**Yohtaro Soga** (Independent researcher)

## 1. Result and scope

For [PC-91064, proposed by Xinglang Zhang and Zhiqing Cui in #9440](https://github.com/OpenRSI-Foundation/physics-commons/issues/9440), retain all admissibility and data assumptions. In particular $0\le g,h\le1$, each profile vanishes at $x=\pm1$ and has Lipschitz constant at most 2. The data on $1\le u,q\le2$ are
$$
 \mathcal D_g(u,q)=\int_{-1}^1 W(x)(27+x^2-u-qg(x))^{-1/2}\,dx,
 \quad W=\frac{(r-2)\sqrt{r+6}}{r^{5/2}},
 \quad x=(r-3)\sqrt{(r+6)/(r-2)},\quad r>2.
$$

Fix $0<\rho<1$, $0<\alpha\le1$ and $H>0$. Restrict **only the first profile** by requiring $g$ to be continuously differentiable on $[-\rho,\rho]$ with $[g']_{C^\alpha}\le H$. There is no ordering constraint. The worst ambiguity for this class satisfies
$$
 c/L\le\Omega_{\rho,\alpha,H}(\delta)\le C/L,\qquad L=\log(1/\delta).
$$
The upper bound also uses only the grid in §3 of the [Zhang–Cui note, ZC](https://github.com/DelicateNorman/photon-sphere-plasma-recovery/blob/0ab26a57413809764ceaf6596b8038a2e6e8ef6d/proof.tex). Constants may depend on the three fixed parameters. This is a partial answer. The order for two unrestricted Lipschitz profiles remains open.

ZC obtain $O((\log L)/L)$ without extra assumptions and $O(1/L)$ when both profiles have the same prescribed ordering on the two sides. Here an exchange of heights is allowed. The key is to force the unrestricted graph into thin neighborhoods of two local polynomial models using a positive test. A second test has high order stationary points along both models. Thus it can detect the small asymmetry of the two weights.

## 2. Coordinates and tests

Use $\lambda=27/(27+x^2)$, $y=\lambda g(x)$, $V(x)=W(x)/\sqrt{27+x^2}$ and the measure $\mu_g$ of ZC §3, the image of $V(x)\,dx$ in $(\lambda,y)$. Write
$$
 s=|x|\sqrt\lambda,\quad s^2=27(1-\lambda),\quad 0\le s\le S=\sqrt{27/28}.
$$
For the positive inverse $x=x(s)$ let $f_\pm(s)=\lambda g(\pm x(s))$ and $h_\pm(s)=\lambda h(\pm x(s))$. These four functions have a common absolute Lipschitz bound. Write $v_\pm(s)=V(\pm x(s))x'(s)$. By ZC §4 these weights are bounded above and below by positive constants, and
$$
 v_+(s)-v_-(s)\asymp s.
$$
A test integrates over $ds$ with these weights. On a fixed neighborhood of zero the signed extension $F(s)$, equal to $f_+(s)$ for positive $s$ and $f_-(-s)$ for negative $s$, has bounded $C^{1,\alpha}$ norm.

Put $n=\lfloor L/1000\rfloor$. By ZC §4, for grid error at most $\delta$, the integral against $\mu_g-\mu_h$ of any polynomial in $14\lambda-13,2y-1$ of degree at most $n$ in each and bounded by a fixed power of $n$ on the full $[-1,1]^2$ in these variables is $O(e^{-c n})$. Indeed its cosine coefficients are polynomially bounded, so rescaling the shorter-coordinate estimate of ZC suffices.

Two consequences will be used. First, at every $s$ the sorted pairs of heights differ entrywise by $O(1/n)$. To see this, take a differing order statistic, choose the midpoint of a largest empty interval between its two values cut out by the four heights, and apply ZC §§5–6. The numbers above this threshold differ, so the opposite-sign exchange case there is impossible. Their fixed-power cutoff therefore applies, with no dependence on $s$. Second, the labeled discrepancy is already $O(1/n)$ on any fixed interval bounded away from zero, by the pointwise result of ZC.

For any fixed positive integer $p$, sufficiently large $n$, and any $s_*\in[0,S]$ we use a nonnegative polynomial kernel $K_*(s)$ in $14\lambda-13$ of degree at most $n/2$, bounded by $C_p n$ on its full cosine range. It satisfies
$$
 K_*(s)\le C_p n(1+n|s-s_*|)^{-2p},\quad
 K_*(s)\ge c_p n\ \text{if } |s-s_*|\le c_p/n .
$$
Indeed set $\theta=\arccos(14\lambda-13)$, a bi-Lipschitz coordinate in $[0,\pi/3]$. Sum the two translates centered at $\pm\theta_*$ of $n(\sin(m\theta/2)/(m\sin(\theta/2)))^{2p}$ with $m=\lfloor n/(2p)\rfloor$. Evenness gives the polynomial, and the sine bounds give the estimates. In particular $K_*\,ds$ integrates any fixed power of $1+n|s-s_*|$ uniformly once $2p$ exceeds that power plus one.

## 3. A local polynomial tube

Argue by contradiction along a sequence with $n\to\infty$ and some labeled height discrepancy $d$ at $s_0$ such that $nd\to\infty$. By §2, $s_0\to0$, and at $s_0$ the two labels of $h$ must be exchanged relative to those of $f$, up to $O(1/n)$. Thus
$$
 G=|f_+(s_0)-f_-(s_0)|\sim d,\qquad nG\to\infty,\quad G\le C s_0.
$$
Below all estimates are along this sequence. Write $\varepsilon=\alpha/1000$, $\kappa=\alpha/10$ and $r_n=n^{-1+\varepsilon}$.

Fit the two model heights
$$
 U_\pm(s)=M(s)\pm B(s),\qquad M=m_0+m_2s^2,\qquad B=b_1 s+b_3 s^3
$$
to the values and first derivatives of $f_\pm$ at $s_0$. For $E=(f_++f_-)/2$, $O=(f_+-f_-)/2$ the formulas are
$$
 m_2=E'(s_0)/(2s_0),\quad m_0=E(s_0)-m_2s_0^2,\qquad
 b_3=\frac{O'(s_0)-O(s_0)/s_0}{2s_0^2},\quad b_1=O(s_0)/s_0-b_3s_0^2.
$$
Since $E'(0)=0$ and $O(0)=0$, $|m_2|\le C s_0^{\alpha-1}$ and $|b_3|\le C s_0^{\alpha-2}$. Put $z=1+n|s-s_0|$. Taylor expansion about $s_0$ and $s_0\ge1/n$ give
$$
 |f_\pm-U_\pm|\le C n^{-1-\alpha} z^3 \quad (|s-s_0|\le 2r_n).
$$
Indeed the nonlinear model terms are bounded by $C(s_0^{\alpha-1}|s-s_0|^2+s_0^{\alpha-2}|s-s_0|^3)$. Globally, for any of the four heights $y$,
$$
 |y-M|+|B|\le C G z^3
$$
by their Lipschitz bounds, the matching at $s_0$, the sorted estimate, and the same polynomial expansion.

Define $Q(s,y)=(y-M)^2-B^2$, polynomial in $s^2,y$. For any center $s_*$ within $r_n$ of $s_0$, using a sufficiently large fixed kernel power, we have
$$
 \int K_* Q^2\,d\mu_h\le C G^4 n^{-\alpha}.
$$
In fact the same integral for $g$ is bounded on $|s-s_0|\le2r_n$ by $C G^4 n^{-2\alpha+12\varepsilon}$ using the two factors of $Q$. Outside this interval $z\le 2(1+n|s-s_*|)$ and $n|s-s_*|\ge n^\varepsilon$, so integration of the kernel bound against $C G^4 z^{12}$ gives the desired error for $p$ large. All polynomial coefficients apart from the kernel are at most polynomial in $n$ and §2 transfers the bound.

Consequently, at each $s$ within $r_n$ of $s_0$ each $h_\pm$ is within $C G n^{-\kappa}$ of at least one of $f_+,f_-$. Indeed if the minimum distance were greater than $G n^{-\kappa}$, it would stay above half this on an interval of length $c n^{-1-\kappa}$ adjacent to $s$ by Lipschitz continuity. There the model errors are negligible on this scale relative to $G$. The kernel centered at $s$ would give a lower bound $c G^4 n^{-5\kappa}$, a contradiction. This argument alone does not guarantee that distinct labels choose distinct tubes.

## 4. Following the exchange

Set
$$
 T=\min(n^\varepsilon,s_0^{-\alpha/4}),\quad
 I=\{s\in[0,S]: |s-s_0|\le T/n\},\qquad \eta=s/s_0 .
$$
Then $T\to\infty$. Throughout $I$,
$$
 f_+(s)-f_-(s)=\eta(f_+(s_0)-f_-(s_0))+o(\eta G).
$$
For $s\ge s_0/2$, subtract the secant slope $O(s_0)/s_0$ from $O'$ and integrate. The error is at most $C(s_0+T/n)^\alpha T/n=o(1/n)$ since $T\le s_0^{-\alpha/4}$ and $T\le n^\varepsilon$. For $s<s_0/2$ we have $s_0\le2T/n$ and the same slope estimate integrated from zero gives $C s s_0^\alpha=o(\eta/n)$. At zero the equality is exact.

On $I$ where $\eta\ge n^{-\kappa/2}$ the tubes are disjoint for large $n$. This is a connected interval containing $s_0$. Continuity therefore forces the choice made at $s_0$ throughout that interval: $h_\pm$ lie near $f_\mp$, respectively. On its complement in $I$ all heights are within $C G n^{-\kappa/2}$ of $M$, and $|B|$ also obeys this bound.

## 5. Detecting the imbalance

Choose a fixed positive integer $k$ so large that $(2k+1)\kappa>2$, and put $m=4k+1$. Use the polynomial
$$
 P(s,y)=\int_0^{y-M(s)}(u^2-B(s)^2)^{2k}\,du.
$$
It depends on $s$ through $s^2$. At the two model heights it takes values $\pm a_k B^m$ with $a_k=\int_0^1 (1-u^2)^{2k}\,du>0$. A perturbation $e$ of either model height changes its value by at most
$$
 C_k |e|^{2k+1}(|B|+|e|)^{2k}.
$$
This follows by factoring the integrand at the corresponding root.

On $I$ where $\eta\ge n^{-\kappa/2}$, the weighted difference of the two profile tests at $s$ equals
$$
 2a_k(v_+-v_-) B^m
 +O\big(G^m n^{-(2k+1)\kappa} z^{6k}\big).
$$
Here $B$ has one sign throughout this region by §§3–4, and $|B|\ge c G$ on $|s-s_0|\le c_p/n$. After multiplication by $K_0$ (the kernel centered at $s_0$) and integration the main term therefore has magnitude at least $c G^m s_0$. The error is $o(G^m s_0)$ for sufficiently large fixed $p$. The remainder of $I$ contributes at most $C G^m n^{-m\kappa/2}=o(G^m s_0)$.

Outside $I$ use the global bound $|P|\le C G^m z^{3m}$ on the four heights. The integral magnitude is at most $C G^m T^{-(2p-3m-1)}$. For any $D>\max(1/\varepsilon,4/\alpha)$, $T^{-D}=o(s_0)$ because $ns_0\to\infty$. Choose $2p-3m-1>D$, increasing $p$ also for the previous estimates. Hence
$$
 \left|\int K_0 P\,d(\mu_g-\mu_h)\right|\ge c G^m s_0 .
$$
This contradicts §2 since $G,s_0\ge1/n$ and the degree of $P$ is fixed with coefficients polynomially bounded in $n$. This proves the upper bound.

## 6. Sharpness in the restricted class

Translate and contract the oscillatory construction of ZC §§7–8 into any interval $[b-a,b+a]\subset(\rho,1)$ with $a>0$. Write $x=b+a\cos\theta$, $0\le\theta\le\pi$, and use profiles
$$
 g_\pm(x)=\frac{a\sin^2\theta}{2j}(1\pm\sin(j\theta))
$$
inside the interval, zero outside, for large odd $j$. Their Lipschitz constants are at most $2/j+1/2$ by differentiation, all other constraints hold, and the uniform discrepancy is $a/j$. Both are identically zero throughout the prescribed central neighborhood.

For clarity, expand the integrands after substitution in powers of $\sin(j\theta)$, keeping the Jacobian $a\sin\theta$. The difference is a sum over odd $\ell$ of $A_\ell(\theta)\sin^\ell(j\theta)$ with
$$
 A_\ell=2a\sin\theta\,W(b+a\cos\theta)c_\ell
 \frac{B_0^\ell}{D_0^{\ell+1/2}},\qquad
 B_0=q a\sin^2\theta/(2j),\quad
 D_0=27+(b+a\cos\theta)^2-u-B_0,
$$
where $c_\ell=4^{-\ell}\binom{2\ell}\ell$. These odd periodic coefficients are holomorphic and bounded by $C(C'/j)^\ell$ on a fixed strip $|\Im\theta|\le\tau$ for all large $j$, uniformly on the data rectangle. This uses the analytic inverse in ZC §7, or the local analytic inverse theorem and compactness, and the strict real denominator margin. The product is even, so the integral is half the full-period integral. Each sine power has absolute Fourier coefficient sum at most one and all its frequencies have magnitude at least $j$. Shifting contours for the coefficients alone yields a bound $C e^{-\tau j}$ after summation. Choosing an odd $j$ of order $L$ large enough proves the claimed lower bound.

OpenAI Codex assisted with research, derivation, drafting, checks and independent review. The proof is analytic. The accompanying code checks polynomial identities and exponent choices only.
