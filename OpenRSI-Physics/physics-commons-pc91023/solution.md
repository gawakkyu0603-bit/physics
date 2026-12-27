# A positive spectral deformation for monotone impedance tapers

**Yohtaro Soga** (Independent researcher)

## 1. Answer and previous work

The answer to [Physics Commons PC-91023, proposed by Xinglang Zhang and Zhiqing Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/9058) is **yes**. With the exact scattering law in the question,
$$
 J_\uparrow(a)=a+\tfrac12\log a+\tfrac12(1+\log\pi)+o(1)
 \qquad (a\to\infty).
$$

Zhang and Cui's [*Broadband reflection at large impedance contrast*](https://github.com/DelicateNorman/taper-reflection-constant/blob/e67f3a43783b482229f980eab44dd05ab3eb1a03/proof.tex) (ZC) supplies the lower bound (§§2–8) and the optimal spectral ansatz and limiting kernel (§§9–10). We give a verification of their lower bound in the appendix. Their unrestricted upper construction uses inverse scattering and leaves the sign of the recovered slope open.

Our contribution is a direct evolution of a symmetric nonnegative slope. It shifts the squared frequency of a transfer entry by an arbitrary nonnegative amount, exactly. We start with very little mass near the two ends, so the first scattering term gives the desired kernel. We retain the full nonlinear response and bound the error both at imaginary frequency and in the integrated real-frequency tail.

## 2. Transfer entry

Use the Pauli matrices
$$
 X=\begin{pmatrix}0&1\\1&0\end{pmatrix},\quad
 Y=\begin{pmatrix}0&-i\\i&0\end{pmatrix},\quad
 D=\operatorname{diag}(1,-1).
$$
For real $p\in L^2(0,1)$ let $T_p(k)$ be the transfer from 0 to 1 for $y_s=(ikD-pX)y$. Set $B_p(k)=-(T_p(k))_{21}$, the centered coefficient in ZC. For real $k$, the generator preserves the flux form $D$ and has trace zero, so the transfer belongs to $\mathrm{SU}(1,1)$. For $y(0)=(1,r)^\top$, $y_2(1)=0$, this gives
$$
 |r(k)|^2=H(|B_p(k)|),\qquad H(v)=\frac{v^2}{1+v^2},
 \qquad B_p(0)=\sinh\!\left(\int_0^1 p\right).
$$
The cost is $\mathcal J(p)=\int_0^\infty |r(k)|^2\,dk$. For $J_\uparrow(a)$ the infimum runs over $p\ge0$ with integral $a$, giving a nondecreasing impedance $\exp(2\int_0^s p)$.

Iteration between free propagators gives an entire function
$$
 B_p(k)=\sum_{n\ge1,\ n\ {\rm odd}} B_{p,n}(k),\qquad
 B_{p,n}(k)=\int_{0<s_1<\cdots<s_n<1}
 e^{ik(2(s_1-s_2+\cdots+s_n)-1)}
 \prod_{j=1}^n p(s_j)\,d s_1\cdots d s_n . \tag{1}
$$
The alternating sum lies in $[0,1]$, so each term is bounded by $e^{|\operatorname{Im}k|}\|p\|_1^n/n!$. If $p(1-s)=p(s)$, reversing and reflecting the variables proves that $B_p$ is even and real on the real line.

## 3. Exact deformation preserving the sign

**Lemma.** Given symmetric $q\ge0$ in $L^2(0,1)$ with positive integral, there exists a symmetric nonnegative $p(t)$ in that space for every $t\ge0$, with $p(0)=q$ and
$$
 B_{p(t)}(k)=B_q\!\left(\sqrt{k^2-t}\right). \tag{2}
$$
The right side is entire in $k$, independent of the sign of the square root.

**Proof.** For a current profile $p$ write $U(s)=2\int_0^s p$, $M=U(1)>0$. Evolve by
$$
 p_t(s)=2\gamma(s)=\int_0^1
 \frac{\sinh U(\min(s,u))\,\sinh(M-U(\max(s,u)))}{\sinh M}\,du . \tag{3}
$$
This kernel is symmetric under simultaneous reflection of $s,u$ for symmetric $p$. For nonnegative $p$ its factors have nonnegative arguments with sum at most $M$, hence the kernel lies in $[0,1]$. The vector field is locally Lipschitz on $M>0$ in $L^2$ since the indefinite integral maps into continuous functions with the uniform norm. Picard iteration in integral form starting at $q$ preserves symmetry and nonnegativity. The solution extends globally since $\|p_t\|_2\le1$, and $M$ stays above its positive initial value (so a finite-time endpoint has a limit in the domain).

To see the origin of (3), let
$$
 d_0=-\frac{\int_0^1\sinh(M-U(u))\,du}{2\sinh M},\qquad
 d(s)=d_0\cosh U(s)+\tfrac12\int_0^s\cosh(U(s)-U(u))\,du .
$$
Expanding (3) by the hyperbolic subtraction identity gives
$$
 \gamma(s)=-d_0\sinh U(s)-\tfrac12\int_0^s\sinh(U(s)-U(u))\,du.
$$
Thus $\gamma_s=-2pd$, $d_s=1/2-2p\gamma$ almost everywhere, and $\gamma(0)=\gamma(1)=0$. Also $d(1)=\int_0^1\sinh U(u)\,du/(2\sinh M)=-d(0)$ by symmetry.

Follow a real frequency $k(t)=\sqrt{z^2+t}$ with fixed $z>0$. For the matrices
$$
 A=ikD-pX,\qquad C=(idD+\gamma Y)/k
$$
we have $\dot A=C_s+[C,A]$. Indeed $[C,A]=-2\gamma X+2pdY/k+2ip\gamma D/k$, and $\dot k=1/(2k)$. If $V_s=AV$, $V(0)=I$ at each time, differentiation gives $\dot V=CV-VC(0)$ by the same initial-value problem for both sides. This differentiation is justified by the integral equation since $A$ is continuously differentiable in $t$ into $L^1$ and $C$ is absolutely continuous in $s$. At $s=1$ we obtain
$$
 \dot T=C(1)T-TC(0),\qquad
 \dot T_{21}=-i(d(1)+d(0))T_{21}/k=0 .
$$
This proves (2) for $k>\sqrt t$. Entire continuation proves it everywhere, without solving a singular equation at $k=0$. $\square$

## 4. Producing the desired contrast

Fix a bounded nonnegative measurable kernel $h$ with $\int h>0$ supported on $[0,K]$, extended by zero, and set $g(w)=\int_0^K h(u)e^{iwu}\,du$. For $R>K$ use
$$
 q_R(s)=\sqrt R\,[h(2Rs)+h(2R(1-s))],\qquad p_R=p(R^2)
$$
in the lemma, with initial profile $q_R$. The disjoint supports give $\|q_R\|_1=R^{-1/2}\|h\|_1$ and $\|q_R\|_2=\|h\|_2$. The first term of (1) is
$$
 L_R(z)=\frac{e^{-iz}g(z/R)+e^{iz}g(-z/R)}{2\sqrt R}.
$$
By (1) the remainder at $z=iR$ is $O_h(e^R R^{-3/2})$. Hence (2) gives, writing $a_R=\int_0^1 p_R$,
$$
 \sinh a_R=B_{q_R}(iR)=\frac{e^R}{2\sqrt R}\big[g(i)+O_h(R^{-1})\big],
 \qquad a_R=R-\tfrac12\log R+\log g(i)+o(1).
$$
Here $g(i)>0$. The function $a_R$ is continuous by continuity of dilations in $L^1$ and locally uniform convergence of (1). Its range covers every sufficiently large $a$ by the intermediate value theorem, restricting to $R\ge K+1$. For these exact matches
$$
 R=a+\tfrac12\log a-\log g(i)+o(1). \tag{4}
$$

## 5. Full tail and optimization

For any odd $n$, fixing the first $n-1$ variables of (1) leaves a Fourier integral of a restriction of $p$ with frequency $2k$, times a phase. Plancherel followed by Minkowski gives
$$
 \|B_{p,n}\|_{L^2(\mathbb R)}\le
 \sqrt\pi\,\|p\|_2\frac{\|p\|_1^{n-1}}{(n-1)!}.
$$
Consequently $\|B_{q_R}-L_R\|_2=O_h(R^{-1})$ on the entire real axis and $\|L_R\|_2=O_h(1)$. Above $R$ the substitution $z=\sqrt{k^2-R^2}$ has $dk/dz\le1$. Using (2), $H(v)\le v^2$ and Cauchy–Schwarz,
$$
 \begin{aligned}
 \mathcal J(p_R)
 &\le R+\int_0^\infty\frac{z\,|L_R(z)|^2}{\sqrt{R^2+z^2}}\,dz+O_h(R^{-1})\\
 &=R+\tfrac12\int_0^\infty\frac{w\,|g(w)|^2}{\sqrt{1+w^2}}\,dw+o(1).
 \end{aligned}
$$
Indeed, set $z=Rw$ and apply Riemann–Lebesgue to the oscillating term with factor $g(w)^2\in L^1$. Below $R$ only flux conservation was used.

Together with (4) this yields exactly the upper functional of ZC §10,
$$
 \limsup_{a\to\infty}\big[J_\uparrow(a)-a-\tfrac12\log a\big]
 \le -\log g(i)+\tfrac12\int_0^\infty\frac{w|g(w)|^2}{\sqrt{1+w^2}}\,dw.
$$
Use their kernel, truncating at $K$ the convolution on the positive half-line
$$
 h_\delta(u)=\sqrt{2/\pi}\left(
 \frac{e^{-\delta u}}{\sqrt{\pi u}} * \frac{e^{-u}}{\sqrt{\pi u}}
 \right),\qquad 0<\delta<1 .
$$
It is positive and bounded by $\sqrt{2/\pi}\,e^{-\delta u}$ by the beta integral. Sending $K\to\infty$ after the limsup gives convergence in $L^2$ of transforms and convergence at $i$. The limiting transform is
$$
 g_\delta(w)=\frac{\sqrt{2/\pi}}{\sqrt{\delta-iw}\sqrt{1-iw}},
$$
with roots positive at $w=i$. As $\delta\downarrow0$, $g_\delta(i)\to1/\sqrt\pi$, while the integral without its factor $1/2$ tends to one by domination, since its integrand equals $2w/[\pi(1+w^2)\sqrt{\delta^2+w^2}]$. The upper bound is therefore $(1+\log\pi)/2$. ZC's lower bound applies even without a sign constraint and completes the result.

## Appendix. Verification of the ZC lower bound

This is ZC's argument, with real-line convolution for the band-limited majorant. Let $F(k)=(B_p(k)+B_p(-k))/2$. By (1), $F$ is real on the real axis, $F(0)=\sinh a$, and $|F(k)|\le C_p e^{|\operatorname{Im}k|}$. It tends to zero at real infinity by Riemann–Lebesgue in the last variable, with summable bounds. Since $F=\operatorname{Re}B_p$ on the line,
$$
 I=\tfrac12\int_{\mathbb R}H(F(x))\,dx\le \mathcal J(p).
$$
It suffices to treat sequences with $I\le a+O(\log a)$.

### A.1. Stopping a smoothed logarithm

Let $X_t$ now denote a Cauchy process with density $P_t(x)=t/[\pi(t^2+x^2)]$ from zero. For a bounded open set $E$ containing zero write $\tau_E$ for its first exit time. Let $P$ be entire, positive and bounded away from zero on the line, with $|P(z)|\le C_P e^{|\operatorname{Im}z|}$. For $\nu(du)=(2/\pi)\sqrt{1-u^2}\,du$ on $[-1,1]$, set
$$
 S(v)=\int\log|v-u|\,d\nu(u),\qquad W(z)=\int\log|F(z)-uP(z)|\,d\nu(u).
$$
For real $v$, $S$ is 2-Lipschitz and
$$
 C_0\le S(v)\le C_0+v^2,\qquad C_0=-\log2-\tfrac12 .
$$
Indeed its derivative is the real boundary value of $2(z-\sqrt{z^2-1})$, the Cauchy transform of $\nu$ (substitute $u=\cos\theta$, with root asymptotic to $z$). Integrating with $S(v)-\log|v|\to0$ gives equality in the upper bound for $|v|\le1$.

For each $u$, $(F-uP)e^{iz}$ is bounded analytic in the upper half-plane. Jensen's inequality for log modulus at $x+ih$ with harmonic measure on the line and integration in $u$ give
$$
 W(x+ih)\le h+(P_h*W)(x).
$$
The common upper bound permits Tonelli after subtraction. In a thin strip $F/P$ has bounded first two derivatives by Cauchy's estimates and the positive lower bound for $P$ on the line. Hence $\operatorname{Re}(F/P)(x+ih)=(F/P)(x)+O(h^2)$ and $\log|P(x+ih)|=\log P(x)+O(h^2)$ uniformly. Since $S(z)\ge S(\operatorname{Re}z)$, $W(x+ih)\ge W(x)-O(h^2)$. Iterating with $h=t/n$ and sending $n\to\infty$ gives $W\le t+P_t*W$ on the line. The bounded continuous real-axis restriction of $W$ thus makes $W(X_t)+t$ a submartingale. Optional stopping at $\tau_E\wedge n$ and passage to the limit yield
$$
 W(0)\le\mathbb E_0\tau_E+\mathbb E_0 W(X_{\tau_E}). \tag{5}
$$
The exit time has finite mean, for example by jumps exceeding the diameter.

### A.2. Near-maximal survival

Write $D_1=(-1,1)$. From $|x|<1$ the mean exit time is $\sqrt{1-x^2}$ and the exit density is
$$
 \rho_x(y)=\frac{\sqrt{1-x^2}}{\pi|y-x|\sqrt{y^2-1}}\quad (|y|>1).
$$
These are [Ryznar, Theorem 1.1](https://arxiv.org/pdf/2503.12272) with Lévy density $1/(\pi u^2)$ and [Profeta and Simon, Theorem A(a)](https://arxiv.org/pdf/1501.03926) at index 1 and positivity parameter $1/2$. The endpoints are polar for the Cauchy process. Write $\rho=\rho_0$ extended by zero on $[-1,1]$. For any bounded open $\Omega$ of measure 2, survival from any point is dominated at every time by survival in $D_1$ from zero. Indeed apply [Bañuelos and Méndez-Hernández, Theorem 1.2](https://arxiv.org/pdf/0907.1598) to indicators on dyadic subdivisions of the time interval. The grid event contains survival, and on $D_1$ a strict exit is detected in the limit by right continuity, including the final time.

Suppose $0\in\Omega$ and $\mathbb E_0\tau_\Omega\ge1-\eta$ for small $\eta>0$. Couple both exits on the same path from zero. We check ZC's estimate
$$
 \mathbb P(\tau_\Omega\ne\tau_{D_1})=O(\eta^{1/152}).
$$
For small $t$, the probability of exiting $D_1$ and returning inside by $t$ is $O(t^{1+1/9})$. Split jumps above $r=t^{1/3}$ in magnitude from the small-jump martingale. The probability of two or more such jumps is $O((t/r)^2)$. The martingale exceeds $d=t^{1/9}$ in absolute supremum with probability $O(tr/d^2)$ by its variance. Otherwise a single jump allowing exit and return must have magnitude within $d$ of one, of probability $O(td)$. For $\Delta=|\Omega\triangle D_1|$ the loss in one-time occupancy is at least $ct\Delta^2$, by exchanging the closest strips of width $\Delta/4$ on both sides of each endpoint and using $P_t(1-u)-P_t(1+u)\ge ctu$ for $0\le u\le1$. Integrate the nonnegative survival deficit up to $h=\eta^{9/19}$ to get $ch^2\Delta^2\le\eta+Ch^{2+1/9}$, hence $\Delta=O(\eta^{1/38})$.

Since $\rho$ gives any set of length $b$ mass $O(\sqrt b)$, the probability of exiting $D_1$ first is $O(\sqrt\Delta)$. The mean extra time then is at most one conditionally, by strong Markov and survival comparison. Subtraction of means gives $\mathbb E(\tau_{D_1}-\tau_\Omega)_+\le\eta+C\sqrt\Delta$. Put $d=\eta+\sqrt\Delta$. On exiting $\Omega$ first at distance at least $d$ from the endpoints of $D_1$, the conditional mean remaining time is at least $\sqrt d$, so this event has probability $O(\sqrt d)$. At smaller distance $b<d$ the exit density from that point gives a uniformly positive chance of exiting $D_1$ between $b$ and $2b$ beyond the nearer endpoint, by the displayed formula. These outside strips of width $2d$ have total mass $O(\sqrt d)$ from zero. Strong Markov gives the same probability bound for this last case, proving the estimate.

### A.3. Weighting the exit

Take $E=\{|F|>a^2\}$, $2L=|E|$ and $m=\int_{E^c}H(F)$. Then $L+m/2\le I+O(a^{-3})$ by the threshold and the assumed bound on $I$. Equation (5) with $P=1$ implies $a-O(\log a)\le\mathbb E_0\tau_E\le L$ by scaling and survival comparison. Thus $L=a+O(\log a)$, $m=O(\log a)$, and A.2 applies to $\Omega=E/L$ with $\eta=O((\log a)/a)$. We may replace the law of $X_{\tau_E}/L$ by $\rho(y)dy$ with error $o(1)$ for any tests of supremum $O(\log a)$.

Fix $\epsilon>0$ and set $b=a^{-1/8}$. Define
$$
 G_0(y)=\sqrt{\epsilon^2+2\rho(\max(|y|,1+b))}.
$$
Its Lipschitz constant is $O_\epsilon(b^{-3/2})$, by differentiating near 1 using $G_0\ge\sqrt{2\rho}$ there on the nonconstant part. Convolve with $nK(ny)$ where $n=\sqrt a$ and $K$ is the probability density proportional to $(\sin(y/4)/(y/4))^4$, then add the uniform approximation error to obtain $G\ge G_0$. The error is $O_\epsilon(b^{-3/2}/n)=o(1)$ by the finite first absolute moment. Since $G_0-\epsilon$ is integrable and $K$ has Fourier support $[-1,1]$ in angular frequency, the convolution minus $\epsilon$ has integrable transform supported on $[-n,n]$. Thus $P(x)=L^{-1/2}G(x/L)$ satisfies A.1 for large $a$.

Use the law replacement for $\log G$ and
$$
 f(y)=\mathbf1_{\{Ly\notin E\}}\left[S(F(Ly)/P(Ly))-C_0\right].
$$
Both tests are $O_\epsilon(\log a)$, since $S(v)\le\log(1+|v|)$ and the indicator cuts off the large spectrum. The region outside $E/L$ with $|F(Ly)|>b$ has length $O(m/(Lb^2))$. This region and $1<|y|<1+b$ contribute $o(1)$ against $\rho$ by the square-root mass bound. Elsewhere on $|y|>1$, $G^2\ge2\rho$, and A.1 gives $f\rho\le\mathbf1_{\{Ly\notin E\}}L(1+b^2)H(F(Ly))/2$. Hence $\int f\rho\le m/2+o(1)$. At exit the indicator equals one. Also $P(0)=O_\epsilon(a^{-1/2} b^{-1/4})$ by the cap on $G_0$ and $L\sim a$. Since $F(0)=\sinh a$, the definition gives $W(0)=a-\log2+o(1)$. Applying (5),
$$
 a-\log2\le I-\tfrac12\log a+C_0+\int \rho\log G+o(1).
$$
First send $a\to\infty$, then $\epsilon\downarrow0$. The integral tends to $\tfrac12\int\rho\log(2\rho)=-\tfrac12\log\pi$ by dominated convergence (logarithmic singularities at the endpoints and logarithmic growth at infinity are integrable against $\rho$). For the evaluation, $|y|=\sec\theta$ makes $\theta$ uniform on $(0,\pi/2)$, where $\log\sec\theta$ has mean $\log 2$ and $\log\tan\theta$ has mean zero. This gives the claimed lower constant.

**Credit.** OpenAI Codex assisted with the mathematical construction, literature checks, proof, numerical diagnostics and writing. The verification in the appendix and the limiting kernel in §5 build directly on the linked work of Zhang and Cui.
