# PC-91098 · From an obstacle certificate to nonnegative disk pressures

This note addresses the [request for confirmation of §§2–6](https://github.com/OpenRSI-Foundation/physics-commons/issues/10538#issuecomment-8128504070). It proves the implication directly for the [original resistance integral](https://github.com/OpenRSI-Foundation/physics-commons/issues/9639), without using a characterization of its limit. The numerical application uses the previously checked global obstacle inequalities as input. For those particular data the proof needs neither the critical minimum lemma nor any smoothing of the obstacle. Appendix A supplies both steps for arbitrary feasible data. Appendix B derives the weighted estimate used twice below.

## 1. Claim and application

Write $t=x+iy$, $w=1+t^2$, $k=(\sqrt w,t\sqrt w)$ and $H=|\operatorname{Im}k|$ with Euclidean norm. The common sign is immaterial to $H$. Use the positive root for real $t$ and the convention $\widehat p(k)=\int e^{ik\cdot X}p(X)\,dX$. Let $D(S)$ be the infimum of
$$
\int_{\mathbb R}(1+t^2)^{3/2}|\widehat p(k(t))|^2\,dt
$$
over smooth nonnegative probabilities supported on the closed radius-$S$ disk.

**Recovery theorem.** Suppose $\xi>0$ and a subharmonic function $v$ on the plane satisfy
$$
v\le H,\qquad v(\pm i)=0,\qquad v|_{\mathbb R}\le-\xi .
\tag{1}
$$
For each $0<a<\xi$ and $T>1$, all sufficiently large real $R$ admit a smooth nonnegative probability on the radius-$(R+1)$ disk with $|\widehat p(k(t))|\le e^{-aR}$ throughout $[-T,T]$. Consequently
$$
\liminf_{S\to\infty}\frac{-\log D(S)}{2S}\ \ge\ \xi .
\tag{2}
$$
We may replace $v$ by the maximum of $-\xi,v(t),v(-t)$, preserving (1) and making it bounded below and even.

**Direct application.** In the [submitted lower certificate](https://github.com/OpenRSI-Foundation/physics-commons/issues/10538) let $P$ denote the polynomial with coefficients $99992\,n_j/10^{12}$ for $j=1,\ldots,32$ (also listed in the companion checker). Write $z=|x|+i|y|$, $h(z)=(z-2)/(z+2)$ and
$$
\xi=\operatorname{Im}P((-3+4i)/5),\qquad
v(t)=2|xy|+\operatorname{Im}P(h(z))-\xi .
$$
Given the verified subharmonicity and bound $v\le H$, the rest of (1) follows by substitution. This $v$ is continuous. In the closed right half-plane $|h|\le1$, $|h'|\le1$, and $|P'(h)|\le P'(1)<75$ by positivity. At distance $s\le1/4$ from either node one has $|z-i|\le s$, $2|xy|\le(5/2)s$. Integration along the segment from $i$ gives
$$
v(t)\ge -78s .
\tag{3}
$$
Thus §3 below applies on every sufficiently small circle. By (2), $\Xi\ge\xi>3.24805$ when the limit is denoted by $\Xi$. In particular this conclusion requires no optimality assertion about the obstacle.

## 2. Geometry and a positive reference

Set $m_0=|w|$, $Z=1+|t|^2$, $J=|\operatorname{Im}w|$. The identities $k\cdot k=w^2$, $|k|^2=m_0Z$ and $Z^2-m_0^2=4y^2$ give
$$
H^2=\tfrac12(m_0 Z-\operatorname{Re}w^2)
=J^2+\frac{2m_0}{Z+m_0}y^2,\qquad J=2|xy|.
\tag{4}
$$
The norm of a harmonic vector is subharmonic by convexity, so this holds for $H$ on local branches away from the nodes. Continuity and the zero values extend the submean property there. At distance $s\le1/4$ from a node,
$$
\tfrac12\sqrt s\le H\le3\sqrt s,\qquad J\le\tfrac94s .
\tag{5}
$$
Indeed $7s/4\le m_0\le9s/4$, $Z\le41/16$, $|y|\ge3/4$ and $H^2\le m_0 Z$.

For fixed $\epsilon>0$ take the unnormalized density
$$
p_R^0(X)={\bf1}_{|X|<R} I_0(\epsilon\sqrt{R^2-|X|^2}),\qquad
I_0(u)=\frac1{2\pi}\int_0^{2\pi}e^{u\cos\theta}\,d\theta .
$$
On the radius-$R$ sphere in $\mathbb R^4$, the two coordinate planes have radii $R\cos\alpha,R\sin\alpha$ for $0\le\alpha\le\pi/2$. The surface element is $R^3\cos\alpha\sin\alpha$ times the three angle differentials. Thus the first plane is uniform on the disk and the second angle is conditionally uniform. Tilting spherical probability by $e^{\epsilon X_3}$ projects to $p_R^0/(\pi R^2)$. For a complex four-vector $q$ the spherical average of $e^{iq\cdot X}$ is $L_R(\sqrt{q\cdot q})$, with $L_R(\zeta)$ the average of $e^{i\zeta X_1}$. This holds by rotation for real vectors and then by equality of the polynomial moments, with odd moments zero. Taking $q=(k_1,k_2,-i\epsilon,0)$ gives an entire even restriction
$$
T_R(t)=\pi R^2 L_R(\sqrt{w^2-\epsilon^2}),\qquad
|T_R|\le\pi R^2 e^{RB},\qquad B=|\operatorname{Im}\sqrt{w^2-\epsilon^2}|.
\tag{6}
$$
It is real on the real axis by the real power series in $w^2-\epsilon^2$.

For $u=\operatorname{Re}w$, squaring the real and imaginary parts of the root yields
$$
(B^2-J^2)(B^2+u^2)=\epsilon^2 B^2 .
$$
For $m_0\ge2\epsilon$ the second factor is positive (if $u=0$, the root is imaginary and nonzero), so $B^2\ge J^2$ and $B^2+u^2\ge m_0^2$. Hence
$$
B\le(1-\epsilon^2/m_0^2)^{-1/2}J\le(1+\epsilon^2/m_0^2)J .
\tag{7}
$$
The last scalar inequality follows by squaring for $0\le\epsilon^2/m_0^2\le1/4$. This controls the real crossings without dividing by $J$.

## 3. A weight with quantitative margins

We construct a continuous subharmonic $W$, a smooth compactly supported cutoff $\chi$ equal to one near the band and zero near the nodes, and fixed $a<b<\xi$, $0<d<1$, $\epsilon>0$ such that
$$
\begin{aligned}
W&<-b &&\text{on the band},\\
W&\le(1-d)H+\eta &&\text{on the plane},\\
B&\le(1-d)H &&\text{on }\operatorname{supp}\chi,\\
W&\ge B &&\text{on }\operatorname{supp}\bar\partial\chi .
\end{aligned}\tag{8}
$$
For continuous $v$ we take $\eta=0$. Otherwise any sufficiently small positive $\eta$ is allowed after fixing $d,\epsilon$.

**An auxiliary function.** For depth $C\ge2\xi$ choose $M\ge\max(2(1+T^2),8C)$ and let $f(u)=C(1-u^2/M^2)_+^2$. In the $w=u+iv'$ plane put
$$
U(w)=|v'|-(P_{|v'|}*f)(u),\qquad P_s(u)=s/[\pi(s^2+u^2)]
$$
with boundary value $-f$. This continuous function is harmonic off the real axis. To bound the inward derivative of the Poisson term at the boundary, subtract $f(u)$ and pair the kernel at opposite shifts. The second difference $f(u+h)+f(u-h)-2f(u)$ has modulus at most $\min(8Ch^2/M^2,2C)$ since $f'$ is Lipschitz. Differentiating the kernel for $s>0$ costs at most $1/(\pi h^2)$ for $h>0$. Splitting at $M$ gives the bound $10C/(\pi M)<1$, also in the limit by dominated convergence. Thus the upward derivative of $U$ has a positive jump, proving distributional subharmonicity by integration by parts. On $[1,1+T^2]$, $U\le-9C/16\le-\xi$. Everywhere $U\le J$ when evaluated at $w(t)$, and for $m_0\ge2M$
$$
U(w)\ge (1-4CM/m_0^2)J
\tag{9}
$$
since $|w-u'|\ge m_0/2$ on the integration support of length $2M$.

**Two transition regions.** Choose $0<\lambda<1$ and $b$ with $a<b<(1-\lambda)\xi$. Set
$$
W_0=(1-\lambda)\max(v,U(w))+\lambda H .
$$
Holomorphic pullback and finite maximum preserve subharmonicity. We have $W_0\le H$ and $W_0\le-(1-\lambda)\xi$ on the band. Choose $L>2T+4$ with $L^2-1\ge2M$ and $\lambda L^2\ge3072CM$. On $L\le|t|\le2L$, $2m_0/(Z+m_0)\ge1/2$ and $4x^2\le16L^2$. By (4),
$$
H\ge\sqrt{1+1/(32L^2)}\,J\ge(1+1/(96L^2))J.
$$
Since the fractional loss in (9) is at most $16CM/L^4$, this gives $W_0\ge(1+\sigma)J$ where $\sigma=\lambda/(192L^2)$.

Choose $0<r<1/4$ with $5\sqrt r\le\lambda/16$ and $v\ge-(\lambda/4)\sqrt r$ on both circles of radius $r$ about the nodes. For (3) it suffices that $78\sqrt r\le\lambda/4$. In general use Appendix A and evenness. By (5) these circles have $W_0\ge(\lambda/2)H$ and $J\le(\lambda/16)H$.

**Shrinkage and tilt.** On the compact set
$$
K=\{|t|\le2L,\ |t-i|\ge r/2,\ |t+i|\ge r/2\}
$$
we have $m_0\ge r/2$ since one distance is at least one. Then $2m_0/(Z+m_0)\ge r/(10L^2)$. By (4),
$$
J\le(1+r/(160L^4))^{-1/2}H\le(1-r/(640L^4))H .
$$
Here $(1+s)^{-1/2}\le1-s/4$ for $0\le s\le1$. Choose
$$
0<\delta\le\min(1/4,\sigma/4,r/(1280L^4)),\quad
(1-\delta)(1-\lambda)\xi>b,\quad
0<\epsilon\le(r/2)\sqrt\delta .
$$
Put $W_*=(1-\delta)W_0$ and $d=\delta/2$. By (7) on $K$,
$$
B\le(1+\delta)J\le(1+\delta)(1-2\delta)H\le(1-d)H .
$$
On the outer annulus $(1-\delta)(1+\sigma)\ge1+\delta$, so $W_*\ge B$ even at the crossings. On both inner circles $(1-\delta)\lambda/2>(1+\delta)\lambda/16$, so $W_*>B$.

For continuous data use $W=W_*$. Otherwise Appendix A gives continuous $W$ satisfying the first two conditions in (8) with $W\ge W_*$ on $K$. By continuity the strict inner inequalities persist in thin annuli about the two chosen circles within $K$. Take $\chi$ to be the product of two smooth cutoffs rising from zero to one in these annuli and a third decreasing from one to zero inside the outer annulus. This proves (8). All choices are independent of $R$.

## 4. A correction on the parameter plane

Use $A=1+R$, $Q(z)=1+|z|$, and $\lesssim$ for constants independent of $R\ge1$ and the displayed evaluation point. For continuous plurisubharmonic $\phi$ on $\mathbb C^n$ and a closed $(0,1)$ form $g$ (closed under $\bar\partial$) with finite right side, Appendix B gives $\bar\partial u=g$ and
$$
\int |u|^2 e^{-\phi}(1+|z|^2)^{-2}\,dV
\le\int |g|^2 e^{-\phi}\,dV .
\tag{10}
$$
First take $n=1$, $\phi=2RW$ and $g=T_R\bar\partial\chi/w$, extended by zero near the nodes. This form is closed by dimension. Its weighted squared norm is $\lesssim R^4$ by (6), (8) and compact support away from $w=0$. Set
$$
G=-\chi T_R+wu .
$$
Its distributional $\bar\partial$ vanishes, so $G$ is entire. Here and below a locally square integrable distributional solution of the homogeneous equation is holomorphic, as is seen by mollifying locally and using the holomorphic mean bound to turn local $L^2$ convergence into local uniform convergence. Near the nodes $u$ is holomorphic and $\chi=0$, so $G(\pm i)=0$. Near the band $T_R+G=wu$ with $u$ holomorphic. By compactness, fixed-radius disks around the band lie where $W<-b$ and $\chi=1$. Thus (10) and the mean bound give
$$
\sup_{[-T,T]}|T_R+G|\lesssim R^2e^{-bR}.
\tag{11}
$$

For a global estimate take a disk about $t$ of radius $\ell=A^{-2}Q(t)^{-4}$. By (4), $H^2$ is Lipschitz with constant $\lesssim Q(t)^3$ on the unit disk about $t$, using the first expression there and $||w|-|w'||\le|w-w'|$. Hence $R\operatorname{osc} H\lesssim1$ on the small disk. The local unweighted $L^2$ norm of $u$ is bounded by
$$
\lesssim R^2 Q(t)^2\exp\{R[(1-d)H(t)+\eta]\}
$$
by (8), (10). Multiplication by $w$ costs at most a further constant times $Q(t)^2$, and $\chi T_R$ satisfies the resulting bound by (6), (8). The mean estimate for $G$ costs a factor $\lesssim\ell^{-1}$, giving
$$
|G(t)|\lesssim A^4Q(t)^8\exp\{R[(1-d)H(t)+\eta]\}.
\tag{12}
$$
Average over the group generated by $G(t)\mapsto G(-t)$ and $G(t)\mapsto\overline{G(\bar t)}$. Since $T_R$ has these symmetries and $H$ is invariant under both argument reflections, (11), (12) and the two zeros persist. Henceforth $G$ is even with real Taylor coefficients.

## 5. Extension across the singular dispersion curve

For $z\in\mathbb C^2$ let
$$
\mathcal P(z)=z_1^4-z_1^2-z_2^2,\qquad
G_0(z)=G(\sqrt{z_1^2-1}).
$$
The series in $z_1^2-1$ makes $G_0$ entire. Its restriction to $k(t)$ is $G(t)$ and $G_0(0)=0$. On $|\mathcal P|\le R^{-2}$ pick one of the two roots $t^2=z_1^2-1$ such that $|z_2-z_1t|\le R^{-1}$. This follows because the product of the two distances is $|\mathcal P|$, including for repeated roots. Thus $H(t)=|\operatorname{Im}(z_1,z_1t)|\le|\operatorname{Im}z|+R^{-1}$ and $|t|\le1+|z|$. In this tube,
$$
|G_0(z)|\lesssim A^4 Q(z)^8 e^{R[(1-d)|\operatorname{Im}z|+\eta]} .
\tag{13}
$$

Take a smooth cutoff $\rho$ on $\mathbb C$ equal to one on $|\zeta|\le1/2$ and zero on $|\zeta|\ge1$, and $\beta=\rho(R^2\mathcal P)$. Apply (10) with $n=2$ and
$$
\phi=2R(1-d)|\operatorname{Im}z|+15\log(1+|z|^2),\qquad
g_2=G_0\bar\partial\beta/\mathcal P .
$$
Convexity and the positive complex Hessian of the logarithm give plurisubharmonicity. The form is zero on an open tube containing the whole zero set and is closed elsewhere by holomorphy of $G_0/\mathcal P$. On the derivative support, $|\mathcal P|^{-1}\le2R^2$ and $|\bar\partial\beta|\lesssim R^2Q^3$. Thus the right side of (10) is at most
$$
\lesssim A^{16}e^{2R\eta}\int_{\mathbb R^4}Q^{-8}\,dV<\infty
$$
because $2(8+3)-30=-8$. If $u_2$ is the resulting solution, then
$$
F=\beta G_0-\mathcal P u_2
$$
is entire by cancellation. On the inner tube $u_2$ is holomorphic, so $F=G_0$ pointwise on $\mathcal P=0$, even at its singular origin. No restriction of an arbitrary $L^2$ representative to a null set is being used.

On the ball about $z$ of radius $A^{-1}$ the exponential in (13) varies by a bounded factor. Undoing the weights in (10) bounds the local $L^2$ norm of $u_2$ by a constant times $A^8Q(z)^{17}$ times that exponential. The polynomial $\mathcal P$ costs $Q^4$ up to constants, the direct term is bounded using (13), and the four-dimensional mean bound costs $A^2$. Therefore
$$
|F(z)|\lesssim A^{10}Q(z)^{21} e^{R[(1-d)|\operatorname{Im}z|+\eta]} .
\tag{14}
$$
Average with $\overline{F(-\bar z)}$. This preserves (14) and the curve values, since $\mathcal P$ has even real coefficients and $G_0(z)=\overline{G_0(-\bar z)}$. In particular $F(0)=0$.

## 6. Support, sign and the resistance integral

Let $\psi$ be a fixed nonnegative smooth probability supported in the unit disk. Invert $F\widehat\psi$ using $(2\pi)^{-2}e^{-iz\cdot X}$ on the real plane, calling the result $q_R$. Integration by parts in a coordinate with largest $|z_j|$ gives for every $N$
$$
|\widehat\psi(z)|\lesssim_N Q(z)^{-N}e^{|\operatorname{Im}z|}.
$$
Taking $N$ arbitrarily large gives smooth inversion, reality by the Fourier symmetry, and
$$
\|q_R\|_\infty\lesssim A^{10}e^{R\eta},\qquad
\operatorname{supp}q_R\subset\{|X|\le(1-d)R+1\}.
\tag{15}
$$
Indeed for $X\ne0$ shift the plane by $-isX/|X|$ with fixed $s>0$, one coordinate at a time. The vertical boundary integrals vanish by (14) with the decay of $\widehat\psi$, for example $N=26$ gives power $-5$ on any bounded range of shifts. On the shifted plane the integral is bounded by a constant times
$$
A^{10}e^{R\eta+s((1-d)R+1-|X|)}
\int_{\mathbb R^2}(1+|u|)^{-5}\,du .
$$
Let $s\to\infty$ outside the stated disk. Now Fourier inversion gives $\widehat q_R=F\widehat\psi$ on the real plane, in particular $\int q_R=0$.

For $R\ge4/d$ and $X$ in (15), every $|Y|\le1$ has $|X-Y|\le(1-d/2)R$. Since a third of the angles have $\cos\theta\ge1/2$, on this support
$$
(p_R^0*\psi)(X)\ge\tfrac13 e^{cR},\qquad
c=(\epsilon/2)\sqrt{1-(1-d/2)^2}>0 .
$$
Choose $0\le\eta<c$ in (8) before solving either equation, which is possible since $d,\epsilon$ were fixed first. The ratio of the bound in (15) to this lower bound tends to zero. Outside this support only the nonnegative reference remains. Thus $p_R^0*\psi+q_R$ is smooth and nonnegative for all sufficiently large $R$, supported in radius $R+1$. Its mass is $\int p_R^0\ge\pi R^2$ by Jensen's inequality for $I_0$. On the real band the transform is $(T_R+G)\widehat\psi(k(t))$. Dividing by the mass gives the band conclusion by (11), $|\widehat\psi|\le1$ and $b>a$.

**From a band to the full integral.** Fix $\tau>0$ and choose $T>1$ with $\tau(1+T^2)/2>a$ before the construction. Convolve the band probability with the tilted spherical projection of §2 at radius $\tau R$ and tilt $1+T^2$, normalized to mass one. For $|t|\ge T$ the spherical frequency in (6) is real. In the spherical probability convention the numerator has modulus at most one while the denominator is at least $c_0 e^{\tau R(1+T^2)/2}$ by the cap $X_3\ge\tau R/2$, of fixed positive spherical probability $c_0$. Each factor has modulus at most one at all real frequencies. This yields the uniform bound $e^{-aR}$ on the entire curve for large $R$.

Convolve once more with $\psi$. The resulting admissible pressure has radius at most $S=(1+\tau)R+2$ and
$$
D(S)\le e^{-2aR}\int_{\mathbb R}(1+t^2)^{3/2}|\widehat\psi(k(t))|^2\,dt .
$$
The integral is finite as $|k(t)|=1+t^2$ on the real axis. Every sufficiently large $S$ occurs. Taking the lower limit gives $a/(1+\tau)$, hence (2) by letting $\tau\downarrow0$ and $a\uparrow\xi$. There is no uniformity requirement in either parameter.

**One finite choice for the certificate.** For the strict decimal bound alone take
$$
\begin{gathered}
a=3.2480502,\quad b=3.2480503,\quad\lambda=\tau=10^{-8},\quad T=30000,\\
C=8,\quad M=2\cdot10^9,\quad L=10^{11},\quad r=10^{-24},\\
\delta=10^{-72},\quad d=\delta/2,\quad\epsilon=10^{-62},\quad\eta=0 .
\end{gathered}
$$
The companion [checker](check.py) verifies the rational comparisons in §§1–6, including $a/(1+\tau)=324805020/100000001>3.24805$. These small margins serve an existence proof. They give no practical threshold radius. The [output](check-output.txt) concerns scalar inequalities only.

## Appendix A. General subharmonic data

**Small circles at the critical exponent.** Suppose $f$ is subharmonic near zero, $f(0)=0$, $f(z)\le C_1\sqrt{|z|}$, $C_1>0$. For each $c_1>0$ there are arbitrarily small $r$ on whose entire circle $f\ge-c_1\sqrt r$.

Otherwise each sufficiently small radius has a strict failure. Choose any closed interval $[s_0,s_0+D]$ of logarithmic radii within that range. Smooth $f$ by a nonnegative smooth radial probability of support radius $h<e^{s_0}$, writing $f_h$ for the result. We can keep a strict failure on every circle of this interval. Indeed at a failing point upper semicontinuity gives a neighborhood where $f$ is strictly below a constant which itself lies below $-c_1 e^{s/2}$ for $s$ in a small open interval around that radius's logarithm. Keeping the angle fixed, shrink this interval so that the corresponding arc of the radial ray stays a positive distance from the neighborhood boundary. Finitely many such intervals cover the chosen compact interval. Take $h$ below all the corresponding distances and small enough that convolution is defined on the full disk of interest. Although $h$ can depend on the interval, $f_h(0)\ge0$ by the submean property and $f_h(e^{s+i\theta})\le2C_1 e^{s/2}$ uniformly there.

Write
$$
F(s,\theta)=f_h(e^{s+i\theta})+c_1e^{s/2},\quad U=F_+,\quad
N(s)=\left(\int_0^{2\pi}U^2\,d\theta\right)^{1/2}.
$$
The circular mean gives $\int U\,d\theta\ge2\pi c_1 e^{s/2}$. Hence $0<N\le C_2e^{s/2}$ with $C_2=\sqrt{2\pi}(2C_1+c_1)$. On each circle cut at a zero of $U$. The sine series on an interval of length $2\pi$ with zero endpoints gives $\int U_\theta^2\ge N^2/4$. This is a separate estimate on each circle and involves no derivative of a choice of zero.

Since $F_{ss}+F_{\theta\theta}\ge c_1e^{s/2}/4$ by the polar Laplacian, angular integration by parts gives, almost everywhere,
$$
NN''+(N')^2=\int(U_s^2+U F_{ss})\,d\theta
\ge\int U_s^2\,d\theta+N^2/4+(c_1e^{s/2}/4)\int U\,d\theta .
$$
Indeed $(F_+)^2$ is locally $C^{1,1}$ and $\partial_j U={\bf1}_{F>0}\partial_j F$ almost everywhere, so the second derivative identity follows by differentiating $2U F_s$ weakly. The positive $N$ is also locally $C^{1,1}$. Cauchy–Schwarz gives $(N')^2\le\int U_s^2$. Thus $n=e^{-s/2}N$ satisfies
$$
0<n\le C_2,\qquad n''+n'\ge \pi c_1^2/(2C_2).
$$
Test with $\omega((s-s_0)/D)$ for a nonnegative smooth bump of integral one supported inside $(0,1)$. Integration by parts gives
$$
D\pi c_1^2/(2C_2)\le C_2\big(D^{-1}\|\omega''\|_1+\|\omega'\|_1\big),
$$
impossible as $D$ can be arbitrarily large. Apply this result to $v(i+z)$ using (5) and $c_1=\lambda/4$. Evenness supplies the same radius at the other node.

**Continuous weight for rough data.** Fix $0<\eta\le1$ after $d,\epsilon$ have been chosen. Let $\alpha=\delta/4$, so $(1-d)(1-\alpha)>1-\delta$. Repeat the auxiliary construction of §3 with new depth $C_2'$ satisfying $(1-d)\alpha\,9 C_2'/16>b+1$ and scale $M_2\ge\max(2(1+T^2),8C_2')$. With the resulting $U_2$ set
$$
W_2=(1-d)((1-\alpha)H+\alpha U_2(w))+\eta .
$$
Then $W_2<-b$ on the band and $W_2\le(1-d)H+\eta$ globally. By (9), $U_2(w)\ge0$ on a collar $L'\le|t|\le2L'$ with $L'>3L$ sufficiently large. There $W_2\ge(1-\delta)H+\eta$.

On the disk of radius $2L'$ convolve $W_*$ with a sufficiently small smooth radial probability. Its convolution $W_h$ is subharmonic and
$$
W_*\le W_h\le(1-\delta)H+\eta/2,\qquad W_h<-b\ \text{on the band}.
$$
The lower bound is submean, the upper bound follows from uniform continuity of $H$ on a slightly larger disk, and upper semicontinuity gives a neighborhood of the compact band with the strict bound for $W_*$. Use $\max(W_h,W_2)$ inside the disk and $W_2$ outside. They coincide throughout the collar, giving the required continuous subharmonic $W$. In particular no control of a fixed convolution error at infinity is assumed.

## Appendix B. The weighted estimate on the whole space

Here is a derivation of the form of [Hörmander's weighted estimate](https://www.math.ens.psl.eu/~benoist/refs/Hormander.pdf#page=103) needed in (10). The proof below uses only continuous finite weights, including the nonsmooth norm in §5.

First let $\phi$ be smooth and plurisubharmonic. Put $\Phi=\phi+2\log(1+|z|^2)$ and use the $L^2$ inner product with density $e^{-\Phi}$, linear in its first argument, with increasing multi-indices orthonormal for forms. Let $T,S$ be the maximal distributional $\bar\partial$ operators in degrees zero and one. They are closed and densely defined, with $\operatorname{ran}T\subset\ker S$. For a compactly supported smooth $(0,1)$ form $h=\sum h_j\,d\bar z_j$,
$$
\|T^*h\|^2+\|Sh\|^2
=\sum_{j,k}\|\partial_{\bar z_k}h_j\|^2+
\int\sum_{j,k}\Phi_{z_j\bar z_k}h_j\overline{h_k}\,e^{-\Phi}\,dV .
$$
Indeed $T^*h=\sum_j D_j h_j$ with $D_j=-\partial_{z_j}+\Phi_{z_j}$. Moving $D_k$ across the inner product and commuting $\partial_{\bar z_k}$ past $D_j$ leaves the displayed Hessian and the mixed terms $\sum_{j,k}(\partial_{\bar z_k}h_j,\partial_{\bar z_j}h_k)$, which cancel against the mixed part of $\|Sh\|^2$. The logarithm has complex Hessian bounded below by $(1+|z|^2)^{-2}I$ before multiplication by two, directly by Cauchy–Schwarz. Consequently
$$
\|T^*h\|^2+\|Sh\|^2\ge 2\int |h|^2(1+|z|^2)^{-2} e^{-\Phi}\,dV .
$$
This inequality extends to $\operatorname{Dom}T^*\cap\operatorname{Dom}S$. First multiply by cutoffs at radius $j$ with gradients $O(1/j)$, so product-rule errors vanish in norm. Then mollify on the fixed compact support. The derivative parts have constant coefficients and commute with mollification. Smooth zeroth-order coefficients give vanishing errors by local $L^2$ convergence, with weighted and unweighted norms equivalent there. The formula for $T^*$ used here follows distributionally by testing against compactly supported functions, and the cutoff rule follows by testing its adjoint relation on $\operatorname{Dom}T$.

For any $h\in\operatorname{Dom}T^*$ let $h_0$ be its orthogonal projection onto $\ker S$. The difference is orthogonal to $\operatorname{ran}T$, hence lies in $\ker T^*$. Therefore $T^*h_0=T^*h$ and $h_0$ is in both domains above. Our $g$ belongs to $\ker S$ by the assumed bound and closedness. If $I=\int|g|^2e^{-\phi}$, weighted Cauchy–Schwarz yields
$$
|(h,g)|=|(h_0,g)|\le I^{1/2}
\left(\int |h_0|^2(1+|z|^2)^{-2}e^{-\Phi}\,dV\right)^{1/2}
\le (I/2)^{1/2}\|T^*h\|.
$$
The functional $T^*h\mapsto(h,g)$ thus extends to the closure of the range, with representing vector $u$ of norm at most $(I/2)^{1/2}$. The adjoint relation gives $Tu=g$ since $T$ is closed. This proves (10) with room in its constant.

Finally replace a continuous plurisubharmonic $\phi$ by its convolutions with shrinking smooth radial probabilities. They are smooth plurisubharmonic majorants by submean and converge locally uniformly. The right sides stay bounded by $I$, so the solutions have bounded local $L^2$ norms. A diagonal weak limit on balls solves the equation distributionally. Local uniform convergence of the weights and weak lower semicontinuity give (10) on each ball with the same bound, and exhaustion proves it globally.
