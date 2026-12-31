# The sharp finite-displacement cost for a pressure-release sphere

For [PC-91607, proposal 15787](https://github.com/OpenRSI-Foundation/physics-commons/issues/15787), the prediction holds. In the notation of the question,
$$
 \lim_{x\to\infty}x^{1/3}\Delta(x)
 =\frac{(1-c)T_0}{\max_u\overline G(u)} .
$$
The proof allows arbitrary changing axisymmetric spectra, with no regularity imposed. The last section uses a short rational certificate for the shape of $G$.

I use [Zhang and Cui's fixed local proof](https://github.com/DelicateNorman/acoustic-pulling-restoration/blob/de715c706b05ca111c9e6d7a594eadf02cd414eb/proof.md), abbreviated ZC. Their §7 suggests the semicircle average for a particular packet. The key point for the converse is that the **whole** grazing component has a positive distribution of responses, with semicircle radii at most one and weights proportional to the radii squared. The varying azimuthal orders of the displaced wave enter explicitly. A separate argument shows that a maximizer for the endpoint works over the full displacement interval.

## 1. Local inputs and notation

Write $R=x^{1/3}$, $X=n_x$, $Z=n_z$ as multiplication operators, $L$ for harmonic degree and
$$
 D(f)=1-c+F_z(0),\qquad U_s=e^{isRX},\qquad
 J=-ix[S^*XS,X].
$$
Here $[B,C]=BC-CB$. With $t=s/R^2$ one has $F_x'(t)=\langle U_s f,J U_s f\rangle$. Axisymmetry gives $F_x(0)=0$. Thus for $0\le\rho\le1$ the relevant quantity is
$$
 B_\rho(f)=2\int_0^1\langle U_{\rho\tau} f,J U_{\rho\tau}f\rangle\,d\tau .       \tag{1}
$$
It equals $2F_x(t)/t$ at $t=\rho/R^2>0$ and $2F_x'(0)$ at $\rho=0$.

Here are the precise inputs from ZC §§2–6. Use $r_l=\overline S_l S_{l+1}=e^{i\delta_l}$, $\sigma_l=\operatorname{Im}r_l$, $d_l=\delta_{l-1}-\delta_l$ for $l\ge1$, $b=l/x$, $u_l=(l-x)/R$.

- On $0\le b\le1-\eta$ for fixed $\eta>0$, $\delta_l=\delta(b)+O_\eta(1/x)$ with $\delta(b)=2\arccos b$, $\sigma_l=O_\eta((l+1)/x)$ and $xd_l=-\delta'(b)+o_\eta(1)$ where defined.
- Uniformly over $l\ge1$, $R^2d_l=G(u_l)+o(1)$. Also $r_l\to1$ uniformly for bounded $u_l$. These follow by combining ZC (2)–(3), since $G$ is continuous and vanishes at both infinities.
- For unit aperture-supported zonal $f$ with $D(f)\to0$, the degree mass concentrates at $b_0=\sqrt{(1+c)/2}$. In the quadratic form $2\langle f,Jf\rangle$ the sum over $l<(1-\eta)x$ in the diagonal and the $l,l+2$ terms tends to $T_0$ if $0<\eta<1-b_0$ (ZC §4). For sufficiently small fixed $\eta$, ZC (6) gives
$$
 D(f)\ \ge\ (1-c-C\sqrt\eta)\sum_{l\ge(1-\eta)x}|f_l|^2
                   -O_\eta((1+\log x)/x).                            \tag{2}
$$
- We will use the actual aperture-supported packets of ZC §6 with the grazing parameter chosen afresh below. Their concentration and deficit estimates do not require this parameter to maximize $G$.

## 2. The derivative in arbitrary azimuthal orders

Write $X=A+A^*$ with $A$ the part raising degree by one. Thus $S^*XS=A\bar r_L+r_L A^*$. Direct multiplication gives the following blocks of $J$ on input of degree $l$,
$$
 \begin{aligned}
 J_{l,l}&=2x\big(\sigma_l A^*A-\sigma_{l-1}AA^*\big)|_l,\\
 J_{l+2,l}&=-ix(\bar r_{l+1}-\bar r_l)A^2|_l .
 \end{aligned}                                                     \tag{3}
$$
The other blocks are adjoints or zero, with missing indices omitted. Let $M_X$ denote angular momentum about the first axis. It commutes with $X$ and preserves degree. In harmonics around that axis $A$ has squared weights $((l+1)^2-m_X^2)/((2l+1)(2l+3))$ by the associated Legendre recurrence. Subtraction gives
$$
 [A^*,A]|_l=\frac{4M_X^2-1}{(2l-1)(2l+1)(2l+3)}\bigg|_l .           \tag{4}
$$
In particular this block is $O(1/(l+1))$ in norm. Writing the diagonal in (3) via the difference of the $\sigma$'s and (4) shows that $\|J\|=O(R)$ globally, and $J$ is bounded by $O_\eta(1)$ on degrees $l\le(1-\eta)x$. This includes small $l$ by the estimate for $\sigma_l$.

Define $V=i(A-A^*)$ and $D_L=(L-x)/R$. On inputs with $l\ge\kappa x$ for any fixed $\kappa>0$, in operator norm,
$$
 J/R=-V^2G(D_L)+o(1).                                               \tag{5}
$$
Indeed for bounded $u_l$, $R^2(\sigma_l-\sigma_{l-1})=-G(u_l)+o(1)$ and $-iR^2(\bar r_{l+1}-\bar r_l)=G(u_l)+o(1)$. The same formulas hold uniformly by the small tails of $R^2d_l$ and $G$. Shifting $l$ by a bounded amount changes $G(u_l)$ by $o(1)$. The scaled term $2R^2\sigma_{l-1}[A^*,A]$ is $O(R^2/x)$ there. These estimates give (5) from (3) since $-V^2=A^2+(A^*)^2-A^*A-AA^*$.

## 3. Separating the interior

Assume $RD(f)=O(1)$, as suffices for a possible violating sequence. Choose a fixed small $\eta>0$ with $b_0<1-2\eta$. Let $P,Q$ be smooth real functions of $L/x$ with $P^2+Q^2=1$, $0\le P,Q\le1$, $Q=0$ below $1-2\eta$ and $Q=1$ above $1-\eta$. By (2) with $2\eta$, $\|Qf\|^2=O_\eta(1/R)$. Since $X$ and $J$ have degree widths one and two, $\|[X,P]\|=O_\eta(1/x)$ and $\|[J,P]\|=O_\eta(R/x)$, and similarly for $Q$. Integrating the commutator of $P$ with the exponential gives $\|[U_s,P]\|=O_\eta(R/x)$ for $0\le s\le1$. Consequently
$$
 B_\rho(f)=B_\rho(Pf)+B_\rho(Qf)+o(1)                               \tag{6}
$$
uniformly in $\rho$, since commuting the cutoffs through the conjugated derivative costs $O_\eta(R^2/x)$.

We claim $B_\rho(Pf)=T_0+o(1)$ uniformly. At $\rho=0$ this follows from ZC §4 quoted above, since the bounded interior coefficients and concentration make the change of cutoff negligible. The following details justify stability under $U_s$ without any phase expansion of the input.

A unit vector supported in a set of degrees leaks under $U_s$ to distances $\ge d$ in norm at most $\sum_{j\ge d}R^j/j!$, by the bandwidth of $X$. For $d$ proportional to $x$ this is smaller than every inverse power of $x$. Thus $U_sPf$ remains concentrated near $b_0$ and has negligible tail even after applying $J$ above $(1-\eta/2)x$.

Take a smooth function $H$ of $L/x$ supported in a compact subinterval of $(0,1)$ and identically one near $b_0$. On this support the blocks of $HJH$ can be approximated to $o(1)$ in norm by a bounded operator $K$ with $\|[K,X]\|=O(1/x)$. In detail, replace in (3)
$$
 x(\sigma_l-\sigma_{l-1})\ \longmapsto\ \delta'(b)\cos\delta(b),\qquad
 -ix(\bar r_{l+1}-\bar r_l)\ \longmapsto\ -\delta'(b)e^{-i\delta(b)},
$$
and replace $2x\sigma_{l-1}[A^*,A]$ by $\sin\delta(b)\,M_X^2/(x^2 b^3)$ using (4). Keep the two cutoffs and adjoints. The errors are uniform by §1 and $\|M_X|_l\|=l$. Smooth degree multipliers commute with $X$ up to $O(1/x)$, and so do $A,A^*$ on this band by (4). The factor $M_X^2/x^2$ commutes exactly and is bounded on the band and its neighboring degrees. This proves the assertions on $K$. The concentration and tail bounds allow $J$ to be replaced by $HJH$ in the expectation to $o(1)$ at every $s$. Finally $\|U_s^*K U_s-K\|=O(R/x)$, proving the claim.

## 4. Transport at grazing degrees

Let $g$ be any unit zonal vector supported on $l\ge\kappa x$ with $\kappa>0$ fixed. We construct a probability measure $\mu_g$ on $\mathbb R\times\mathbb T$ such that uniformly in $g$ and $s\in[0,1]$,
$$
 R^{-1}\langle U_sg,J U_sg\rangle
 =-\int\!\int_0^{2\pi} v^2 G(u+sv)\,\frac{d\beta}{2\pi}\,d\mu_g(u,\alpha)
    +o(1),\qquad v=\cos\alpha\sin\beta .                             \tag{7}
$$

### Constant shifts

Use complex spherical harmonics with the usual Condon–Shortley phase and azimuthal order $m$ about the original $z$ axis. Embed coefficients by zero extension in $\ell^2(\mathbb Z^2)$ on $(l,m)$, extending $A,X,V$ by zero on the complement and using the same diagonal definition of $D_L$ everywhere. For $\epsilon=\pm1$ the forward matrix elements of $X=\sin\theta\cos\varphi$ are
$$
 \langle l+1,m+\epsilon|A|l,m\rangle
 =-\frac{\epsilon}{2}
  \sqrt{\frac{(l+\epsilon m+1)(l+\epsilon m+2)}{(2l+1)(2l+3)}} .
$$
This is the associated Legendre multiplication recurrence for $\sin\theta\,e^{\pm i\varphi}$, with the factor $1/2$ from the cosine. Thus on $l\ge\kappa x/2$, $|m|\le 10R+4$, replace $A$ by the constant shift
$$
 A_0=T_l(T_m^{-1}-T_m)/4
$$
where $T_l,T_m$ raise their respective indices by one. The errors for $A$ and its adjoint there are $O_\kappa(R/x)$ in operator norm by bounded bandwidth. Use $X_0=A_0+A_0^*$, $V_0=i(A_0-A_0^*)$. Under the unitary Fourier transform using $e^{i(l\alpha+m\beta)}$ and normalized torus measure their symbols are
$$
 X_0=\sin\alpha\sin\beta,\qquad V_0=\cos\alpha\sin\beta .
$$

Both $X$ and $X_0$ have norm at most one and change $l,m$ by at most one. Starting from $g$, the exponential series beyond $\lceil 10R\rceil$ is exponentially small in $R$ by the factorial bound. Hence $e^{isR X_0}g$ stays in the above band up to exponentially small errors. Duhamel's formula gives $\|(U_s-e^{isR X_0})g\|=O_\kappa(R^2/x)+o(1)=o(1)$. The same band estimate permits replacement of $V$ by $V_0$ in (5), since the diagonal $G(D_L)$ preserves support. It remains to compute the expectation of
$$
 e^{-isRX_0} V_0^2 G(D_L)e^{isRX_0}.                                \tag{8}
$$

### A positive distribution for the response

Let $h=\lfloor\sqrt R\rfloor$ and $W_n=h^{-1/2}\mathbf1_{n\le L<n+h}$ for $n\in\mathbb Z$. They satisfy $\sum_n W_n^2=I$. Set
$$
 d\mu_g(u,\alpha)=\sum_n\delta_{(n-x)/R}(du)
  \left|\sum_l (W_n g)_{l,0}e^{il\alpha}\right|^2\frac{d\alpha}{2\pi}.
$$
This has mass one by Parseval. To evaluate (8), first replace $G(y)$ by $e^{izy}$ for fixed real $z$. Then $e^{izD_L}$ translates $\alpha$ by $z/R$ with an extra constant phase. The resulting operator is
$$
 V_0^2 e^{iszV_0} e^{izD_L}+O(z^2/R)
$$
in norm by Taylor expansion of $X_0(\alpha+z/R,\beta)-X_0(\alpha,\beta)$.

For $C=V_0^2 e^{iszV_0}$, replacing the expectation of $C e^{izD_L}$ by the sum of the expectations on $W_n g$ costs $o(1)$ uniformly in $s$ for fixed $z$. Indeed
$$
 \sum_n\|[W_n,T_l^a T_m^b]\psi\|^2
 \le 2|a|\,\|\psi\|^2/h
$$
by counting the two ends of a window. This gives the replacement for finite sums of shifts by Cauchy–Schwarz and commutation of $W_n$ with $D_L$. Approximate $C$ uniformly by such sums by truncating its exponential series. On each localized vector $e^{izD_L}$ differs from $e^{iz(n-x)/R}$ by at most $|z|h/R$. In Fourier space the localized input is independent of $\beta$, yielding exactly the average of $v^2 e^{iz(u+sv)}$ in (7), up to $o(1)$.

Fourier inversion and dominated convergence now give the corresponding identity for smooth compactly supported functions of $D_L$, since the exponential expectations and averages are bounded uniformly. Approximation in sup norm gives it for $G\in C_0(\mathbb R)$. All errors were uniform in the input and $s$. This proves (7).

## 5. The universal endpoint bound and its attainment

Define
$$
 H_\rho(u)=\frac2\pi\int_{-1}^1 G(u+\rho w)\sqrt{1-w^2}\,dw,
 \qquad M=\max_u H_1(u).
$$
In particular $H_0=G$ and $H_1=\overline G$. From (1) and (7),
$$
 B_\rho(g)/R=-\int a^2 H_{\rho a}(u)\,d\mu_g(u,\alpha)+o(1),
 \qquad a=|\cos\alpha|.                                               \tag{9}
$$
Indeed averaging $2v^2G(u+\rho\tau v)$ over azimuth and $0\le\tau\le1$ gives the stated density by integrating first over $\tau$ and then over $|\sin\beta|$ with its arcsine law. At the endpoint,
$$
 a^2 H_a(u)=\frac2\pi\int_{-a}^a G(u+w)\sqrt{a^2-w^2}\,dw
 \ \le\ H_1(u)\le M .
$$
This uses positivity of $G$. It is valid also at $a=0$. Equations (6) and (9), applied to $g=Qf/\|Qf\|$ when nonzero, show
$$
 B_1(f)\ge T_0-M R\|Qf\|^2+o(1).
$$
Therefore $F_x(R^{-2})<0$ and (2) with $2\eta$ give
$\liminf RD(f)\ge(1-c-C\sqrt{2\eta})T_0/M$. Sending $\eta$ to zero proves the lower bound, since any violation for the infimum gives a sequence with $RD(f)$ bounded.

For the upper bound choose a maximizer $u_*$ of $H_1$. Section 6 proves
$$
 H_\rho(u_*)\ge H_1(u_*)\qquad(0\le\rho\le1).                         \tag{10}
$$
Use the ZC §6 packets $f^0,f^1$ with grazing center $x+u_*R$. To recall the construction, in the coordinate $y(\theta)=\sqrt{2\pi\sin\theta}\,f(\theta)$ take a smooth unit bump supported in $(-1,1)$, scaled to width $w$ and centered at $\theta_c$, multiplied by $e^{iL_c\theta}$. With $\theta_0=\arccos c$ use
$$
 (w,\theta_c,L_c)=(x^{-1/2},\theta_0-2w,b_0x)
 \quad\text{and}\quad (x^{-1/6},2w,x+u_*R)
$$
respectively, where $w$ in each center denotes that packet's width. Their angular supports are disjoint and inside the aperture for large $x$. For fixed $\gamma>T_0/M$ put
$$
 f=\sqrt{1-\gamma/R}\,f^0+\sqrt{\gamma/R}\,f^1 .
$$
ZC §6 yields $RD(f)\to(1-c)\gamma$. Also $\|Qf^0\|=O_\eta(x^{-1/2})$ and $\|(1-Q)f^1\|=O_\eta(x^{-5/6})$ by their degree moment estimates. Consequently $R\|Qf\|^2\to\gamma$ and $g=Qf/\|Qf\|$ differs from $f^1$ by $o(1)$ in norm.

The degree distribution of $f^1$ has $(l-x)/R\to u_*$ in probability. Thus the first coordinate of $\mu_g$ concentrates at $u_*$, since the windows shift it by at most $h/R=o(1)$. Furthermore $\langle f^1,Z f^1\rangle\to1$ by angular support. The zonal $Z$ off-diagonals tend to $1/2$, so $\operatorname{Re}\sum_l\bar g_{l,0} g_{l+1,0}\to1$. The integral of $\cos\alpha$ against $\mu_g$ is this sum's real part times $(1-1/h)$. Hence $a\to1$ in probability. The continuity and boundedness of $G$ with vanishing tails give uniform convergence of the averages in (9) to $-H_\rho(u_*)$ for $0\le\rho\le1$ (with the leading minus sign). We conclude from (6) that
$$
 B_\rho(f)=T_0-\gamma H_\rho(u_*)+o(1)
 \le T_0-\gamma M+o(1)<0
$$
uniformly. This includes the strict derivative condition at zero. Letting $\gamma$ decrease to $T_0/M$ proves the claimed upper bound.

## 6. Why the endpoint suffices for the constructed beam

First $G$ increases strictly up to zero and decreases strictly afterwards. To see this, $G'$ has the sign of $p p''-2(p')^2$. At zero the expression vanishes by
$$
 p^{(j)}(0)=\frac{2^j}{\sqrt\pi}3^{(j+1/2)/3-1}
             \Gamma((j+1/2)/3)
$$
and the gamma reflection identity. Symmetrize the double integral for the expression. For integration variables $v,w>0$ the extra polynomial factor is $2((v+w)^2-6vw)$. Setting $s=v+w$, $z=v/s$, the expression becomes
$$
 \frac2\pi\int_0^\infty s^2 e^{2us-s^3/3}
 \int_0^1 (1-6z(1-z))\,e^{s^3 z(1-z)}\frac{dz}{\sqrt{z(1-z)}}\,ds .
$$
After normalization by the positive inner weight, the mean of $z(1-z)$ increases strictly with $s^3$ since its derivative is a positive variance. Thus the inner integral changes sign at most once, from positive to negative. It must change sign since the outer integral vanishes at zero. Multiplication by $e^{2us}$ therefore makes the result strictly negative for $u>0$ and strictly positive for $u<0$, by comparison with the value of the multiplier at the sign change.

We use the following three strict comparisons, certified just below.
$$
 \begin{aligned}
 G''(u)&<0 &&(-0.66\le u\le0.40),\\
 G(-0.33+s)&>G(-0.33-s) &&(0.33\le s\le1),\\
 G(0.20+s)&<G(0.20-s) &&(0.20\le s\le1).
 \end{aligned}                                                       \tag{11}
$$
For $u\le-0.33$, $G(u+s)>G(u-s)$ for every $0<s\le1$. This follows from monotonicity if $u+s\le0$ and otherwise by the second comparison and monotonicity on the two sides. Similarly the reverse holds for $u\ge0.20$. Integration by parts gives
$$
 H_1'(u)=\frac2\pi\int_0^1 [G(u+s)-G(u-s)]\frac{s\,ds}{\sqrt{1-s^2}},
$$
so every maximizer lies in $(-0.33,0.20)$. For such $u$, the function $G(u+s)+G(u-s)$ decreases in $s\ge0$. Indeed when the arguments straddle zero their derivative signs suffice. When both are negative they lie in $[2u,0]$, and when both are positive they lie in $[0,2u]$. In either case the first comparison in (11) gives $G'(u+s)<G'(u-s)$ for $s>0$. Integrating the pair at $s=\rho w$, $0\le w\le1$, against the positive semicircle weight proves (10).

### Rational verification of (11)

Run `python -I -B check.py` using the Python standard library. The [program](check.py) uses rational and integer operations only, and [its output](check.txt) records the three checks.

Set $P=\sqrt\pi\,p/2=\int_0^\infty e^{2uy^2-y^6/3}\,dy$, so $G$ is a positive multiple of $P'/P^2$. All derivatives of $P$ are positive and increasing on the real axis. Put $M_j=P^{(j)}(0)$. For $j=0,1,2$ integrate $(2y^2)^j$ times the Taylor polynomial of $e^{-y^6/3}$ through indices 101 and 100 on $[0,2]$ for lower and upper bounds by Taylor's theorem. On the remaining half-line $(2y^2)^j\le 2y^5$, giving a tail at most $e^{-64/3}<10^{-8}$. The last inequality is checked by summing terms 0 through 24 for $e^{64/3}$. Integration by parts gives $M_{j+3}=(8j+4)M_j$.

For $j\le3$ use terms $M_{n+j}u^n/n!$ through $n=50$ for $P^{(j)}$. On $|u|\le3/2$ the absolute tail is at most twice the sum of the majorants at $3/2$ for $n=51,52,53$. Indeed the ratio after three indices is
$$
 \frac{(8(n+j)+4)(3/2)^3}{(n+1)(n+2)(n+3)}<1/2\qquad(n\ge51).
$$
Coefficients and tails are rounded outward on a grid of spacing $10^{-25}$. Horner evaluation encloses each product by using both endpoints, with integer floor for the lower bound and negative floor of the negative for the upper.

On each cell of width $1/4000$ the first comparison uses upper endpoints at the right and lower endpoints at the left to prove
$$
 P^2P'''+6(P')^3 < 6 P P' P'' .
$$
This is precisely the required sign after differentiating $P'/P^2$ twice. For the other two comparisons use cells $[k/100,(k+1)/100]$ in $s$. Both arguments remain on their respective sides of zero. For the second comparison the minimum of the left side occurs at the right endpoint and the maximum of the right side at the left endpoint. For the third comparison use the opposite endpoints. Thus the finite checks cover all three closed intervals.
