# Nonlinear Love-wave stability with two unknown profiles

For [PC-91563](https://github.com/OpenRSI-Foundation/physics-commons/issues/15718) put $D=\log(1/\delta)$ and $L=(\log D)/D$. Write $M_\eta^{\,0}$ for the same modulus with the first substrate fixed to $s=1,\ W=0$, leaving both profiles in the second substrate free.

**Theorem.** There is $\eta_0>0$ such that for every fixed $0<\eta\le\eta_0$,
$$
 M_\eta(\delta)=O_\eta(D^{-1/2}),\qquad
 M_\eta^{\,0}(\delta)=\Theta_\eta(L).
$$
Thus the general upper estimate improves by a factor $\sqrt{\log D}$ over the [fixed estimates of Zhang and Cui](https://github.com/DelicateNorman/love-wave-two-profile-stability/blob/1dfaba4d5052cb1f1632daf720f9b3401dbedb8f/proof.md). In the comparison to the unperturbed model the sharper order holds with the unknown speed present in the nonlinear forward equation. Their known-speed comparison assumes $W=0$ on both sides. Their antipodal lower construction compares two variable models. A different construction below keeps one model exactly unperturbed. These conclusions leave open whether the full two-model modulus is $O_\eta(L)$.

## 1. Common estimates

For clarity, $Q=s''/s$, and $s-1,W$ are real smooth functions compactly supported in $(0,1)$, extended by zero. The problem assumes $s>0$, $W>-1/2$ and $\|Q\|_{H^1}+\|W\|_{H^1}\le\eta$. Put
$$
 q=Q_A-Q_B,\quad w=W_A-W_B,\quad
 X=\|q\|_2+\|w\|_2,\quad X_c=\|e^{-2cx}q\|_2+\|e^{-2cx}w\|_2.
$$
The argument uses the two-sheet continuation and Wronskian reduction of §§2–3 of the fixed proof. Here are the details needed, including the dependence on $X$.

For either substrate let
$$
 y''=(\kappa^2+Q-p^2W)y,\qquad y=e^{-\kappa x}\quad (x\ge1),
 \qquad F=p\sin(p)y(0)+\cos(p)y'(0).
$$
The data consist only of the first roots of $F=0$ for $1\le\kappa\le2$, agreeing to within $\delta$. Write $Y=e^{\kappa x}y$. In the backward Volterra equation for $Y$ the inhomogeneous term is 1 and the kernel on $x\le t$ is
$$
 \frac{1-e^{-2\kappa(t-x)}}{2\kappa}(Q(t)-p^2W(t)).
$$
Ordered integration gives entire dependence on both parameters and convergence on compact sets to the free solution as $\eta\to0$. For $\Re\kappa\ge0,\ |\kappa|\ge1,\ |p|\le6$,
$$
 Y=1+O(\eta/|\kappa|),\qquad Y'=O(\eta)
$$
uniformly by the integral equation and its derivative. Hence in $\Re\kappa>K$ with $K$ large and fixed, $F$ has simple holomorphic roots
$$
 p_j(\kappa)=a_j+O(1/|\kappa|),\qquad
 a_j=(j+1/2)\pi,\quad j=0,1.
$$
Indeed $F/(\kappa Y(0))$ differs from $-\cos p$ by $O(1/|\kappa|)$ on small fixed disks about $a_j$, so Rouché's theorem applies.

Choose $b>K+1$ and later a large fixed $c>b+2$. On some disk $|\kappa-c|\le\rho$ with $0<\rho<1$,
$$
 |p_{j,A}(\kappa)-p_{j,B}(\kappa)|\le C\delta^\gamma\qquad(j=0,1) . \tag{1}
$$
In the free model connect the first root at $\kappa=3/2$ in the $p$ plane to each desired root at $c$, avoiding poles and critical points of $p\tan p$. The image gives a finite chain of simple inverse charts, continued in order even at a self-intersection. Uniform compact convergence and local root uniqueness preserve these chains for all sufficiently small $\eta$, ending at the roots above. The smallness on a real initial segment passes to a small complex disk by the two-constants theorem in a half-disk. Overlapping smaller disks and the three-circles inequality then propagate a fixed positive power. The constants in (1) may depend on the fixed choices $b,c$.

Evaluate both solutions at $p=p_{j,A}(\kappa)$ and define
$$
 G_j(\kappa)=\int_0^1 (q-p^2w)y_A y_B\,dx .
$$
This function is holomorphic for $\Re\kappa>K$. Differentiating the Wronskian and using its vanishing at 1 gives $G_j=y_A(0)F_B/\cos p$, so (1) bounds $G_j$ by $C\delta^\gamma$ on that disk. On $\Re\kappa\ge b$,
$$
 G_j(\kappa)=\mathcal L(q-a_j^2w)(\kappa)+O(X_{\Re\kappa}/|\kappa|),
 \quad \mathcal L u(\kappa)=\int_0^1 e^{-2\kappa x}u(x)dx . \tag{2}
$$
The constant in (2) is independent of $c$. The two rows $(1,-a_j^2)$ are independent. Plancherel in $\Im\kappa$ and (2) show that
$$
 \|G_j(b+i\cdot)\|_{L^2(\mathbb R)}\le C X .\tag{3}
$$
On the line $c+i\tau$ the errors in (2) have $L^2$ norms at most $C X_c/\sqrt c$. Take $c$ large enough to absorb these errors after matrix inversion and Plancherel, and only then fix the paths, $\rho$ and a sufficiently small $\eta_0$. On $|\tau|>N$ the $L^2$ tails of the two weighted transforms are $O_c(\eta/N)$ by the $H^1$ bound and zero extension. Thus for $N\ge1$
$$
 X\le C_c\left(\sum_{j=0}^1\|G_j(c+i\cdot)\|_{L^2(-N,N)}+\eta/N\right).
 \tag{4}
$$
Here $X\le e^{2c}X_c$ was used at the end. The constants outside the data term do not depend on $N$ or $\delta$.

## 2. Propagation in the boundary $L^2$ norm

Let
$$
 B(\kappa)=\frac{\kappa-c}{\kappa-(2b-c)},\qquad H_j=G_j B^{-m},
 \qquad m=\lfloor\theta D\rfloor
$$
for a sufficiently small fixed $\theta>0$. The modulus of $B$ is one on $\Re\kappa=b$ and bounded below by a positive constant on $|\kappa-c|=\rho$. Thus (1) gives $|H_j|\le C\delta^{\gamma/2}$ on the circle. Outside the disk the Cauchy formula in the right half-plane expresses $H_j$ as the Cauchy integral of the boundary values on the line $b+i\mathbb R$ plus a circle term. For fixed $m$, the closing semicircle disappears since $B\to1$ and $G_j=O(1/|\kappa|)$ by (2) and integration by parts.

On the vertical line through $c$ the line term has $L^2$ norm at most $C X$ by (3). Indeed the Cauchy integral between vertical lines is an $L^2$ contraction, given in the Fourier variable by a one-sided multiplier of modulus $e^{-(c-b)|\xi|}$. For $|\tau|\ge2\rho$ the circle term at $c+i\tau$ is bounded by $C\delta^{\gamma/2}/|\tau|$. On the interval $\rho<|\tau|<2\rho$ one may use the identical representation with the circle of radius $\rho/2$ instead, choosing $\theta$ small enough for both circles. On $|\tau|\le\rho$ use (1) directly for $G_j$.

Since $|B(c+i\tau)|^2=\tau^2/(\tau^2+4(c-b)^2)$, multiplying back gives
$$
 \|G_j(c+i\cdot)\|_{L^2(-N,N)}
 \le C e^{-\gamma_1 D/(1+N^2)} X+C\delta^{\gamma/2}
 \tag{5}
$$
for some $\gamma_1>0$ and large $D$. The crucial point is the factor $X$ and the absence of a power of $N$ on the right. In (4) take $N=\epsilon\sqrt D$ for fixed $\epsilon>0$ small enough to absorb the first term in (5). This proves the general assertion.

## 3. Exact order above the unperturbed reference, upper estimate

Suppose $Q_A=W_A=0$. For large $|\kappa|$ in all directions, $p_{j,A}$ is a holomorphic function of $1/\kappa$ near zero, by the implicit function theorem for
$$
 \cos p-\kappa^{-1}p\sin p=0
$$
at $p=a_j$. In particular both functions $G_j$ are holomorphic throughout a fixed exterior domain $|\kappa|>K_1$ and satisfy $|G_j|\le C e^{C|\kappa|}$ there, uniformly in model $B$. Indeed $p$ stays bounded and propagation of $(y,y'/(1+|\kappa|))$ from 1 to 0 gives this bound by Grönwall. Increase the fixed $c$ if needed so $c>K_1+2$.

From (1) and the three-circles inequality along a fixed finite chain around $|\kappa|=c$ we have $|G_j|\le C e^{-\gamma_2 D}$ on that entire circle. On $c\le|\kappa|\le 2N$ use the maximum principle in the annulus with outer radius $4N$. At every such point the harmonic weight of the inner circle is at least $\log 2/\log(4N/c)$. Consequently
$$
 \log |G_j|\le C(1+N)-\frac{\gamma_2 D\log 2}{\log(4N/c)} .
$$
For $N=\epsilon D/\log D$ with sufficiently small fixed $\epsilon$ the bound is at most $-N$. The segment $c+i[-N,N]$ is in this annulus for large $D$. Equation (4) proves $X=O_\eta(L)$.

## 4. Exact order above the unperturbed reference, lower estimate

We construct single perturbations whose nonlinear reflection relative to the free substrate has many vanishing Taylor coefficients. This works with $W_B=0$. Put $v=s'/s$ so $Q=v'+v^2$. For the moment take real smooth $v$ compactly supported in $(0,1)$. With $\kappa>0$ put $z=-(y'-vy)/\kappa$, $a=(y+z)/2$, $b=(y-z)/2$. Direct differentiation gives
$$
 a'=-\kappa a+v b,\qquad b'=\kappa b+v a,\qquad
 a(1)=e^{-\kappa},\quad b(1)=0.
$$
Backward iteration of $e^{\kappa x}a,e^{-\kappa x}b$ gives
$$
 b(0)=-\mathcal L\Lambda(v)(\kappa),\qquad
 \Lambda(v)=\sum_{m\ {\rm odd},\,m\ge1} T_m(v).
$$
Here $T_m(v)$ is the density obtained by pushing $\prod_{i=1}^m v(t_i)\,dt_i$ on $t_1<\dots<t_m$ to $u=t_1-t_2+t_3-\cdots+t_m$. In particular $T_1(v)=v$, and $t_1\le u\le t_m$. The identities follow by integrating ordered products, with absolute convergence at every fixed $\kappa$ by the simplex bound. Also
$$
 \int \Lambda(v)=\sum_{m\ {\rm odd}}\frac{(\int v)^m}{m!}=\sinh\left(\int v\right). \tag{6}
$$

We record the small local inverse needed here. For any fixed closed interval $I$ inside $(0,1)$ the map $\Lambda$ on the real $H^2(\mathbb R)$ subspace supported in $I$ is analytic in a neighborhood of zero with derivative the identity. To check this, polarize $T_m$ by allowing separate input functions. The absolute pushforward density is bounded by the ordinary convolution of absolute inputs reflected in the even slots, since the ordered region is part of the full product. By Young's inequality its $L^2$ norm is bounded by the product of one $L^2$ norm and the other $L^1$ norms, for any choice of slot. Each $L^1$ norm is bounded by the corresponding $L^2$ norm on an interval of length at most one. Simultaneous translation of all inputs translates the output by exactly the same distance since $m$ is odd. Differentiating this identity distributes each derivative over the slots. This is valid first on smooth inputs and then by Sobolev approximation, with supports in a slightly larger interval of length at most one. Thus the $H^j$ bound is at most $C m^2$ times the product of $H^j$ norms, for $j=1,2$. This proves analyticity and also
$$
 \|\Lambda(v)-v\|_{H^1}\le C\|v\|_{H^1}^3.
$$
The Banach inverse function theorem gives a local inverse preserving the support interval and satisfying $\|v\|_{H^2}\le 2\|\Lambda(v)\|_{H^2}$ after shrinking the neighborhood.

This inverse preserves smoothness on inputs supported in a smaller fixed interval. Indeed use the inverse first there and then on a slightly larger interval. Uniqueness in the larger neighborhood identifies the inverse of all sufficiently small translations of the input with the corresponding translations of $v$. The translation curve of a smooth input is smooth as an $H^2$-valued curve. Applying the analytic inverse shows the same for $v$, so every distributional derivative belongs to $H^2$.

Fix a nonzero real smooth bump $\phi$ supported in $(0,1)$ and choose a fixed interval $[d,d+\ell]\subset(0,1)$. Let $m=n+1$ and put
$$
 u_n(x)=\lambda m^{-3/2}\sum_{j=0}^{m-1} c_j\phi(m(x-d)/\ell-j).
$$
Choose a real unit vector of coefficients making $\int x^r u_n(x)\,dx=0$ for $0\le r<n$, possible by linear algebra. Disjoint supports give $\|u_n\|_{H^2}\le C\lambda$ and $\|u_n\|_{H^1}\ge c\lambda/m$. Take $\lambda>0$ sufficiently small, fixed depending on $\eta$. By the local inverse let $\Lambda(v_n)=u_n$. These $v_n$ are real smooth with compact support in $(0,1)$. Equation (6) gives $\int v_n=0$. Hence
$$
 s_n(x)=\exp\left(\int_{-\infty}^x v_n(t)\,dt\right),\qquad W_n=0
$$
are admissible with $\|Q_n\|_{H^1}\le C\lambda\le\eta$, since $Q_n=v_n'+v_n^2$. Moreover by the small $H^1$ estimate, Poincaré and Sobolev embedding,
$$
 \|Q_n\|_2\ge\|v_n'\|_2-\|v_n\|_\infty\|v_n\|_2
 \ge c\|v_n\|_{H^1}\ge c'\lambda/m .
$$

The moments give $|\mathcal L u_n(\kappa)|\le C\lambda\,4^n/n!$ for $1\le\kappa\le2$ by Taylor expansion. The free root obeys $p\tan p=\kappa$, and at that same $p$ the new determinant is $\cos(p)(y'(0)+\kappa y(0))=2\kappa\cos(p)b(0)$. Its derivative in $p$ is uniformly bounded below near the free root by smallness of the model. Thus the fundamental data error is at most $C\lambda\,4^n/n!$. Taking $n=\lceil 2D/\log D\rceil$ for large $D$ makes the error at most $\delta$, and the lower bound on $\|Q_n\|_2$ proves $M_\eta^{\,0}\ge c_\eta L$.

## 5. Every interior reference has the same lower obstruction

Fix any admissible reference $A$ strictly inside the ball. Compact support leaves a nonempty interval $(a,1)$ below both its perturbations on which $s_A=1$ and $W_A=0$. Place the construction of §4 in a closed subinterval there, at a fixed scale small compared to the unused norm budget. Set $s_B=s_A s_n$, $W_B=W_A$. The supports are disjoint, so $Q_B=Q_A+Q_n$ and the norm gap remains at least $c_{A,\eta}/m$.

In the free gap immediately above the insertion, the new solution is a combination $A_n(\kappa)e^{-\kappa x}+B_n(\kappa)e^{\kappa x}$ for all $p$. By §4, $B_n=b(0)$ for the insertion alone and $|B_n|\le C\lambda 4^n/n!$. Propagation to the boundary through the common substrate gives
$$
 F_B(\kappa,p)=A_n(\kappa) F_A(\kappa,p)+B_n(\kappa)F_A^+(\kappa,p),
$$
where $F_A^+$ uses the growing terminal solution. It is uniformly bounded on the measured compact parameter set. Evaluate at the fundamental root of $A$ and use the uniform lower derivative bound there for the nearby root of $B$. This gives a model within $\delta$ of the data and at distance at least $c_{A,\eta}L$ from $A$. The argument works unchanged for finitely many additional branches on compact parameter sets where the reference roots are uniformly simple and the chosen branches persist, since the inserted reflection estimate is uniform on bounded $\kappa$ intervals with the constant 4 replaced by a fixed larger constant.

## Relation to previous work

The reference data, physical normalization, two-sheet continuation, Fourier reduction and the antipodal obstruction for the two-model problem are from [Xinglang Zhang and Zhiqing Cui, fixed proof](https://github.com/DelicateNorman/love-wave-two-profile-stability/blob/1dfaba4d5052cb1f1632daf720f9b3401dbedb8f/proof.md), §§1–5 and 7, under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Section 1 above restates their reduction in a form adapted to a boundary norm. Section 2 uses that norm to improve the general estimate. Sections 3–4 treat comparison with the unperturbed model separately. The Miura factorization and ordered-integral representation in §4 are classical in inverse scattering. See [Frayer, Hryniv, Mykytyuk and Perry](https://arxiv.org/pdf/0910.0636), especially §3. We prove the small support-preserving inverse needed for the moment construction directly. The [semiclassical comparison](https://doi.org/10.1088/1361-6420/ab8446) and [piecewise constant model](https://arxiv.org/abs/2302.08173) use different data or coefficient classes.
