# A finite upper coefficient via transfer of central angular slope

Use the normalization of [PC-91555](https://github.com/OpenRSI-Foundation/physics-commons/issues/15697). Let
$$
 k=5/2,\quad \alpha=7/4,\quad n=7/2,\quad
 a=\frac{48\sqrt2}{5\pi},\quad
 L=\frac{a\,{\rm B}(21/4,1/2){\rm B}(31/8,1/2)}{54\sqrt2},
 \qquad D_0=\frac{8\sqrt2 a}{3\alpha}.
$$
With $S_0=(41/50)^{3/2}/(2\mathrm B(9/2,3/2))$, I obtain the explicit bound
$$
 \boxed{\mathcal A\le L\sqrt{\frac{D_0}{S_0}}}
 \qquad(\text{approximately }0.06118681).
$$
I do not assert that the background is optimal. The [proposers' construction](https://github.com/DelicateNorman/plummer-aperture-deficit/blob/f89c57ff9d7442dea938bf8424e23a7caa1ad141/proof.md) supplies the shell normalization, radial correction, and outer inversion strategy. Its large angular-width parameter is coupled to the binding cutoff and its isotropic remainder contributes to the leading cost. Here the width is fixed independently of the cutoff. A correction in energy removes the leading isotropic cost. A compensating change of angular slope at finite energies makes this compatible with positive isotropic inversion up to the centre.

## 1. Normalizations and an available central slope

Write $h=8\pi^2f$, $x=\psi(r)$, $r^2=x^{-2}-1$. The density in units of $4\pi$ times volume density is
$$
 F_h(x)=\sqrt2\int_0^x \sqrt{x-E}\,dE
 \int_0^1 h(E,2r^2(x-E)s)\frac{ds}{\sqrt{1-s}} .
$$
The target is $3x^5$. For isotropic $h=i(E)$ write
$$
 \mathcal B i=2\sqrt2\int_0^x\sqrt{x-E}\,i(E)dE,\qquad
 \mathcal I G(E)=\frac1{\pi\sqrt2}\int_0^E\frac{G''(x)}{\sqrt{E-x}}dx .
$$
Then $\mathcal B\mathcal I G=G$ for $G(0)=G'(0)=0$ under the integrability bounds below, by the beta integral. Put
$$
 i_p(E)=\frac{3 E^{p-3/2}}{2\sqrt2\,{\rm B}(p-1/2,3/2)}
 \quad (E>0),
$$
extended by zero to $E\le0$. Thus $\mathcal B i_p=3x^p$.

Put $Q=E-j$ and $m_2(x)=1/(1+2r^2)=x^2/(2-x^2)$. The tangential velocity change of variables gives the Osipkov–Merritt formula
$$
 F_{g(Q)}(x)=m_2(x)\mathcal B g(x).
$$
For $g(Q)=\mathbf1_{Q>u}$ the corresponding isotropic inverse is zero below $u$, and above $u$ is
$$
 T_u(E)=\frac12\left(
 \frac{(1-\lambda u)^{3/2}}{(1-\lambda E)^{5/2}}
 +\frac{(1+\lambda u)^{3/2}}{(1+\lambda E)^{5/2}}
 \right)-1,\qquad\lambda=1/\sqrt2 .
$$
Indeed $m_2(x)=((1-\lambda x)^{-1}+(1+\lambda x)^{-1})/2-1$. Expand about $u$ and use $\mathcal B[(E-u)_+^j]=2\sqrt2\,{\rm B}(j+1,3/2)(x-u)_+^{j+3/2}$, interpreting power zero as a step. Inversion of the product with the step density multiplies each coefficient by $\mathrm B(1,3/2)/{\rm B}(j+1,3/2)=(5/2)_j/j!$, giving the formula. Both geometric expansions and the resulting binomial expansions converge uniformly for $u\le x,E\le1$. This argument can equally be read as direct forward verification of the inverse.

Fix $u_0=9/50$. At every $u_0\le u\le E\le1$,
$$
 T_u(E)\le T_{u_0}(E)<8(999/1000) E^{7/2}.
$$
The first inequality follows by differentiating in $u$ and using $E\ge u$. The second is a finite rational check in `check.py`. For $i=1800,\ldots,9999$ take $E\in[i,i+1]/10^4$ and enclose $\lambda$ between $70710678118/10^{11}$ and $70710678119/10^{11}$. Bound the two numerators above and denominators below using these intervals, and use the left endpoint for $E^{7/2}$. Each square root of a rational is enclosed by integer square root on a grid of spacing $2^{-40}$.

Let $\rho$ be a smooth probability density compactly supported in $(u_0,u_0+\zeta)$ with small $\zeta>0$. Put $c_5=i_5(1)$ and
$$
 g(Q)=\frac{c_5}{8}\int_{u<Q}\rho(u)du,\qquad
 i_0(E)=i_5(E)-\frac{c_5}{8}\int_{u<E}\rho(u)T_u(E)du .
$$
The step formula proves that $g(Q)+i_0(E)$ gives precisely $3x^5$. This is a smooth background for positive binding energy, $i_0\ge i_5/1000$, and $i_0=i_5$ below $u_0$. The steps themselves are used only to compute the integral.

The angular slope magnitude at $j=0$ is $\ell(E)=g'(E)$. Hence
$$
 \frac{8\sqrt2}3\int_0^1 (1-E)^{3/2}\ell(E)dE
 \longrightarrow S_0:=\frac{(41/50)^{3/2}}{2{\rm B}(9/2,3/2)}
$$
as $\zeta\downarrow0$.

## 2. Moving slope into the halo

Choose a smooth nonnegative nonincreasing probability density $P$ on $[0,\infty)$ constant near zero and supported on $[0,1]$. Define
$$
 \mu=\int vP(v)\,dv,\qquad D=\frac1\alpha\int_0^\infty\frac{-P'(v)}v\,dv .
$$
Fix $C$ so that
$$
 \frac{aD}{C^2}<\int_0^1(1-E)^{3/2}\ell(E)dE .
$$
Choose nonnegative smooth $l$ of compact support in $(u_0,1)$ with $\ell$ strictly positive and $l<\ell$ on that support and
$$
 \int_0^1 (1-E)^{3/2}l(E)dE=\frac{aD}{C^2}.
$$
Such a function follows by compact truncation and scaling of $\ell$. Let $\chi(u)$ be the average of $(1-(u/s)^n)_+^3$ over $s$ with any smooth probability density compactly supported in $(1,2)$. It is smooth for $u>0$ by convolution in logarithmic coordinates. Define
$$
 W(v)=\int_0^2 u^{\alpha-1}\chi(u)P(v/u^\alpha)du .
$$
This is compactly supported, $-D\le W'\le0$, and it is smooth up to zero. Indeed
$$
 W'(v)=\frac1\alpha\int_0^\infty \chi((v/y)^{1/\alpha})P'(y)\frac{dy}{y}.
$$
Since the support of $P'$ stays away from zero and $n/\alpha=2$, this is a polynomial in $v^2$ near zero.

Set $b=80/63$, $m=\alpha+1=11/4$ and
$$
 \beta=\frac{C(k+\alpha)\mu\,{\rm B}(k+\alpha,1/2)}{2{\rm B}(k+m+1,1/2)},
 \qquad A(E)=1-b E^2+\beta E^m .
$$
For a small parameter $\epsilon>0$ put $\delta=C\epsilon^\alpha$. At positive energy add the following two terms to the background.
$$
\begin{aligned}
 h_w(E,j)&=\frac aC E^{\alpha-1} A(E)\chi(E/\epsilon)\,P(j/(CE^\alpha)),\\
 h_c(E,j)&=-\frac{\delta}{D}(1-E)l(E)\, W(j/(\delta(1-E))).
\end{aligned}
$$
Use zero for $h_c$ outside the support of $l$. The first term is nonnegative and angularly nonincreasing for small $\epsilon$. The second has angular derivative between zero and $l(E)$, supported at $j=O(\delta)$ on a fixed compact energy set. Consequently $g(Q)+h_c$ is angularly nonincreasing for small $\epsilon$, by the strict margin on the support of $l$. It is nonnegative too, since it tends to zero as $j\to\infty$.

The final isotropic term is
$$
 i=i_0-\mathcal I F,\qquad F=F_{h_w}+F_{h_c}.
$$
All limits as $\epsilon\to0$ keep the preceding choices fixed.

## 3. Inversion at low energy

Take $x_0>0$ below both $u_0$ and $1/4$. Here $F_{h_c}=0$ and $i_0=i_5$. Put $G=3x^5-F_{h_w}$, $t=x/\epsilon$, $d=C x^m/(2(1-x^2))$, and $\mathcal D=x\partial_x$. The substitution $E=xz,\ j=C E^\alpha v$ gives
$$
 F_{h_w}=\frac{a x^5}{\sqrt2(1-x^2)}
 \int P(v)dv\int_{z\ge0,\ z+d v z^\alpha<1}
 \frac{z^k A(xz)\chi(tz)}{\sqrt{1-z-d v z^\alpha}}dz .
$$
At $d=0$ with $\chi=1$ the two terms $1-bE^2$ alone reproduce $3x^5$ since $(a/\sqrt2){\rm B}(k+1,1/2)=3$ and $\mathrm B(k+3,1/2)/{\rm B}(k+1,1/2)=63/80$.

Uniformly on $0<t\le T_0$ for fixed $T_0$,
$$
 G=\frac a{\sqrt2}x^5\left[
 \int_0^1\frac{z^k(1-\chi(tz))}{\sqrt{1-z}}dz
 + O\left((x^2+d)\min(t^n,1)+x^2d+d^2\right)\right].
$$
The error has the same bound through two applications of $\mathcal D$ to the bracket. Change variables to $u=z+d v z^\alpha$, writing $z=u J(dvu^{\alpha-1})$ with $J(s)+sJ(s)^\alpha=1$. The factor $z^k dz/du$ is
$$
 u^k(1-(k+\alpha)d v u^{\alpha-1}+O(d^2)).
$$
The first angular loss is $(k+\alpha)\mu {\rm B}(k+\alpha,1/2)d$. The term $\beta x^m {\rm B}(k+m+1,1/2)$ offsets it up to $O(x^2d)$. The radial factor costs $O(x^2)$ times the cutoff loss and $O(x^2d)$ in its angular correction. These estimates persist on applying $\mathcal D$ because $\mathcal D^j d=O(d)$ for $j=1,2$, the function $J$ has bounded derivatives near zero, and the cutoff loss and its scaled derivatives of any fixed order are bounded by a constant times $\min(t^n,1)$ for the arguments in question. Taylor remainders are dominated by the integrable weight $u^k/\sqrt{1-u}$.

For $L_0(u)=1-(1-u^n)_+^3$,
$$
 20L_0+10uL_0'+u^2L_0''\ge c\min(u^n,1)
$$
for some $c>0$. For $v=u^n\le1$ the left side is $20(1-(1-v)^3)+3n(n+9)v(1-v)^2-6n^2v^2(1-v)$. The first term is at least $20v$ and the last has magnitude at most $3n^2 v/2<20v$ for $v>0$. The inequality persists under the scale average with a smaller constant. Restricting the integral to $1/2\le z\le1$ shows that the leading term contributes at least $c' x^3\min(t^n,1)$ to $G''$. Since $m+2>n$ and $2m>n$, the errors are uniformly smaller for small $\epsilon$ on $t\le T_0$.

For $T_0\epsilon\le x\le x_0$ with $T_0\ge4$, the support has $E\le x/2$ and $j\le C(2\epsilon)^\alpha$. Thus $V=2(x-E)-j/r^2\ge x/2$. In $F_{h_w}=\int h_w\,r^{-2}V^{-1/2}\,dE\,dj$, this kernel and its first two scaled derivatives are $O(x^{3/2})$. The total integral of $h_w$ in $E,j$ is $O(\epsilon^{k+1})$. Hence $|F_{h_w}''|\le K x^{-1/2}\epsilon^{7/2}$, smaller than $60x^3$ on choosing $T_0$ large. This proves $i=\mathcal I G\ge0$ at low energy. For fixed small $\epsilon$, $G^{(j)}=O(x^{5+n-j})$ for $0\le j\le2$ at zero.

## 4. Inversion away from escape

We claim that $\sup_{x_0\le E\le1}|\mathcal I F(E)|\to0$. On $x\le x_0$, §3 gives $F''=O(x^3)$ uniformly and $F''\to0$ at each fixed $x>0$. On compact subintervals of $(0,1)$ the weak component and its first two density derivatives tend uniformly to zero by the kernel estimate above. The compact-energy correction tends to zero in $C^2$ there. Indeed set $j=\delta v$ and use the energy variable $u=E+j/(2r^2)$. The factor $h_c/\delta$ is a fixed smooth function of $E,v$ compactly supported in both variables. In the integral with kernel $(x-u)^{-1/2}$ one may change to $x-u$ and differentiate its smooth amplitude. The prefactor is $O(\delta^2)$.

Fix $x_*<1$ above the support of $l$, leaving a positive gap. Write $\tau=2r^2/\delta$. On $x_*\le x\le1$ dividing $F$ by $\sqrt2\delta$ gives the integral against $ds/\sqrt{1-s}$ on $0<s<1$ of
$$
\begin{aligned}
 J(x,\tau s)={}&\frac a{C^2}\int_0^2 u^{\alpha-1}\chi(u)A(\epsilon u)\sqrt{x-\epsilon u}\,
 P\left(\frac{\tau s(x-\epsilon u)}{u^\alpha}\right)du\\
 &-\frac1D\int (1-E)l(E)\sqrt{x-E}\,
 W\left(\frac{\tau s(x-E)}{1-E}\right)dE .
\end{aligned}
$$
At $x=1$ and $\epsilon=0$ the terms cancel identically in the second argument by the prescribed integral of $l$.

Put $v=\tau s$. Derivatives through order two in $x$ and order one in $\epsilon$, with up to two further applications of $v\partial_v$, are bounded. This follows from the energy gaps and boundedness of $y^j P^{(j)}(y)$ and $y^jW^{(j)}(y)$. Thus the scaled-$v$ derivatives of $J$ are $O(1-x+\epsilon)$, while those with one or two $x$ derivatives are $O(1)$.

For $0<v\le1$ one also needs unscaled $v$ derivatives. Subtract $P(0)$ in the first integral and substitute $u=v^{1/\alpha}z$ in the difference. Since $P$ is constant near zero only bounded $z$ contribute, and small $z$ give a constant angular difference. This expresses that integral as its value at zero plus $v$ times a function of $x,\epsilon,v^{1/\alpha}$ with bounded derivatives through order two in $x,v^{1/\alpha}$ and one more in $\epsilon$. Indeed the noninteger powers of $v^{1/\alpha}$ near zero come from $(\epsilon v^{1/\alpha}z)^m$ and $(v^{1/\alpha}z)^n$. Differentiating the former in $\epsilon$ still leaves the full power $m$ of $v^{1/\alpha}$. The cutoff permits extending the $u$ integral by zero beyond 2 and taking $\epsilon$ small on the resulting bounded $z$ range. Consequently $J_v=O(1-x+\epsilon)$, $J_{xv}=O(1)$ and
$$
 J_{vv}=O((1-x+\epsilon)(1+v^{-3/7})).
$$
Here cancellation at $x=1,\epsilon=0$ and the mean value theorem in these parameters give the small factor.

Since $|\tau'|+|\tau''|\le K/\delta$ and $1-x$ is comparable to $\delta\tau$ on this region, the chain rule and $s$ integration yield
$$
 |F''(x)|\le K\left[
 \frac1{1+\tau}+\frac{\epsilon}{\delta}
 \frac{1+\tau^{-3/7}}{(1+\tau)^2}
 \right].
$$
For $\tau\ge1$ use the scaled bounds, and for $0<\tau\le1$ use $s^2(\tau s)^{-3/7}$ for the singular term. The Abel convolution over this region is $O(\sqrt\delta+\epsilon/\sqrt\delta)$ uniformly up to $E=1$. Indeed with $u=(E-x)/\delta$, one has $\tau\ge4u$ and both resulting majorants times $u^{-1/2}$ are integrable on $(0,\infty)$. The bound tends to zero because $\alpha<2$. The earlier estimates handle the rest by splitting at $x_0/2$ and using the fixed gap there for $E\ge x_0$. This proves the claim.

Thus $i$ is positive for $E\ge x_0$ by the reserve $i_5/1000$. For fixed small $\epsilon$ the Abel bound with exponent $3/7<1/2$ gives continuity at 1. Interior smoothness follows locally by differentiating the smooth amplitude of the Abel integral near its upper endpoint and treating the rest away from that endpoint. The density $F$ is smooth in the interior by the same change to $u=E+j/(2r^2)$ on compact positive energy ranges, and by direct kernel estimates on sufficiently small energies for any fixed interior $x$. The final $h=g(Q)+h_c+h_w+i(E)$ is continuous at escape, smooth for $0<E<1$ including $j=0$, and nonnegative and angularly nonincreasing. Set $h=0$ at nonpositive energies. Isotropic inversion gives precisely $F_h=3x^5$, including at the centre by continuity.

## 5. Cost

For a fixed resulting model, at large radii only $h_w$ and the low-energy isotropic inverse of $G$ occur. The latter contributes
$$
 T_i=2r^2\int_0^x G(u)du=O(x^{4+n})=o(x^{27/4}),
$$
by direct velocity integration. For $T_w$ insert $j=C x^\alpha z^\alpha v$ in the transformed density integral of §3. Thus
$$
 T_w\sim\frac{a C\mu}{\sqrt2}{\rm B}(k+\alpha+1,1/2)x^{27/4}.
$$
The substitution $y=R/r$ in the aperture integral gives the coefficient $2L C\mu$, using $\frac12\int_0^1 y^{23/4}\arccos(y)dy={\rm B}(31/8,1/2)/27$.

Take $P$ to be a smooth mixture of uniform densities on $[0,s]$ with $s$ supported in $(1-\zeta,1)$. Then $D\to1/\alpha$ and $\mu\to1/2$ as $\zeta\downarrow0$. Taking the limits in §1 and choosing $C$ arbitrarily close to the strict threshold in §2 gives the stated bound. All models are fixed before taking their aperture limits.
