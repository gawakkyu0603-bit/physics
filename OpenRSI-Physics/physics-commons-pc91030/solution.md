# A negative constant in the large-d gap between static capacity growth and sound

Yohtaro Soga (Independent researcher), with OpenAI Codex  
Asymptotic refinement for [PC-91030, proposal #9180](https://github.com/OpenRSI-Foundation/physics-commons/issues/9180)

## Result and attribution

Use the normalization of the problem, including both real squares, and let $L=\log 2$. We obtain

$$
\frac{R_0}{\Delta R}
 =1+\frac{2L-1}{d}+\frac{2C}{d^{3/2}}+o(d^{-3/2}),
\qquad
R_0-\Delta R=(L-\tfrac12)\sqrt d+C+o(1).
\tag{1}
$$

The same negative constant occurs in both formulas. Set $u^2=2\nu(\nu+1)$ with $\nu\ge0$ and write

$$
g(\nu)=\sqrt{\pi}\,\frac{\Gamma(1+\nu/2)}{\Gamma((1+\nu)/2)}.
$$

Then

$$
C=\frac{8}{\pi\sqrt2}\int_0^\infty
  \frac{g(\nu)^2-1-Lu^2}{u^4}\,du,
\qquad -1.1005392007511<C<-1.1005392007507 .
\tag{2}
$$

We prove strict negativity analytically, pointwise in the subtracted integral. The decimal interval alone uses computer assistance. Thus the leading square-root term eventually overestimates the absolute gap by a quantity tending to about 1.10054.

X. Zhang and Z. Cui obtained the leading two terms of the ratio and a uniform subtraction with an integrable remainder in the [note accompanying the proposal](https://github.com/DelicateNorman/sound-crossing/blob/bea5a61683066f17cdbf6ba3a139317cc8c73bfb/proof.md), denoted ZC below. Y. Sultan Abylkairov's [submission #10105](https://github.com/OpenRSI-Foundation/physics-commons/issues/10105) claims the full integer threshold and supplies the [exact map and flux equation, §1](https://github.com/sultan11th/physics-commons-research/blob/68cef027bbd1e8da42b0e0796687b2e9bf4f659e/pc-91030/proof.md). Its [public development record, line 671](https://github.com/sultan11th/physics-commons-research/blob/68cef027bbd1e8da42b0e0796687b2e9bf4f659e/pc-91030/trace/session.md#L671) also states the zero-$\epsilon$ gamma formula. We credit these inputs. We justify the limit from the actual exterior boundary condition and use it to determine the next integrated coefficient, its sign and enclosure. This refinement gives no effective cutoff or separate verification of the integer crossing. The gravitational prescription from [J. Virrueta](https://arxiv.org/abs/2612.31489) is taken as given.

## 1. Isolating a finite remainder

Throughout $\epsilon=1/d$, $\lambda=1-2\epsilon$, $X=1+1/\lambda$, $b=u^2$, $w=x^\lambda/(x^\lambda+b)$, and $\mathcal L Z=Z(X)-XZ'(X)/(1-\epsilon)$. Put

$$
D_\epsilon=(1+b)^2w(X)^4\left[(\mathcal L U)^2+\pi^2(\mathcal L G)^2\right],
\qquad
\frac{R_0}{\Delta R}=
\frac{\epsilon^{3/2}\lambda}{\pi\sqrt2(1-\epsilon)^2}
\int_0^\infty D_\epsilon\,du.
$$

The raw integral concentrates at $u\sim\sqrt{\epsilon}$. Its pointwise limit is nonintegrable at zero. We use the following precise inputs from ZC, §§3–10. For $h=\epsilon/2+b/4$ set

$$
A_\epsilon=h^{-2}(1+2\epsilon+bL-2\epsilon^2/h).
$$

* The exterior bounded solution with the specified horizon logarithm exists. At fixed $b>0$ its regular constant at the horizon stays bounded as $\epsilon\downarrow0$ (ZC §§3–4).
* $D_\epsilon-A_\epsilon=O(1+|\log(\epsilon+b)|)$ for small $\epsilon+b$, uniformly in their ratio (ZC (14)). Away from $u=0$ on bounded intervals $D_\epsilon$ is uniformly bounded, and at infinity it is uniformly $O(u^{-2})$ (ZC §§4–5). Hence a single integrable majorant for the difference exists, using $1+2|\log u|$ at small $u$.
* $\int_0^\infty A_\epsilon\,du=\pi\sqrt2\,\epsilon^{-3/2}[1+(2L-1)\epsilon]$ (ZC §10, or integrate after $u=\sqrt{2\epsilon}\tan\theta$).

It remains to identify the fixed-$u$ limit, especially the boundary condition at the singular endpoint. We show that for $u>0$

$$
\lim_{\epsilon\downarrow0}D_\epsilon(u)=16g(\nu)^2/u^4.
\tag{3}
$$

Dominated convergence applied to the **difference** then gives $\int (D_\epsilon-A_\epsilon)\,du\to 2\pi\sqrt2\,C$. Since $\lambda/(1-\epsilon)^2=1+O(\epsilon^2)$ and $\Delta R=v_E(d-1)^{3/2}=\tfrac12 d^{3/2}(1+O(d^{-1}))$, this proves (1).

## 2. The exterior condition survives the limit

Here are the details of the transformation used from #10105. Write $\mu=2\epsilon/\lambda$, $n=(1-\epsilon)/2$, $y=(x+\mu)/(X-x)$, $t=1-x$, and let

$$
p=t y^2,\qquad q=n x^{-1-\lambda} y^2,\qquad
f=(1+b)w^2\left[\left(1+\frac{b x^{-\lambda}}{y}\right)Z
 -\frac{4t^2}{x+\mu}Z'\right],\qquad
\phi=pf',\qquad \chi=\phi/y .
$$

For $Z=U,G$ use the corresponding subscript. The identities needed are
$$
\phi'=bq f,\qquad
\chi_{ss}+\lambda\chi_s+
\left(\frac{2\mu x}{(x+\mu)^2}-\frac{nbx^{-\lambda}}{1/x-1}\right)\chi=0,
\qquad s=\log x .
\tag{4}
$$

For clarity, the first identity can be checked by writing $f=A Z+B Z'$, $P=t w^2$, $F=(1-\epsilon)w/(2\lambda)-w^2/2$. Then $\phi=H Z+J Z'$ with $H=p(A'+BF'/P)$, $J=p(A+B'-BP'/P)$. Substitution of $xw'=\lambda w(1-w)$ and $X=2+\mu$ gives $H'+JF'/P=bqA$ and $H+J'-JP'/P=bqB$. Eliminating $f$ gives the second identity. At $X$, $f(X)=(1+b)w(X)^2\mathcal L Z$. Also $bn x^{-\lambda} y f=\chi_s+(y_s/y)\chi$. The $\chi$ equation is regular at $X$, so evaluation by a limit yields

$$
f(X)=\frac{\lambda X^{1+\lambda}}{(1-\epsilon)b}\chi(X).
\tag{5}
$$

Near the horizon $f_G(1)=1$, $\phi_G(1)=0$, $\phi_U(1)=1$. Indeed the derivative term in $f$ has a double zero in its coefficient, and $f_U+f_G\log|1-x|$ is analytic there. The same analyticity holds for $\chi_U+\chi_G\log|1-x|$, since the derivative of the logarithm is multiplied by $p$. In particular $\chi_G(1)=0$ and $\chi_U(1)=1$ by limits.

On $0<x<1$, $f_U(0)=0$ by continuity. To see this, the original flux $P U'$ has integrable derivative $F'U=O(x^{\lambda-1})$ near zero. Its limit must vanish since $U$ is bounded and $2\lambda\ge1$. Thus $P U'=O(x^\lambda)$ and both terms of $f_U$ vanish for fixed $\epsilon>0$. As $f_U$ tends to positive infinity at the horizon, an interior negative minimum would contradict $(pf_U')'=bqf_U$. An interior zero minimum would imply the zero solution. Hence $f_U>0$ and $\phi_U$ increases. A nonpositive flux at any interior point would force $f_U$ to decrease from zero up to that point. We conclude

$$
0<\phi_U(x)<1,\qquad 0<\chi_U(x)<(X-x)/(x+\mu).
\tag{6}
$$

Fix $b>0$. Along any sequence $\epsilon\downarrow0$ pass to a subsequence on which the bounded horizon constant of $U$ converges. The regular and logarithmic horizon bases of the original equation depend continuously on parameters up to $\epsilon=0$ on compact sets away from $x=0$ (ZC §4). Thus $\chi_U,\chi_G$ have limits on either side, with the same analytic continuation rule and horizon values, including evaluation at the moving $X\to2$ by (4). This also follows by using the analytic and log expansions in a fixed neighborhood of the horizon, followed by ordinary continuous dependence. No estimates uniform down to $x=0$ were assumed for those expansions.

With $z=2/x-1$, (4) at $\epsilon=0$ becomes

$$
(z^2-1)\chi_{zz}=\nu(\nu+1)\chi .
\tag{7}
$$

The exterior is $z>1$ and (6) gives $0\le\chi_U(z)\le z$ in the limit. This excludes the growing solution at infinity. In fact the decaying solution below is a positive multiple of $z^{-\nu}(1+O(z^{-2}))$ there. Reduction of order gives an independent solution growing as $z^{\nu+1}$ for every $\nu>0$. The horizon normalization consequently selects just one limit.

## 3. Continuing the decaying solution

Put $a=\nu/2$, $r=a+1/2$. A solution of (7) on $z>1$ with value one at $z=1$ is

$$
Q(z)=r\int_0^1 v^{r-1}(1-v)^a (z^2-v)^{-a}\,dv .
\tag{8}
$$

Indeed the horizon value follows by dominated convergence. Expanding at infinity, the coefficient of $z^{-\nu-2k}$ is $c_k=r(a)_k\,\mathrm B(r+k,a+1)/k!$. Thus for $k\ge1$,

$$
[(\nu+2k)(\nu+2k+1)-\nu(\nu+1)]c_k
=(\nu+2k-2)(\nu+2k-1)c_{k-1},
$$

which verifies (7). The preceding selection argument identifies $Q$ with the exterior limit of $\chi_U$.

Continue through the upper half $z$-plane to the interior. The logarithm of $1-x=(z-1)/(z+1)$ acquires $+i\pi$ on $0<z<1$. The continued function is therefore the limiting $\chi_U-i\pi\chi_G$ there, with $\chi_U$ denoting the real continuation in the problem. The point $z=0$ is ordinary. To compute its value approach instead via $z=i\eta$, $\eta\downarrow0$, using (8) in the first quadrant. The phase of $z^2-v$ tends to $\pi$ there, and $v^{-1/2}(1-v)^a$ dominates the integrand apart from $r$ on the imaginary axis. It follows that

$$
Q(0)=e^{-i\pi a}\,r\,\mathrm B(1/2,a+1)
=e^{-i\pi a}g(\nu).
$$

This evaluates both squares together. The factor in (5) tends to $4/b$, and the limiting answer is independent of the chosen subsequence. This proves (3). In particular the two limiting amplitudes are proportional to $\cos(\pi a)$ and $\sin(\pi a)$, so retaining only the real continuation would lose a momentum-dependent fraction.

## 4. Sign and numerical enclosure

For $\nu\ge0$, integration by parts in the beta integral gives

$$
g(\nu)=1+\frac12\int_0^1\frac{1-v^{\nu/2}}{(1-v)^{3/2}}\,dv .
$$

The function is increasing and concave. Its slope at zero is $L$, obtained from $\tfrac14\int_0^1(-\log v)(1-v)^{-3/2}dv=\log2$ by $v=1-s^2$ and integration by parts. Thus $1\le g\le1+L\nu$ and for every $\nu>0$

$$
g^2\le1+2L\nu+L^2\nu^2<1+2L\nu(\nu+1)=1+Lu^2 .
$$

For an explicit endpoint bound, $1-e^{-z}\ge z-z^2/2$ for $z\ge0$ gives $g\ge 1+L\nu-\nu^2$. Indeed $\int_0^1(\log v)^2(1-v)^{-3/2}dv<16$ by using $(1-v)^{-3/2}\le 2^{3/2}$ below $1/2$ and $-\log v\le2(1-v)$ above it. Since $g^2\ge 1+2(g-1)$ and $u^4\ge4\nu^2$, the residual

$$
W=16(g^2-1-Lu^2)/u^4
$$

satisfies $-32\le W<0$ and also $W\ge-16L/u^2$. These inequalities suffice for convergence and give a direct sign proof independent of any numerical computation.

The companion program checks (2) using Python 3.14 and python-flint 0.9.0 with 240-bit precision. Execute **python check.py**. It encloses $\int W$ on the 92 dyadic panels from $2^{-46}$ to $2^{46}$ with Arb complex ball quadrature, adding $[-32,0]2^{-46}$ and $[-16L,0]2^{-46}$ for the omitted ends. The analytic callback forwards the square-root branch check, requires the two gamma arguments to be in the right half-plane and uses the beta formula $g=r\,\mathrm B(1/2,a+1)$ to bound $|g|\le2|r|$ on boxes with $\Re\nu\ge0$. Otherwise it uses log-gammas in the right half-plane. See the [python-flint integration interface](https://python-flint.readthedocs.io/en/latest/acb.html#flint.acb.integral). The recorded output gives $2C=-2.2010784015019$ with error below $10^{-13}$.

OpenAI Codex assisted with derivation, comparison against the cited submissions, implementation and writing. The numerical enclosure depends on the arithmetic library and the supplied script. The analytic limit uses the specific uniform estimates from ZC stated in §1.
