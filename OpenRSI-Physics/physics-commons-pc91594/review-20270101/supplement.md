# A smaller exceptional set for the stellar belt

Supplement to [PC-91594, #16019](https://github.com/OpenRSI-Foundation/physics-commons/issues/16019). References to the original proof mean [this fixed revision](https://github.com/gawakkyu0603-bit/physics/blob/fa96393a0711037f4acde962b092f310f885b2b9/OpenRSI-Physics/physics-commons-pc91594/proof.md).

**Result.** In the [fixed-phase problem of Zhang and Cui](https://github.com/DelicateNorman/constant-flux-false-orbit/blob/6eb88a9b6b1d4d89f0e4d6385232bdaa543c460a/proof.md) there is one measurable exceptional set $S$ in the belt $\mathcal B=\{|z|<s\}$ such that
$$
 \boxed{|S|/|\mathcal B|<0.114484,\qquad A_*<0.019436 .}
$$
Outside $S$ on the visible part, every maximizing map agrees almost everywhere with a common binary map. The original antipodal sign rule is unchanged. The proof still allows positive exceptional area.

The area estimate uses [曹皓玮 (gitchw), #15995, §2](https://github.com/gitchw/physics-commons-contributions/blob/d08661c10cdf29fbd98394c285eafb868174854a/pc91594/proof.md) through the direct-sum grid argument of the original §§1–2. We retain the original penalty inequality, which already allowed a test constant on each latitude bin. We refine its evaluation by using a denser choice of tests and convexity of the shortfall in the signed magnitude on each fixed-sign interval. We first detail two analytic steps needed for certification.

## 1. Exact duality with all phases constrained

Use $c=1/\sqrt3$, $s=\sqrt{2/3}$ and the observer vectors $d,e,f$ of the problem. Write $\mu_+=(n\cdot d(t))_+$ and let $Gg$ be the triplet $(F-1,X,Y)$ for intensity $1+g$. Equivalently it is the integral of $g\mu_+(1,n\cdot e,n\cdot f)/\pi$ in surface measure. It is continuous in phase by dominated convergence. Write $\psi(t)=(0,-\sin t,c\cos t)$. For a triple $P=(p,q,w)$ of arbitrary real trigonometric polynomials put
$$
 H_P=\pi^{-2}\int_0^{2\pi}\mu_+(p+q\,n\cdot e+w\,n\cdot f)\,dt,\qquad
 \nu(P)=\pi^{-1}\int_0^{2\pi}P\cdot\psi\,dt .
$$
Thus $\nu(P)=-q_1+cw_1$ using the sine coefficient of $q$ and cosine coefficient of $w$. Fubini gives $\langle g,H_P\rangle=\pi^{-1}\int P\cdot Gg\,dt$.

Choose $P_0=(0,-\sin t,0)$, so $\nu(P_0)=1$. In the real $L^1$ of the sphere let $M$ be the norm closure of $\{H_P:\nu(P)=0\}$. By linearity and density,
$$
 \inf_{\nu(P)=1}\|H_P\|_1
 =\|H_{P_0}+M\|_{L^1/M}
 =\sup_{\|g\|_\infty\le1,\ g\perp M}\langle g,H_{P_0}\rangle .
$$
For the last equality, a norming functional on the span of the coset extends by Hahn–Banach to the quotient. Pull back to $L^1$ and use $(L^1)^*=L^\infty$. If the coset vanishes, $g=0$ suffices.

For each such $g$, set $A=\langle g,H_{P_0}\rangle$. Applying annihilation to $P-\nu(P)P_0$ shows $\int P\cdot(Gg-A\psi)\,dt=0$ for **every** triple $P$. Test each component separately and use uniform density of real trigonometric polynomials in the continuous periodic functions. The squared integral norm of each continuous component is zero, hence the waveform holds at every phase. Changing $g$ to $-g$ permits $A\ge0$. Conversely every feasible $g$ annihilates $M$ and pairs with $H_{P_0}$ to its amplitude. This proves equality with $A_*$, without assuming closedness of the polynomial image or existence of a minimizing kernel.

Only now restrict the dual tests. Reflection of longitude replaces $P(t)$ by $(p(-t),-q(-t),w(-t))$, while longitude shift by $\pi$ and negation replaces it by $-P(t+\pi)$. They preserve $\nu$ and act by $L^1$ isometries. Averaging the commuting involutions retains only odd cosine modes for $p,w$ and odd sine modes for $q$. The primal feasible set has never been restricted by these symmetries.

## 2. A derivative bound including the endpoints

At latitude $-z$ let $r=\sqrt{1-z^2}$, $\mu=sr\cos t-cz$, $\theta=\arccos(cz/(sr))$. For $|z|<s$ the positive arc is $(-\theta,\theta)$. Use the original §4 notation
$$
 P_m=\frac1\pi\int_{-\theta}^\theta\mu\cos(mt)\,dt,\qquad
 K_m=\frac1{2\pi s}\int_{-\theta}^\theta\mu^2\cos(mt)\,dt,\qquad
 R_m=(x_m+cw_m)K_m+(p_m+w_m z/s)P_m .
$$
Here $x_m=cw_m-mq_m$. The coefficient identity follows by integration by parts in the $q_m$ term as in the original §4. Since $r\ge c$, $|\mu_z|\le s^2/c+c=1/c<2$ and $|\mu_{zz}|\le s/c^3<5$. Also
$$
 \theta'=-\frac{c}{r^2\sqrt{s^2-z^2}},\qquad
 \int_{-s}^s|\theta'|\,dz=\pi .
$$
The first derivative of $P_m$ has only the integral of $\mu_z\cos(mt)/\pi$. Differentiating again adds $2\theta'\mu_z(z,\theta)\cos(m\theta)/\pi$ to the integral of $\mu_{zz}\cos(mt)/\pi$. For $K_m$ both boundary terms vanish because $\mu(z,\pm\theta)=0$, giving the second derivative
$$
 K_m''=\frac1{\pi s}\int_{-\theta}^\theta
       (\mu_z^2+\mu\mu_{zz})\cos(mt)\,dt .
$$
Thus $\|P_m'\|_1\le8s<7$, $\|P_m''\|_1\le20s+4<21$, $\|K_m''\|_1\le36$ since $0\le\mu\le1$ on the arc. The integral formulas for the functions and first derivatives have one-sided limits by dominated convergence. Integrating the second derivatives on interior intervals and passing to the endpoints gives absolute continuity of the extended first derivatives.

For the original two-mode amplitude trial the bounds $|x_m|\le1, |p_m|\le.51, |w_m|\le.5$ hold directly. For the separate penalty test $m=1$, they hold on the original rectangle $.34\le a\le.41$, $.28\le b\le.54$, since $x_1=1$, $p_1=-a/s$ and $w_1=(c-b)/s^2$. Consequently
$$
 \|R_m''\|_1\le(1+c/2)36+1.01\cdot21+7/s<80 .
$$
There is no use of the rectangle in bounding the amplitude. Once the amplitude test passes, the original moment tests $|1/4-2a/3|\le A_*$ and $|4b/15-ca/2|\le A_*$ imply the rectangle.

For a bin $[l,h]$ of length $\Delta$, integrating the absolute Dirichlet Green kernel in the evaluation variable gives $(u-l)(h-u)/2\le\Delta^2/8$ at the source $u$. This bounds the integrated error of linear interpolation by $(\Delta^2/8)\int_l^h|R_m''|$. Midpoint quadrature has the same bound because the linear Taylor term integrates to zero and the integral remainder has weights $(u-l)^2/2$ and $(h-u)^2/2$ on the left and right halves. These bounds sum over bins even for different constant multipliers of magnitude at most one.

## 3. Refined certificate for the penalty

The inputs from the original §§1–3 are the common set $S$, the antipodal limit and inequality (5). In its notation put
$$
 D_0=r(a+bz),\quad R=W-aU-bV,\quad
 C=\frac4\pi\int_s^1 r|bz-a|\,dz,\quad
 h(D,\alpha)=\frac4\pi\int_0^{\pi/2}
  (\eta-|D|\cos t-\alpha D\cos^2 t)_+\,dt .
$$
Here $R$ is the first longitude coefficient at latitude $-z$, with
$$
 W=\frac{2(1-(z/s)^2)^{3/2}}{3\pi s r},\qquad
 U=\frac r\pi(\theta-\sin\theta\cos\theta),\qquad V=cW+zU .
$$
In the longitude $\ell$ of the antipodal point the limiting kernel is $-D_0\cos\ell/\pi$. This sign yields, for any measurable $|\alpha|\le1$,
$$
 A_*\ge\eta |S|/\pi+C+\int_{-s}^s(\alpha R-h(D_0,\alpha))\,dz .       \tag{1}
$$

Use $\eta=.0205$, $N=4096$ equal latitude bins and $M=16384$ equal angular bins per quadrant. In each parameter box choose one cap split and one constant $\alpha$ per latitude bin. The choices need only be feasible. In particular the search in [check_supplement.py](check_supplement.py) need not find a global optimum.

**Convexity in two successive steps.** If $a+bz$ has fixed sign $\sigma$ throughout a product of a parameter box and a latitude bin, choose $\alpha=-\sigma k/200$ with $-200\le k\le200$. Put $y=\cos t$ and $\phi_k(y)=y(1-ky/200)\ge0$. Let $r_0$ be a lower bound on $r$ in the bin, obtained by rounding down at the endpoint of largest $|z|$. Then
$$
 h(D_0,\alpha)\le
 \frac4\pi\int_0^{\pi/2}
       \big(\eta-r_0\sigma(a+bz)\phi_k(\cos t)\big)_+\,dt .
$$
At fixed $(a,b)$ the right side is convex in $z$, so its integral over the bin is bounded above by the trapezoid of its two endpoint values. Each endpoint value in turn is convex in $(a,b)$, since it is an integral of positive parts of affine functions. On bins of uncertain sign use $h\le2\eta$ for either test sign. Hence after replacing the cap by its fixed signed test and the $R$ integral by its midpoint test, the resulting lower expression, before numerical rounding, is concave on the box. Its minimum is bounded below by the least corner value. The program encloses these four values separately. No convexity of a rounded formula or joint convexity in $(a,b,z)$ is used.

**Enclosures.** The integer scales are $Q=10^8$ for coefficients and $T=10^6$ for parameters. The function named `lower` checks that a rounded integer divided by $Q$ is a lower bound with error less than $2/Q$. For a bin $[l,h]$, the stored integers $z_l,z_h$ satisfy
$$
 z_l\le Ql\le z_l+2,\qquad z_h-2\le Qh\le z_h .
$$
Thus for positive sign use $z_l,z_h-2$ as lower bounds on the two scaled endpoints. For negative sign use $-z_l-2,-z_h$ for the negated endpoints. Because $b>0$, at each corner this gives a lower bound $p/Q$ on $r_0\sigma(a+bz)$ by multiplication and flooring, with zero also valid. On each angular bin the minimum of $\phi_k$ occurs at an endpoint by concavity for $k\ge0$ and monotonicity for $k<0$. For rounded lower values $v_i/Q$ the upper shortfall in units of $1/Q$ is
$$
 \left\lceil\frac2{MQ}\sum_{i=1}^{M}
       \max(0,Q^2\eta-p v_i)\right\rceil .
$$
The sorted prefix sum evaluates exactly this integer. The two endpoint bounds are averaged. All choices are held fixed across the four corners, including the cap test of the original §5. As there, $20/Q$ covers the errors in the affine terms and $10(2s/N)^2$ covers midpoint error by §2 above.

For the amplitude we retain the original §4 trial and exact quadrant integration, now with $4N=16384$ latitude bins. The norm of the interpolant is bounded by the trapezoid on nodal norms by convexity. The added interpolation allowance is $(4/\pi)(2s/(4N))^2(80+3\cdot80)/8$.

**Outcome.** The [112-bit Arb run](check_supplement_output.txt) gives $A_*<.019436$. The 82 terminal boxes cover the whole rectangle by closed bisections and all certify $C+\int(\alpha R-h)>.011771$. Since $|\mathcal B|=4\pi s$, (1) gives
$$
 \frac{|S|}{|\mathcal B|}<
 \frac{.019436-.011771}{4s\cdot.0205}<.114484 .
$$
The numerical certificate controls this upper bound. It makes no assertion that the exceptional fraction is positive or that the test choice is optimal.
