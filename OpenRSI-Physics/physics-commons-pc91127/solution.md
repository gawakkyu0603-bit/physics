# Sharp resolution of the primordial oscillation from noisy Wilson coefficients

**Solution of [PC-91127, Issue 9794](https://github.com/OpenRSI-Foundation/physics-commons/issues/9794).** The limit exists. Let $\eta\in(0,1)$ be the unique solution of
$$
 T(\eta)=\eta\int_0^{\pi/2}
 \left(\frac{2}{1+\sqrt{1-\eta^2\sin^2\theta}}\right)^{1/2}\,d\theta
 =\log 2 .
 \tag{1}
$$
Let $Y>1$ be the unique solution of
$$
 (Y^2-1)^2(Y^2+4)=16\eta^2 .
 \tag{2}
$$
Then, for the exact observable and simultaneous moment tolerances of the question,
$$
 \boxed{\displaystyle\lim_{N\to\infty}D_N=\frac{2Y}{\sinh(\pi Y)}}
 \qquad\text{with value in }(0.08459146592637892455,\ 0.08459146592637892456).
 \tag{3}
$$
More generally, replacing $\log 2$ in (1) by any $\tau\in(0,\log(3+\sqrt8))$ gives the limit for pairwise tolerances $e^{-\tau N}$. The integrand including its prefactor increases strictly with $\eta$. The endpoint values of $T$ are $0$ and $2\log(1+\sqrt2)$, the latter by integration of $\sec(\theta/2)$. The left side of (2) increases from zero to infinity for $Y>1$.

The [proposal of Zhang and Cui, Sections 4–11](https://github.com/DelicateNorman/collider-moments/blob/78f9b09d98670250da00a6ae1eddb91ffccba473/proof.md) supplies the dual formulation, the local entire-function obstruction, the higher-precision regime and the bounds $0.07515<\liminf D_N\le\limsup D_N<0.09546$ at the requested precision. The remaining difficulty is to enforce the degree and the coefficient budget together. We construct a subharmonic function that controls the growth of every affordable polynomial and whose normal derivative on the data interval is attainable as a local frequency threshold. The matching approximation uses a weighted Cauchy–Riemann equation. We give the estimates below, including the endpoint and the degree control.

**Credit for the lower bound.** The [Physics Commons review of the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9794#issuecomment-8115694972) also gives the lower bound near $0.08459$ at the prescribed precision. It uses the same extremal subharmonic function and the same crossing equation, with $y_c$ in the review corresponding to $Y$ in (2). The [proposers](https://github.com/OpenRSI-Foundation/physics-commons/issues/9794#issuecomment-8115755588) distinguish that bound from their earlier $0.07515$. The matching upper bound here proves existence of the limit. Equation (3) gives a certified interval for it.

## 1. Normalization and duality

Write $y(x)=x^{-1/2}$ and $A(y)=y/\sinh(\pi y)$. The given function is the real part of
$$
 B(x)e^{-iNy(x)},\qquad
 B(x)=\frac{y(x)^2}{\pi^2} e^{-iy(x)\log4}(1+i\sinh\pi y(x))
             \Gamma(1/2+iy(x))^2\Gamma(-iy(x))^2 .
$$
The factor $B$ extends holomorphically to a neighborhood of each compact positive real interval, using the positive square root. Reflection and recurrence give $|\Gamma(1/2+iy)|^2=\pi/\cosh(\pi y)$ and $|\Gamma(-iy)|^2=\pi/(y\sinh(\pi y))$. Hence $|B(x)|=A(y(x))$. The envelope decreases strictly in $y>0$ because $\pi y\coth(\pi y)>1$. Extend $f_N$ continuously by zero at $x=0$.

Put $\delta=e^{-\tau N}$. For real polynomials $p(x)=\sum_{k=0}^N c_k x^k$, the proposers' identity is
$$
 D_N(\tau)=\inf_p\left(2\|f_N-p\|_{[0,1]}+\delta\sum_{k=1}^N |c_k|\right).
 \tag{4}
$$
For completeness take the compact convex hull of the curve of $(x,\ldots,x^N,f_N(x))$ on $[0,1]$. Subtract this hull from itself and add the box $[-\delta,\delta]^N\times\{0\}$. The upper height at zero in the first $N$ coordinates is the compactified supremum. Separating a higher point from this set gives a linear functional with positive last coefficient, since the origin belongs to the set. Normalizing the last coefficient to one and writing the others as $-c_k$ gives the oscillation of $f_N-\sum_{k\ge1} c_k x^k$ plus the penalty. Centering by $c_0$ and decreasing the height to its supremum proves (4), with the opposite inequality immediate by integration.

Carathéodory's theorem gives finite probabilities in the hull. Both may be pushed forward by $x\mapsto b+(1-b)x$ for $0<b<1$. Each moment difference becomes a convex combination of lower or equal order differences, including the zero-order difference zero. All tolerances hold simultaneously and the signals converge back as $b\downarrow0$ at fixed $N$. This proves (4) for the original spectra, including positivity and the exclusion of mass at zero.

## 2. A growth function for the two constraints

Fix $\tau$ in the stated range and use its $\eta$ from (1). Denote by $E=[0,1]$ and
$$
 C_\eta=\{e^{i\theta}:|\sin(\theta/2)|\ge\eta\}
$$
the interval and a closed arc. We construct a continuous subharmonic $V$ on the plane, harmonic off $E\cup C_\eta$, satisfying
$$
 V|_E=0,\qquad V|_{C_\eta}=\tau,\qquad
 V\le\tau\ \text{on }|z|=1,\qquad
 V(z)=\log|z|+O(1)\quad(z\to\infty).
 \tag{5}
$$
A useful choice of differential is $H(z)=z(V_x-iV_v)$, writing $z=x+iv$. On the interval the differential should have purely imaginary boundary values. On the arc it should have real values, since $\partial_\theta V=-\operatorname{Im} H$. The following two square roots implement these conditions. The construction is verified directly.

In the open unit disk put
$$
 R(z)=\sqrt{1+\frac{4\eta^2 z}{(1-z)^2}} .
$$
Use the principal square root. The imaginary part of $z/(1-z)^2$ is $(1-|z|^2)\operatorname{Im}z/|1-z|^4$, and its values on the real diameter exceed $-1/4$. Thus $R$ is holomorphic with positive real part. Define
$$
 \begin{aligned}
 H_i(z)&=\frac{\eta\sqrt{-z}}{1-z}\sqrt{\frac{2}{1+R(z)}} ,
          && |z|<1,\quad z\notin E,\\
 H_o(z)&=\sqrt{\frac{1+R(1/z)}2},
          && |z|>1 .
 \end{aligned}
 \tag{6}
$$
All square roots here are principal. In particular $H_i^2=(1-R)/2$ and $H_o(\infty)=1$. Take $V$ inside to be the real part of a primitive of $H_i(z)/z$ on the simply connected slit disk, with limiting value zero at zero. The derivative is $O(|z|^{-1/2})$ there. On the two banks of the slit the differential is purely imaginary, so $V=0$ on both. On the negative radius its integral to $-1$ is
$$
 \int_0^1 H_i(-r)\frac{dr}{r}=T(\eta)
$$
by $r=\tan^2(\theta/2)$. Outside take $\log|z|$ plus the real part of a primitive of $(H_o-1)/z$ normalized to give $V(-1)=\tau$. This primitive exists by the Laurent expansion at infinity, starting in order $z^{-2}$ for its derivative.

For $z=e^{i\theta}$, $0<\theta<\pi$, the inner boundary value of $R$ is
$$
 \begin{cases}
 i\sqrt{\eta^2/\sin^2(\theta/2)-1},&\sin(\theta/2)<\eta,\\
 \sqrt{1-\eta^2/\sin^2(\theta/2)},&\sin(\theta/2)\ge\eta .
 \end{cases}
$$
The value of $R(1/z)$ from the exterior is its conjugate. Also $\sqrt{-z}/(1-z)=1/(2\sin(\theta/2))$ here. Off the arc the two values of $H$ coincide, by their squares and positive real parts, and their imaginary part is negative. On the arc they are both positive real, with $H_o\ge H_i$. Conjugation covers the lower semicircle. Thus the two primitives agree in real part along the circle by tangential differentiation from $-1$, and (5) holds. Near $1$ the derivatives are $O(|z-1|^{-1/2})$, so the matching values extend continuously to $1$ with value zero. For example, integration on small circles about $1$ from the slit to any sector costs $O(|z-1|^{1/2})$. The derivatives stay bounded near both ends of $C_\eta$.

On the interval, the upper normal derivative is
$$
 \sigma(x)=V_v(x+i0)
 =\frac1x\sqrt{\frac{\sqrt{1+4\eta^2x/(1-x)^2}-1}{2}}
 \qquad(0<x<1).
 \tag{7}
$$
Indeed the upper value of $\sqrt{-x}$ is $-i\sqrt x$ in (6). The lower derivative has the opposite sign. Hence the distributional Laplacian is nonnegative. On $E$ its density is $2\sigma$ and on the unit circle it is the jump $\operatorname{Re}(H_o-H_i)$ of the outward radial derivative. Both are with respect to length. These assertions follow by integration by parts on the two sides. Small circles removed around the four endpoints give vanishing terms by the derivative bounds and continuity. Thus $V$ is subharmonic everywhere and harmonic off $E\cup C_\eta$.

We record three consequences.
* Uniformly for $x$ on compact subintervals of $(0,1)$, $V(x+iv)=\sigma(x)|v|+O(v^2)$ by analytic continuation from each side.
* The function is globally Hölder continuous of exponent $1/2$ on distances at most one. Integrate the gradient bound $C(1+|z|^{-1/2}+|z-1|^{-1/2})$ along the segment, subdividing at crossings or taking limits.
* Put $G(z)=\operatorname{arcosh}(|z|+|1-z|)$ and $\tau_*=\log(3+\sqrt8)$. Then
$$
 V(z)\ge(\tau/\tau_*)G(z).
 \tag{8}
$$
Indeed $G$ is the Green function of the interval, as follows by writing $z=(2+\zeta+\zeta^{-1})/4$ with $|\zeta|>1$ and $G=\log|\zeta|$ outside $E$. Its maximum on the circle is $\tau_*$. Apply the minimum principle off $E\cup C_\eta$ to the difference, which tends to positive infinity at infinity. In particular $V\ge0$. Near $1$, (8) gives $V(z)\ge c|\operatorname{Im}z|/\sqrt{|z-1|}$ for $z\ne1$. To check this use $|z|+|1-z|-1\ge |z-1|+\operatorname{Re}(z-1)\ge (\operatorname{Im}z)^2/(2|z-1|)$ and the square-root behavior of $\operatorname{arcosh}$ at one.

## 3. The frequency obstruction

Set $x_c=Y^{-2}$. The local frequency per unit $N$ is $\omega(x)=|y'(x)|=1/(2x^{3/2})$. Formula (7) gives
$$
 (x\sigma)^2(1+(x\sigma)^2)=\eta^2 x/(1-x)^2 .
$$
Since $x\sigma$ increases strictly from zero to infinity while $x\omega$ decreases, they meet once. Substitution gives exactly (2). Thus $\omega>\sigma$ for $0<x<x_c$, and $\omega<\sigma$ for $x_c<x<1$.

Take near minimizers in (4) on a subsequence realizing the lower limit. Their objective is bounded by comparison with the zero polynomial. Thus $|p_N|\le C$ on $E$ and $|p_N|\le Ce^{\tau N}$ on the unit circle, since $c_0=p_N(0)$ is bounded. We obtain
$$
 |p_N(z)|\le C e^{N V(z)}
 \tag{9}
$$
on the entire plane. Indeed $\log|p_N|-NV$ is subharmonic off $E\cup C_\eta$ and bounded above near infinity by the degree constraint. It extends subharmonically across infinity, so the maximum principle on the sphere with those two sets removed proves the assertion.

Fix $x\in(0,x_c)$. The functions $p_N(x+w/N)$ are locally bounded in the complex variable $w$ by (7), (9) and the expansion in Section 2. A subsequence converges to an entire $P$, real on the real line, satisfying
$$
 |P(w)|\le C e^{\sigma(x)|\operatorname{Im} w|}.
$$
Pass to a further subsequence to fix the limiting phase at $x$. On real compact sets the target then tends to $A(y(x))\cos(\gamma+\omega(x)w)$. As in Sections 8–9 of the proposal, a limiting objective less than $2A(y(x))$ forces alternating strict signs of $P$ at consecutive extrema. In a disk of radius $R$ centered at a real extremum $w_0$, this gives at least $2\omega(x)R/\pi-O(1)$ zeros. Jensen's formula for $P(w_0)\ne0$, integrating the zero count against $dR/R$ and bounding the angular mean by the displayed growth estimate, would give
$$
 2\omega(x)R/\pi-O(\log R)\le 2\sigma(x)R/\pi+O(1).
$$
This is impossible. Letting $x\uparrow x_c$ proves $\liminf D_N(\tau)\ge 2A(Y)$.

## 4. Attaining the local threshold

Fix $x_c<a<b<1$. We prove that the oscillation with a cutoff to $[a,1]$, unchanged on $[b,1]$, can be uniformly approximated with a vanishing coefficient penalty. The construction uses the one-variable weighted $\bar\partial$ method. For background on the use of such estimates in polynomial approximation see [Magnússon, Sigurðsson and Snorrason, Section 3](https://arxiv.org/pdf/2306.02486#page=7). Here the target depends on $N$ and its local phase derivative must be absorbed in the weight.

There exist $0<\alpha<1$, $\epsilon>0$, and $c>0$ such that in the rectangle $a\le x\le1+\epsilon$, $|v|\le\epsilon$,
$$
 \alpha V(z)\ge |\operatorname{Im} y(z)|+c|v|,\qquad z=x+iv.
 \tag{10}
$$
Indeed near $1$ the last estimate in Section 2 and boundedness of $y'$ give this even for $\alpha=1/2$ on a small enough neighborhood. On the remaining compact part of $[a,1)$ choose $\alpha\ge1/2$ sufficiently close to one for $\alpha\sigma>\omega$ uniformly. Taylor expansion from the two sides and reduction of $\epsilon$ give (10). Keep the rectangle inside a common holomorphy domain for $B,y$.

Choose a smooth $0\le\chi\le1$ compactly supported in $(a,1+\epsilon)$ and equal to one on $[b,1]$. Choose a smooth cutoff $\xi(v)$ supported in $(-\epsilon,\epsilon)$ and equal to one near zero. Put
$$
 F_N(z)=B(z)e^{-iNy(z)}\,\xi(v)
          \sum_{j=0}^4\frac{(iv)^j}{j!}\chi^{(j)}(x)
$$
and extend by zero. On the real line its real part is the cut-off target. Since $\bar\partial=(\partial_x+i\partial_v)/2$ differentiates only the cutoff factors, the Taylor terms cancel through order three. The derivative of $\xi$ is supported away from $v=0$. Hence
$$
 |F_N|e^{-\alpha NV}\le C,\qquad
 |\bar\partial F_N|e^{-\alpha NV}\le C|v|^4e^{-cN|v|}\le C' N^{-4}.
 \tag{11}
$$

We recall the required elementary weighted estimate. For smooth real $\Phi$ with $\Phi_{z\bar z}>0$ on the plane and smooth compactly supported $g$, there is a distributional solution $\bar\partial u=g$ satisfying
$$
 \int |u|^2 e^{-\Phi}\,dA\le
 \int |g|^2(\Phi_{z\bar z})^{-1} e^{-\Phi}\,dA ,
 \tag{12}
$$
where $dA$ denotes area. In the weighted space the formal adjoint is $T^*=-\partial_z+\Phi_z$. For compactly supported smooth $h$, integration by parts gives
$$
 \|T^*h\|_\Phi^2=\|\bar\partial h\|_\Phi^2+
               \int \Phi_{z\bar z}|h|^2 e^{-\Phi}\,dA .
$$
This follows from $[\bar\partial,T^*]=\Phi_{z\bar z}$. Thus $T^*h\mapsto\langle g,h\rangle_\Phi$ is a bounded functional or conjugate functional with squared norm at most the right side of (12), by Cauchy–Schwarz. Extend by continuity on the closure of the range and by zero on its orthogonal complement. Riesz representation gives $u$ and the weak equation, proving (12).

Smooth $V$ by convolution with a nonnegative smooth unit-mass kernel supported in the disk of radius $N^{-4}$, obtaining $V_N$. It is subharmonic and $\|V_N-V\|_\infty=O(N^{-2})$. Apply (12) with
$$
 \Phi=2\alpha N V_N+2\log(1+|z|^2),\qquad g=\bar\partial F_N.
$$
Here $\Phi_{z\bar z}\ge 2/(1+|z|^2)^2$. By (11) and compact support, the solution $u_N$ has weighted norm $O(N^{-4})$. The difference $P_N=F_N-u_N$ has an entire representative by the distributional Cauchy–Riemann equation and weighted norm $O(1)$. It is a polynomial of degree at most $N$ for large $N$. Indeed for each fixed $N$ the weight is comparable near infinity to $|z|^{-2\alpha N-4}$. Integrating the angular mean square of the Taylor series shows that only powers of order $k<\alpha N+1$ are integrable.

For disks of radius $N^{-2}$ centered at $z_0$ with $|z_0|\le1$, the variation of $NV_N$ relative to $NV(z_0)$ is $O(1)$ by Section 2. The mean value bound on these disks therefore gives
$$
 \max_{|z_0|=1}|P_N(z_0)|\le C N^2 e^{\alpha\tau N}.
$$
Cauchy's coefficient bound makes the penalty in (4) at most $CN^3 e^{-(1-\alpha)\tau N}$, also after taking real parts of the coefficients.

For $z_0\in E$ the unweighted $L^2$ norm of $u_N$ on the same disk is $O(N^{-4})$, so its area average in absolute value is $O(N^{-2})$. On these disks $|\nabla F_N|\le C N$, by the holomorphic factors and $|\operatorname{Im} y(z)|\le C N^{-2}$ wherever the cutoff is active. Thus the area average of $F_N$ differs from $F_N(z_0)$ by $O(N^{-1})$. The mean value identity for $P_N$ now gives $\|P_N-F_N\|_E=O(N^{-1})$, including both endpoints.

The real-coefficient polynomial obtained from $P_N$ consequently approximates $\chi f_N$ on $E$ with error tending to zero. Discarding $(1-\chi)f_N$ costs at most $A(y(b))$, because it vanishes for $x\ge b$. From (4) we have $\limsup D_N(\tau)\le 2A(y(b))$. Taking $b\downarrow x_c$, with $a$ chosen between $x_c$ and $b$ before taking the large-$N$ limit, proves (3).

## 5. Reproducing the numerical enclosure

The accompanying `check.py` uses rational arithmetic. For $|s|<1$ the square-root factor in (1) equals $2\sin(\tfrac12\arcsin s)/s$ at $s=\eta\sin\theta$, with the removable value at zero. The numerator $g_0(s)=2\sin(\tfrac12\arcsin s)$ solves
$$
 (1-s^2)g_0''-s g_0'+g_0/4=0,\qquad g_0(0)=0,\quad g_0'(0)=1 .
$$
Taking the Taylor coefficients and integrating each even sine power in (1) gives $T(\eta)/(\pi\eta/2)=\sum_{j\ge0}t_j$, where
$$
 t_0=1,\qquad
 \frac{t_{j+1}}{t_j}=\eta^2\frac{(4j+1)(4j+3)(2j+1)}{16(j+1)^2(2j+3)}<\eta^2 .
$$
Hence a geometric tail suffices. The other constants use Machin's formula for $\pi$, $2\operatorname{atanh}(1/3)$ for $\log2$ and the positive Taylor series for $\sinh$. This check encloses the value of the analytic formula. The limit and its applicability to the specified finite spectra follow from Sections 1–4.
