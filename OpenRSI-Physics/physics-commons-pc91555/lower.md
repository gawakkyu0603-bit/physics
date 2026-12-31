# A dual lower bound from twenty-two finite radii

Use the notation of [PC-91555](https://github.com/OpenRSI-Foundation/physics-commons/issues/15697). Define
$$
 \alpha=\frac74,\quad a=\frac{48\sqrt2}{5\pi},\quad
 L=\frac{a\,{\rm B}(21/4,1/2){\rm B}(31/8,1/2)}{54\sqrt2},
 \quad D_0=\frac{8\sqrt2 a}{3\alpha},
 \quad m_*=\frac{602433389635493}{320000000000000}.
$$
The result is
$$
 \boxed{\mathcal A\ge L\sqrt{\frac{D_0}{15/2-3m_*/4}}}
 \qquad(\text{approximately }0.05155375).
$$
The logarithmic averaging, scaling law and Jensen inequality below are due to [Zhang and Cui, fixed lower bound](https://github.com/DelicateNorman/plummer-aperture-deficit/blob/f89c57ff9d7442dea938bf8424e23a7caa1ad141/lower.md). The new part is the finite dual certificate for the central moment in §§1–2. It improves their upper bound on the central budget from $27/4-1/18$ to about $6.08805$.

## 1. A probability law retaining the finite-radius constraints

Set $h=8\pi^2 f$, $x=\psi(r)$, and
$$
 B(x)=2\sqrt2\int_0^x\sqrt{x-E}\,h(E,0)\,dE .
$$
The density at zero says $B(1)=3$. For each $0<E<1$ truncate $h$ after the maximum accessible squared angular momentum and use its negative Stieltjes derivative $\kappa(E,dt)$ on $t>0$, including the terminal drop. Then $h(E,0)=\int\kappa(E,dt)$ and each interval is $0\le j<t$, up to endpoints. Integration in $j$ gives
$$
 B(x)-3x^5=2\int\sqrt{[2(x-E)-t/r^2]_+}\,\kappa(E,dt)dE .\tag{1}
$$
Introduce a probability $\nu$ and coordinates $c,v$ by
$$
 d\nu=\frac{2\sqrt2}{3}\sqrt{1-E}\,\kappa(E,dt)dE,\qquad
 c=\frac1{1-E},\qquad v=\frac{t}{2(1-E)} .
$$
For every $0<x<1$, with $g_x=x^2/(1-x^2)$, this gives
$$
 \int U_x\,d\nu=x^5,\quad
 U_x(c,v)=\sqrt{[1-(1-x)c]_+}-\sqrt{[1-(1-x)c-g_xv]_+}.
 \tag{2}
$$
Since $h(E,0)$ is bounded, $B'(1)=\sqrt2\int_0^1 h(E,0)(1-E)^{-1/2}dE$ as a left derivative, by continuity of the Abel integral. As $1-x\sim r^2/2$, (1) therefore has exact budget
$$
 S_f=\lim_{r\downarrow0}\frac{B(x)-3x^5}{r^2}
 =\frac{15}{2}-\frac34\int c\,d\nu.
$$

## 2. Rational inequality and its finite proof

Take $x_i=i/200$ for $i=10,20,\ldots,190,195,198,199$ in this order. Use the corresponding integer weights
~~~
-1274185 -192700 -51303 -28469 -13340 -9467 -6875 -3957
-3125 -2041 -1752 -1464 -1439 -1056 -2666
2220 1344 553 368 228 91 95
~~~
Write these as $w_i$. The certificate in `check.py` establishes
$$
 996+\sum_i w_i U_{x_i}(c,v)\ \le\ 1000 c,\qquad c\ge1,\ v\ge0. \tag{3}
$$
It follows by (2) that $\int c\,d\nu\ge(996+\sum_i w_i x_i^5)/1000=m_*$.

Here is the finite verification in detail. Since $0\le U_x\le1$, $c\ge9$ follows just by summing positive coefficients. For $v\ge1$ the positive-weight terms are all saturated because $g_{x_i}\ge1$ there. All the other $U_x$ are nondecreasing in $v$, so one need only test $v=1$ on this range. Cover $[1,9]\times[0,1]$ by simultaneous bisection of both axes whenever a rectangle fails the following sufficient test.

For $v$ fixed, the function of $A=1-(1-x)c$ is zero for $A\le0$, rises to $\sqrt{g_xv}$, and then decreases. Thus for a negative weight use the lesser endpoint value at the lower $v$. For a positive weight use the upper $v$ and, if the entire $A$ interval is above $g_xv$, evaluate at the smallest $A$. Otherwise $\sqrt{\max(0,\min(A_{\max},g_xv))}$ is an upper bound. On the right side use the lower endpoint of $c$.

All calculations are integral on the grid $1/Q$, $Q=2^{40}$. At a corner $(l/Q,t/Q)$ the radicands before truncation are
$$
 \frac{(200Q-(200-i)l)(40000-i^2)-h}{200(40000-i^2)Q},
 \qquad h=0\ \text{or}\ 200i^2 t.
$$
A nonnegative rational $A$ has lower square-root bound $\lfloor\sqrt{\lfloor Q^2A\rfloor}\rfloor/Q$ and adding $1/Q$ gives an upper bound. The code visits the positive coefficients first, allowing early success once the remaining terms can only decrease the sum. Depth 30 without success raises an error. The run closes after 56,285 boxes including subdivisions, with greatest depth 14. The weights were suggested by a finite linear program. Its accuracy is immaterial to (3).

## 3. Using the central budget at all halo scales

For completeness here are the steps of the fixed lower-bound argument with $S_f$ retained. Suppose the limsup for this fixed model is finite. For $R\ge1$ rescale $t\kappa(E,dt)dE$ by multiplying by $R^{2\alpha}$ and mapping to $(e,\ell)=(RE,R^\alpha t)$. Call the result $\lambda_R$. Replacing the width by a uniform draw $z$ on $[0,\ell]$ gives $\eta_R$, the rescaled $h(E,j)dE\,dj$ on accessible angular intervals. With $y=R/r$ use
$$
 D_R=2\left(\frac{y}{\sqrt{1+y^2/R^2}}-e\right)-R^{-1-\alpha}zy^2,\qquad
 K_R=\mathbf1_{D_R>0}/\sqrt{D_R}
$$
where the kernel is zero off its positive domain. Direct substitution in the shell formula yields
$$
 \int K_R\,d\eta_R=3y^3(1+y^2/R^2)^{-5/2},\qquad
 R^{4+\alpha}\Delta_f(R)=\int_0^1\frac{y\arccos y}{2}\int zK_R\,d\eta_R\,dy .\tag{4}
$$

Take common vague subsequential limits $\lambda,\eta$ on the closed nonnegative quadrants of the averages with $dR/(R\log T)$ on $[1,T]$. Such limits exist because $K_R$ at $y=b+1$ is bounded below by a positive constant on $0\le e\le b,\ 0\le z\le M$ for sufficiently large $R$ depending on $b,M$. This bounds the rectangle mass of $\eta_R$ and hence of $\lambda_R$ by a constant depending only on $b$ eventually. Bounded $R$ ranges are harmless by boundedness of $h$ on compact sets. The uniform mixing passes to the limits because for widths above $M>N$ the mass falling at $z\le N$ is at most $N/M$ times the mass at $z\le M$, and uniform averaging extends continuously to zero width.

The first equation of (4) passes to the limit after integration against any continuous test supported on a compact subinterval of $y>0$. For bounded $z$ only bounded $e$ occur and $\partial_y D_R\to2$ uniformly, so the integrated contribution of $0<D_R<\delta$ is bounded by a constant times $\sqrt\delta$ on each compact rectangle. Continuous truncation away from zero thus suffices. The tail $z>M$ costs $O(1/M)$ in integrated shell mass by the second equation of (4). For a test interval outside $(0,1)$ use aperture $c'R$ with $c'>0$ small enough that the rescaled test interval lies inside $(0,1)$, observing $D_{c'R}=c'D_R$ at the corresponding scaled variables. These bounds apply to logarithmic means by discarding bounded initial ranges of $R$.

Thus the common first marginal $\omega$ satisfies
$$
 \int_{[0,y)}\frac{d\omega(e)}{\sqrt{2(y-e)}}=3y^3\quad\text{almost everywhere}.
$$
Integrate against $(b-y)^{-1/2}$ over $(0,b)$ and use Tonelli to get $\pi\omega([0,b))/\sqrt2$ on the left. This gives $d\omega=a e^{5/2}de$ including no atom at zero. The logarithmic means are invariant in the limit under rescaling $(e,\ell)\mapsto(se,s^\alpha\ell)$ and multiplying mass by $s^{2\alpha}$ for each $s>0$, by the compact bounds on the two shifted end ranges. Consequently in coordinates $C=\ell/e^\alpha$ one has
$$
 d\lambda=a e^{5/2}de\,dP(C)
$$
for a probability $P$. Indeed the mass for $e\le b$ and any given set of ratios scales as $b^{2\alpha}$.

Take $r^2=R^{-\alpha}$ in (1), divide by $r^2$, and use nonnegative compact truncations followed by exhaustion in the averaged limit. This gives
$$
 S_f\ge 2\int\frac{\sqrt{[2-\ell]_+}}{\ell}d\lambda
 =D_0\int C^{-2}dP.
$$
The denominator may first be replaced by $\ell+\epsilon$ and then decreased to $\ell$. The last identity uses $u=C e^\alpha/2$ and excludes any probability at zero. Applying positive truncations to the second part of (4), the original limsup similarly dominates
$$
 \frac a2\int C\,dP\int_0^1 e^{5/2+\alpha}
 \int_e^1\frac{y\arccos y}{2\sqrt{2(y-e)}}dy\,de
 =L\int C\,dP .
$$
Here the first factor $1/2$ comes from the uniform interval. The equality follows by beta integration in $e$ first and then integration by parts in $y$. Jensen's inequality now bounds the limsup below by $L\sqrt{D_0/S_f}$. Using (3) proves the result without a pointwise tail hypothesis.
