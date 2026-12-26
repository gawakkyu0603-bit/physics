# Exact finite-length comparisons for a closed elastic wire in a disk

**Yohtaro Soga** (Independent researcher)

## Result

For [Physics Commons PC-90989 (PC-090989)](https://github.com/OpenRSI-Foundation/physics-commons/issues/8885), let $B(L)$ be the minimum of $\int|\gamma''|^2\,ds$ for unit-speed periodic $W^{2,2}$ curves of length $L$ in the closed unit disk. Position and tangent are periodic. Crossings and repetitions are allowed. Write $e_n(d)=B(2\pi n+d)-(2\pi n+d)$.

**Theorem.** For every $n\ge1$ and $0\le d\le2\pi$,
$$
 e_n(d)\ge\min\{e_1(d),4\pi-2d\}.
 \tag{1}
$$
Hence the proposed limit is correct. In fact if $e_1(d)\le4\pi-2d$, then $e_n(d)=e_1(d)$ for every $n$.

**Section 6** further gives an exact finite-length formula and circle rigidity. For every $n\ge3$ the two upper comparisons in Section 5 already give the minimum. For $n=2$ one additionally allows twice the free reversal cost.

The question, upper bounds, excess identity, opposite-contact strategy, and free-arc force and phase calculations are from X. Zhang and Z. Cui, [*Where does a long confined wire store a fractional turn?*](https://github.com/DelicateNorman/wire-phase/blob/38a237a2d66cb5a2ab35e7f50c8611733930e724/proof.md), especially §§2–5 and 10–16. Their §§4–5 include the length variation and the terminal interval result, in particular the range from $d=\pi+2$ to $2\pi$. For the local excess identity see [L. Mugnai, §5.2, (20)–(21)](https://arxiv.org/html/2609.10605v2#S5.SS2), who credits the whole-loop identity to Wojtowytsch in Remark 5.6. We give the estimates needed here, including a weaker version of their connector bound, so their numerical certificates are unnecessary.

The key change is to minimize over **arcs with a lower bound on length minus signed turn**. This absorbs the unknown turning number of the original loop. A small length penalty gives compactness. We show that the lower bound must be active below the circular comparison. A reverse turn within each remaining excursion then bounds the sum of their forward endpoint angles, leaving room to close the arc in one turn.

## 1. Excess and the two arc problems

Let $J$ denote rotation by $\pi/2$, $T=\gamma'$, $N=JT$, $T'=\kappa N$, $p=\gamma\times T$ and $q=\gamma\cdot T$, where $\times$ is the planar determinant. Then $p'=\kappa q$ and $q'=1-\kappa p$. At a wall contact on a loop the tangent has orientation $p=\pm1$. We require tangency also at both ends of every arc. On a loop or between contacts,
$$
 E=\int(\kappa^2-1)\,ds
 =\int\big[(\kappa-p)^2+1-p^2\big]\,ds\ge0,
 \qquad \delta=\int(1-\kappa)\,ds .
 \tag{2}
$$
For $0<\varepsilon<1$ minimize $P=E+\varepsilon\ell$ over unit-speed $W^{2,2}$ arcs in the disk, with free length $\ell>0$ and free contact positions, in either setting below.

* **Reversal.** The endpoint orientations are $+1,-1$.
* **Equal orientations.** Both orientations are $+1$ and $\delta\ge d$, where $d>0$.

Whenever competitors exist, minimizers exist. Indeed bounded $P$ bounds $\ell$ and $B_{\rm arc}=\int\kappa^2$. In the first setting $2\le\int|\kappa|\le\sqrt{\ell B_{\rm arc}}$ by $p'=\kappa q$. In the second, $d\le\ell+\sqrt{\ell B_{\rm arc}}$. Thus lengths stay away from zero. On rescaling the parameter to $[0,1]$ we have weak $W^{2,2}$ and strong $C^1$ subsequential convergence, with lengths converging. The signed turn is continuous by the uniform convergence of tangents and weak convergence of their derivatives. The bending integral is lower semicontinuous.

## 2. The multiplier and endpoint conditions

There is a multiplier $\mu\ge0$, zero for reversal or a slack constraint, giving stationarity of $P-\mu\delta$ for the following two-sided variations.

1. Use a smooth displacement compactly supported in an open free interval, a component of $\{|\gamma|<1\}$.
2. Rotate by a variable angle $t\chi(s)$ about the disk center, where $\chi$ goes from zero to one inside a free interval and stays one on the entire following part.

Compose the variations on the original parameter interval and then reparametrize by arclength. They preserve containment and endpoint orientations for small parameters. The speed stays bounded away from zero, so the geometric integrals are continuously differentiable in these parameters by the speed and determinant formulas for arclength and curvature. In the active case there is a compactly supported displacement with positive first variation of $\delta$. Indeed the turn is locally constant for such displacements, and the length derivative is $-\int\gamma''\cdot\eta$. Some free interval exists since an arc entirely on the wall with positive orientation has $\delta=0$. No free interval can be straight since it starts tangent to the disk. Choose the sign of a test field $\zeta$ with $\delta'[\zeta]>0$. Using this displacement as the second parameter to restore $\delta=d$ gives the common multiplier $\mu=P'[\zeta]/\delta'[\zeta]$ by the implicit function theorem. Its sign follows by varying in the increasing direction alone.

Put $c=1+\mu-\varepsilon>0$. The stationary functional is $\int(\kappa^2-c+\mu\kappa)\,ds$. On a free interval compact variations yield
$$
 \int 2\kappa N\cdot\eta''-(3\kappa^2+c)T\cdot\eta'=0 .
$$
Here the variations of speed and signed curvature at unit speed are $T\cdot\eta'$ and $N\cdot\eta''-2\kappa T\cdot\eta'$. Integrating in distributions gives a constant vector $F=(2\kappa N)' +(3\kappa^2+c)T$. This first yields local absolute continuity of $\kappa N$, then of $\kappa$, and the equations bootstrap to smoothness with
$$
 F=(\kappa^2+c)T+2\kappa'N,\qquad
 2\kappa''=-\kappa(\kappa^2+c),\qquad
 (\kappa^2+c)^2+4\kappa'^2=f^2,\quad f=|F|.
 \tag{3}
$$
These bounds and the ODE give smooth one-sided extensions to both ends.

In variation 2 only the chosen interval changes the integrals. The change of signed turn there is exactly $t$ for small $t$, by the endpoint tangent rotations. Integration by parts for the other terms gives $[2\kappa N\cdot\eta'-F\cdot\eta]$ evaluated at the ends, with $\eta=\chi J\gamma$. Thus $\gamma\times F=2\kappa+\mu$ at the right end and throughout, since $T\times F=2\kappa'$. At an endpoint of orientation $\sigma$ this gives
$$
 \sigma(\kappa^2+c)=2\kappa+\mu .
 \tag{4}
$$
Also $\sigma\kappa\ge1$ from the one-sided second derivative of $|\gamma|^2/2$ at its maximum with zero first derivative. Consequently at positive endpoints $\kappa=K:=1+\sqrt\varepsilon$. At negative endpoints when $\mu=0$ we have $\kappa=-K$.

Rotate coordinates so $F=(f,0)$, writing $\gamma=(X,Y)$. Then
$$
 X'=(\kappa^2+c)/f>0,\qquad Y=-(2\kappa+\mu)/f .
 \tag{5}
$$
For endpoints $+,+$ or, when $\mu=0$, $+,-$, the absolute endpoint heights agree. Thus $X$ starts strictly negative and ends strictly positive. At the ends $fX=-2\sigma\kappa'$ since $\gamma=-\sigma N$. In particular the curvature starts increasing and ends decreasing for $+,+$, increasing for $+,-$.

## 3. Excluding zero-multiplier arcs at low cost

**Lemma.** For all sufficiently small positive $\varepsilon$, a free interval satisfying (3)–(5) with $\mu=0$ has the following costs.

* For orientations $+,-$ its $P$ exceeds $2\pi$.
* For orientations $+,+$ with some negative curvature its $P$ exceeds $4\pi$.

**Proof.** Now $c=1-\varepsilon$. In (3) put
$$
 y=f/c-1,\quad U=K/\sqrt c,\quad
 \kappa=\sqrt{cy}\sin t,\quad
 \frac{dt}{ds}=\frac{\sqrt c}{2}\sqrt{2+y(1+\sin^2t)} .
$$
Here $y>U^2$ by the strict endpoint derivative signs. Substitution and uniqueness for (3) justify this parametrization across extrema. Starting at $t_0=\arcsin(U/\sqrt y)$ we end at $2m\pi-t_0$ in the first case and $(2m+1)\pi-t_0$ in the second. In both cases $m\ge1$, using negative curvature in the second. Set $h=4m$ and $h=4m+2$, respectively. Define
$$
 H_j(t)=\frac{y\sin^2t+j}{\sqrt{2+y(1+\sin^2t)}},\qquad
 A_j=\int_0^{\pi/2}H_j\,dt,\qquad C_j=\int_0^{t_0}H_j\,dt
 \quad(j=\pm1).
$$
The chord equation from (5) and the cost are
$$
 \sqrt c\,\sqrt{(y-U^2)(y+U^2+2)}=h A_1-2C_1,\qquad
 P=2\sqrt c\,(h A_{-1}-2C_{-1}).
 \tag{6}
$$
Indeed $f\Delta X=2\sqrt{f^2-(K^2+c)^2}$ equals the integral of $\kappa^2+c$.

Suppose one assertion fails along $\varepsilon\downarrow0$. Then $y$ stays bounded, since $A_{-1}\to\infty$ as $y\to\infty$ and $|C_{-1}|\le(\pi/2)(U^2+1)/\sqrt{y+2}$. Also $h$ is bounded by the first equation since $C_1\le A_1$. Pass to a subsequence with $h$ fixed and $y$ converging. Equation (6) passes continuously to $c=U=1$, and the limiting $y$ exceeds one since the right side of the chord equation is positive. Below we use these limiting parameters.

We use the elementary bounds
$$
 \begin{aligned}
 4A_1&\ge a(y):=\frac{\pi(y+2)}{\sqrt{2+7y/4}},\\
 2C_1&\le b(y):=\frac{8}{3\sqrt{(y-1)(y+2)}},\qquad C_{-1}\le0,\\
 A_{-1}&\ge \frac{\pi}{4}g(y),\qquad
 g(y)=\frac{y}{\sqrt{2+7y/4}}-\frac1{\sqrt{y+2}}-\frac1{\sqrt{2y+2}} .
 \end{aligned}
 \tag{7}
$$
For $v=\sin^2 t$, the average of $v$ on a quadrant is $1/2$, and its average weighted by $v$ is $3/4$. Apply Jensen to the convex decreasing function $(2+y+yv)^{-1/2}$ for the lower bounds on the positive terms, and its endpoint secant for the upper bound on the subtracted integral. For $C_1$ substitute $u=\sqrt y\sin t$ and bound the denominator $\sqrt{(y-u^2)(y+2+u^2)}$ below by $\sqrt{(y-1)(y+2)}$ on $[0,1]$. The same Jensen estimate shows the divergence used above.

Write $R(y)=\sqrt{(y-1)(y+3)}$. The functions $a,g,R$ increase and $b$ decreases. For $1<y\le2$, $R(y)\le\sqrt5<a(1)/2\le2A_1$, impossible. For $2\le y\le5.7$ the next table gives strict lower bounds for $a(l)-b(l)-R(r)$ on successive intervals, using $\pi>3.14$ and squaring positive quantities.

| $l$ | $r$ | lower bound |
|---:|---:|---:|
| 2 | 3 | 0.55 |
| 3 | 4 | 0.40 |
| 4 | 4.9 | 0.10 |
| 4.9 | 5.3 | 0.17 |
| 5.3 | 5.5 | 0.16 |
| 5.5 | 5.7 | 0.05 |

This contradicts $R=hA_1-2C_1\ge a-b$. Thus $y>5.7$, and $g(5.7)>1$ gives limiting $P\ge8A_{-1}>2\pi$. When $h\ge6$, $R\ge 3a/2-b$ and $3a(5.7)/2-b(5.7)>R(8)$ force $y>8$. Then $g(8)>4/3$ gives limiting $P\ge12A_{-1}>4\pi$. Both contradict the supposed failure. $\square$

## 4. The total endpoint angle fits in one turn

Fix a sufficiently small $\varepsilon$ from the lemma. Every reversal competitor has $P>2\pi$. Indeed take a minimizer and cut from its last positive contact before the first negative contact to that negative contact. This is a free interval and the other portions have nonnegative $P$ by (2). Reflection gives the same result in reverse order.

Suppose the equal-orientation problem has a competitor of cost $P<4\pi-2d$. Take a minimizer. It has no negative contact, since cutting there would give two reversals. Each free interval has **strictly positive** $\delta$. Otherwise delete it and rotate the following part to match position and tangent. This is possible because both orientations agree. The resulting arc is still admissible and strictly decreases $P$ by (2) and the length penalty. Deleting the entire arc is impossible since $d>0$.

Some free interval exists. On every one, curvature must become negative, since nonnegative curvature would be concave by (3), hence at least $K>1$ between the endpoints, giving negative $\delta$. The second part of the lemma therefore rules out $\mu=0$. In particular
$$
 \delta=d,\qquad \int(\kappa-1)^2\,ds=E+2d<4\pi .
 \tag{8}
$$

In the coordinates of (5) for a given interval let $\theta\in(-\pi/2,\pi/2)$ be the tangent angle. It runs from $-\alpha$ to $\alpha$, with
$$
 \alpha=\arccos((K^2+c)/f),\qquad
 \beta=\arccos(c/f)>\alpha>0 .
$$
On any component of $\{\kappa<0\}$ the angle decreases from $\beta$ to $-\beta$ by (3), since at both zeros $\cos\theta=c/f$ and $\theta'=\kappa$. Hence on this free interval
$$
 \int(\kappa-1)^2\,ds\ \ge\int_{\text{one negative component}}-4\kappa\,ds
 =8\beta>8\alpha .
 \tag{9}
$$
There can only be finitely many free intervals because $\beta\ge\arccos(c/(K^2+c))>0$ for this fixed minimizer. The remaining contact set is thus a finite union of closed intervals and points. Any positive-length contact interval follows the wall with $\kappa=1$, so deleting it as above preserves $\delta$ and saves the penalty. Only isolated contacts remain.

The arc's total signed turn $S$ is now the sum of the $2\alpha$ over all its free intervals. By (8)–(9), $0<S<\pi$. Its length is $S+d$. Its endpoint positions differ by rotation through $S$ modulo $2\pi$ because both tangents follow the positive wall orientation. Complete it with a positive wall arc of length $2\pi-S$. This gives a closed admissible wire of length $2\pi+d$ with unchanged $E$. All joins match tangents, as required for $W^{2,2}$.

## 5. Comparison with arbitrary closed wires

Let $0<d<2\pi$. Suppose a closed wire of length $L=2\pi n+d$ violates (1). Translate it to touch the wall and orient it positively there. Write $\int\kappa\,ds=2\pi k$ for its integral tangent turn, with $k\in\mathbb Z$. If $k\ge n+1$, Cauchy–Schwarz gives
$$
 E\ge(2\pi(n+1))^2/L-L\ge4\pi-2d .
$$
Thus $k\le n$. Cutting at the chosen contact gives equal orientations and $\delta=L-2\pi k\ge d$, with no restriction on how far below $n$ the turning number lies. Choose $\varepsilon>0$ sufficiently small for the lemma and for $E+\varepsilon L<\min\{e_1(d),4\pi-2d\}$. Section 4 closes the minimizing arc to produce a length-$2\pi+d$ loop of excess at most this penalized cost, contradicting $e_1(d)$. This proves (1). The endpoints follow from (2) and full unit turns.

Finally one may append $n-1$ full wall turns at a contact of a translated shorter minimizer, giving $e_n(d)\le e_1(d)$. The $(n+1)$-fold circle of radius $L/(2\pi(n+1))$ gives $e_n(d)\le4\pi-2d+(2\pi-d)^2/L$. Together with (1) these prove the limit and the asserted finite equality. No embeddedness or prescribed topology was used.

## 6. Exact finite-length formula

This section extends [my first version](https://github.com/gawakkyu0603-bit/physics/tree/d5571c1dde9986eeba5da64c314f788208a586c7/OpenRSI-Physics/physics-commons-pc90989). See also [Q. Qian, #9667](https://github.com/OpenRSI-Foundation/physics-commons/issues/9667) and the [companion proof, Sections 2–7](https://github.com/QingyunQian/OpenProblemHunter/blob/13dad6974d2c393aecb854e924f872fad0f3df8b/problems/PC-90989-confined-wire-phase/proof.md). Qian reports the same (1) and limit using wall excision, a global variational equation and a phase-plane classification with interval estimates. Our argument above and the refinement below use a penalized arc instead. We make no priority claim for the common result.

Write $A$ for the infimum of $E$ over the reversal arcs in Section 1, the connector constant studied in Sections 10–15 of Zhang and Cui. It is finite. For instance, $(\cos \pi t, \frac14\sin 2\pi t)$ for $0\le t\le1$ is a regular example after reparametrization. Put
$$
 C_n(d)=4\pi-2d+\frac{(2\pi-d)^2}{2\pi n+d}.
$$

**Finite-length theorem.** Throughout the full phase interval,
$$
 \boxed{\displaystyle
 e_2(d)=\min\{e_1(d),C_2(d),2A\},\qquad
 e_n(d)=\min\{e_1(d),C_n(d)\}\quad(n\ge3).}
 \tag{10}
$$
In particular, whenever $n\ge3$ and $C_n(d)<e_1(d)$, **every** minimizer is a circle traversed $n+1$ times, up to position and orientation. For $n=2$ the same rigidity holds if $C_2(d)<\min\{e_1(d),2A\}$. We leave $e_1$ unevaluated and do not assert that the third entry is ever strictly best at $n=2$.

### Sharper arc estimates

We need two refinements of Section 3. In the limiting chord equation (6) one has

* for $h\ge6$, limiting $P>5\pi$,
* for $h=4$, limiting $P>7\pi/3$ and limiting length less than $2\pi$.

These statements refer to convergent subsequences of the bounded-cost arcs with $\mu=0$ treated there. For the first assertion we already have $y>8$, whence
$$
 R\ge 3a(8)/2-b(8)>R(10),\qquad g(10)>5/3 .
$$
Thus $P\ge12 A_{-1}>5\pi$ in the limit.

For the second assertion we strengthen $y>5.7$ to $y>6.18$. On $5.7\le y\le6.18$ use the function $D(v)=(2+y+yv)^{-1/2}$ from (7). Its second derivative is at least $3y^2/[4(2+2y)^{5/2}]$. Under the uniform quadrant measure the variance of $v=\sin^2t$ is $1/8$, and under the measure with density $2v$ it is $1/16$ (the third moment under the original measure is $5/16$). Adding half the second derivative lower bound times each variance to the corresponding Jensen estimate gives
$$
 4A_1\ge\pi\left(\frac{y}{\sqrt{2+7y/4}}+
 \frac{2}{\sqrt{2+3y/2}}\right)+
 \frac{3\pi (y+4)y^2}{128(2+2y)^{5/2}} .
$$
The last term is above $0.029$ by using $5.7$ in the numerator and $6.2$ in the denominator. For each consecutive pair $l,r$ from
$$
 5.7,\ 5.85,\ 6,\ 6.1,\ 6.15,\ 6.17,\ 6.18
$$
the lower bound
$$
 3.14\left(\frac{l}{\sqrt{2+7l/4}}+
 \frac{2}{\sqrt{2+3r/2}}\right)+0.029-b(l)-R(r)>0
$$
contradicts (6) on that interval. All six comparisons and those below can be checked by rational square-root bounds as in the accompanying script.

For $y\ge6.5$ use $g(6.5)>7/6$. For $6.18<y<6.5$ use
$$
 -4C_{-1}=4\int_0^1\frac{1-u^2}{\sqrt{(y-u^2)(y+2+u^2)}}\,du
 \ge\frac{8}{3\sqrt{y(y+2)}} .
$$
This yields limiting $P\ge 2\pi g(6.18)+8/(3\sqrt{6.5\cdot8.5})>22/3>7\pi/3$. The limiting length for $h=4$ is at most $4\pi/\sqrt{2+y}<2\pi$ from the phase parametrization.

### The two-reversal comparison

Let the penalty decrease to zero and use reversal minimizers. Such a minimizer consists of exactly one free interval. Indeed the cut in Section 4 retains a reversal, and any discarded piece of positive length would strictly save cost. The penalized minimum tends to $A$, by comparison with every fixed competitor. The costs are bounded, so the subsequence estimates just proved apply. In particular $2A>14\pi/3$. If $2A<5\pi$, a sequence tending to $A$ exists with lengths $\ell<2\pi$ since only $h=4$ is then possible in the limit.

For any such arc rotate its initial point to $(1,0)$ and write its terminal polar angle as $\theta$. Insert a negative wall arc of length $t=L/2-\ell$ at the terminal point. Follow with the reflection of the original arc across the horizontal axis, rotated by $\theta-t$. This starts at the new point with negative orientation and ends at angle $-t$ with positive orientation. A positive wall arc of length $t$ closes the loop. For $L=2\pi n+d$ and $n\ge2$ one has $t\ge0$. The matching tangents give the required Sobolev regularity. Thus $e_n(d)\le2A$ in this case. If $2A\ge5\pi$ the same bound already follows from $C_n(d)\le5\pi$.

### Lower bound and rigidity

Take $n\ge2$ and $0<d<2\pi$. If a loop has $E<\min\{2A,C_n(d)\}$, then $E\ge e_1(d)$. To prove this, assume also $E<e_1(d)$. Translate and orient as in Section 5. Cauchy–Schwarz for $k\ge n+1$ would give $E\ge C_n(d)$, hence $k\le n$. Choose the penalty small enough that
$$
 E+\varepsilon L<\min\{e_1(d),2A,C_n(d)\}.
$$
For the minimizing arc in Section 4 a negative contact would already cost at least $2A$ by the definition of $A$. As before all free intervals have positive deficit and contain negative curvature. The case $\mu=0$ is impossible for small penalties by the strengthened $h\ge6$ estimate, since $C_n(d)\le5\pi$. Hence $\delta=d$ and the replacement for (8) is
$$
 \int(\kappa-1)^2\,ds=E_{\rm arc}+2d<C_n(d)+2d
 \le4\pi+2\pi/n\le5\pi.
$$
The argument of (9) now gives total signed turn $S<5\pi/4$, still strictly below $2\pi$. Closing on the wall again contradicts $e_1(d)$. The same proof for $k\le n$ only needs $E<\min\{e_1(d),2A,5\pi-2d\}$, since $C_n$ was needed to restrict the turn and give the last estimate.

Together with the three competitors this proves the three-entry formula. For $n\ge3$, $C_n(d)\le14\pi/3<2A$, so the third entry is redundant. The endpoints follow from unit turns. For rigidity, observe that $(2\pi-d)^2/(2\pi n+d)<\pi$ for every $n\ge2$ and $0<d<2\pi$. Thus in either strict circular regime, $E=C_n(d)<\min\{e_1(d),2A,5\pi-2d\}$ forces $k\ge n+1$. Equality in Cauchy–Schwarz then gives $k=n+1$ and constant curvature. At the endpoints the strict comparison in the assertion is impossible.

For example, for each fixed $d$ with $e_1(d)>4\pi-2d$, the exact excess above the limiting value is $(2\pi-d)^2/(2\pi n+d)$ for all sufficiently large $n$. This conclusion and (10) concern the finite-size correction left open by the limiting comparison.
