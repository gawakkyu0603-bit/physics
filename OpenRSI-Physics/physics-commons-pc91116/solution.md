# Rare clusters and the second-order void law for capillary detuning

**Partial result for [PC-91116, Issue 9818](https://github.com/OpenRSI-Foundation/physics-commons/issues/9818).** We use one common uniform twist in the square, with no other averaging. The fixed-width exponential law remains open. We give a uniform large-count bound and identify exactly what can make the limiting void depart from the proposed law at second order near width zero.

Use the notation in the question. In particular $J=[1/4,3/4]$, $x=(j+U)/N$, $y=(l+V)/N$, $(U,V)$ is uniform in $[0,1)^2$, and
$$
 F(x,y)=(x^2+y^2)^{3/4}+((1-x)^2+y^2)^{3/4}-1.
$$
Write $h(x)>0$ for the zero, $q(x)=1/F_y(x,h(x))$, $\lambda=\int_J q$, and $X_N(w)$ for the count with $x\in J$, $y>0$, $|F|\le w/(2N^2)$. Put $p_N(w)=\Pr(X_N(w)=0)$. All constants with a subscript $W$ are uniform in $0<w\le W$, for each fixed finite $W$.

## Results

**Theorem 1.** For all sufficiently large $N$ depending on $W$, and every $k\ge2$,

$$
 \mathbb E[X_N(w)^2\,\mathbf1_{\{X_N(w)\ge k\}}]\ \ll_W\ \frac{w^2}{k},
 \qquad
 \Pr(X_N(w)\ge k)\ \ll_W\ \frac{w^2}{k^3}. \tag{1}
$$

In particular every moment of order less than three is uniformly integrable on bounded width ranges. For each $W$ there is $c_W>0$ such that, uniformly in $0<w\le W$ for all sufficiently large $N$,

$$
 1-\lambda w+c_W w^2 \ \le\ p_N(w)\
 \le\ 1-\lambda w+\left(\tfrac12\lambda^2+O_W(\log(2N)/N)\right)w^2. \tag{2}
$$

**Theorem 2.** Every sequence of sizes tending to infinity has a subsequence on which $p_N$ converges locally uniformly to a function $p$. For every such limit there is a constant $C$ with

$$
 \tfrac14\lambda^2\le C\le\tfrac12\lambda^2,\qquad
 p(w)=1-\lambda w+Cw^2+o(w^2)\quad(w\downarrow0),
 \qquad p(w)\le1-\lambda w+Cw^2\quad(w>0). \tag{3}
$$

Each limit is represented by a stationary random arrangement of straight lines in the two microscopic twist coordinates. The coefficient equals $\lambda^2/2$ if and only if almost surely no three of those lines meet in a point. Thus even one subsequential arrangement with positive probability of concurrence would disprove the proposed law. Excluding concurrence alone would settle only its second-order term.

The [proposer's note, Sections 3–9](https://github.com/DelicateNorman/capillary-gaps/blob/8a48c33bc42ca0ffeffb2b169abd19dbe7e02bc5/proof.md) supplies the curvature argument and the first two factorial moments. We use their pair change of variables, including a version with growing vertical width on subintervals. The additional estimate (1) comes from moving a separated pair through a range of nearby twists and applying a localized variance bound at a larger width. A subdivision by horizontal position deals with groups whose slopes are very close. No independence assumption enters.

## 1. A strip count

On a fixed slightly enlarged interval $J_*$, the height $h$ is smooth, $F_y(x,h(x))>0$, and $0<c_0\le-h''\le C_0$. Indeed $F(x,0)<0$ there and $F$ is increasing at positive heights. Implicit differentiation twice gives $-h''=(1,h')\nabla^2 F(1,h')^t/F_y$ on the graph, strictly positive by the positive Hessian of each summand away from its center. Write

$$
 z=N(l+V)-N^2 h(x),\qquad
 Z_I(r)=\#\{(j,l): x\in I,\ |z|\le r\}
$$

for intervals $I\subset J_*$ of length $\ell>0$. Boundary conventions do not affect expectations. For $2r<N$,

$$
 \mathbb E Z_I(r)=2r\ell,\qquad
 \mathbb E[Z_I(r)(Z_I(r)-1)]=4r^2\ell^2+O(r^2\log(2N)/N). \tag{4}
$$

To see this, unfold the first point to Lebesgue measure $dx\,dz$, since its two coordinate scales have reciprocal Jacobians. The second has horizontal offset $d=a/N$, $a\ne0$ since distinct vertical indices at fixed $x$ differ by $N$ in $z$. Write $S_d(x)=(h(x+d)-h(x))/d$ on $I\cap(I-d)$. For residuals $u,v$ of the two points the equation is

$$
 S_d(x)=b/a+(u-v)/(Na),
$$

where $b$ is the vertical index difference. The function is strictly decreasing, $|S_d'|\ge c_0$, with derivatives uniformly bounded. The change of variables from $x,u$ to $v,u$ costs $1/(N|a|\,|S_d'|)$. For each $a,u,v$ the sum over $b$, divided by $|a|$, is a shifted quadrature of the inverse derivative on the slope image, extended by zero outside. Its variation is uniformly bounded, so the error is $O(1/|a|)$ by summing cell oscillations times mesh size. The integral is $(\ell-|a|/N)_+$. Summing in $a\ne0$ with factor $1/N$ and integrating the residuals proves (4). In particular

$$
 \operatorname{Var} Z_I(r)\ll r\ell+r^2\log(2N)/N. \tag{5}
$$

## 2. A deterministic size restriction

For $r\le W$ and all large $N$,

$$
 Z_I(r)\ll_W 1+\ell N^{2/3}. \tag{6}
$$

In coordinates multiplied by $N$ the points are on a translate of the integer lattice and within vertical distance $W/N$ of the graph $H(t)=Nh(t/N)$. On a horizontal segment of length $L=\eta N^{1/3}$ they lie within height $O(L^2/N+W/N)$ of a tangent. Any triangle formed there has area $O(L^3/N+WL/N)<1/2$ for fixed sufficiently small $\eta$ and large $N$. Hence all are collinear by integrality of twice the area. A vertical line gives at most one point. For a nonvertical line, if the first, a middle and the last abscissas are $t_1<t_2<t_3$, strict concavity gives

$$
 \frac{c_0}{2N}(t_2-t_1)(t_3-t_2)\le 2W/N
$$

by comparison with the chord of $H$. Distinct abscissas are separated by at least one, so choosing a median gives $O_W(1)$ points per segment. This proves (6).

## 3. Large counts with a separated pair

Fix the integer $M=6^8$, and let $B_I$ count ordered pairs of points in $Z_I(w)$ with horizontal separation at least $\ell/M$. Here $I\subset J$ and $w\le W$. There exists $k_0=k_0(W)\ge12$ such that for $k\ge k_0$,

$$
 \mathbb E[B_I\mathbf1_{\{Z_I(w)\ge k\}}]
 \ll_W w^2\left(\frac{\ell^2}{k}+\frac{\log(2N)}N\right). \tag{7}
$$

Assume that such an event is possible. Then $k\le C_W\ell N^{2/3}$ by (6), after increasing $k_0$. Set $R=\tau k/\ell$ with a small fixed $\tau>0$, and let $s$ be the slope at the midpoint of $I$. Average over translations of the twist by

$$
 (t/N,(s t+r)/N),\qquad |t|\le R/\ell,\quad |r|\le R.
$$

We may choose a fixed $\rho>0$ so that enlarging $I$ at each end by $\rho\ell$ keeps the enlarged interval $I^+$ inside $J_*$. We have $|t|/N^2\le\rho\ell$ because $k/(\ell^3N^2)\le C_W^3/k^2$ and $k_0$ can be increased. Modulo-one wraparound simply relabels the indices. A point moves to

$$
 x'=x+t/N^2,\qquad z'=z+s t+r-N^2(h(x')-h(x)).
$$

Thus every counted point lands in $Z_+=Z_{I^+}(A R)$ for a fixed $A$, since $|h'-s|\ll\ell$ there and we may take $R\ge W$. Choose $\tau$ small enough that $\mathbb E Z_+=2AR|I^+|\le k/2$, then increase $k_0$ as needed. Because $R\ll_W N^{2/3}$, (5) applies for large $N$.

For each translation, change integration variable from the old twist to the new uniform twist. At a fixed new twist and for a fixed separated ordered pair counted by $Z_+$, the fraction of the translation rectangle which moves both points back into $Z_I(w)$ is $O(M w^2/R^2)$. Indeed both reversed abscissas must stay in $I$, an interval restriction on $t$. The reversed residual difference has derivative of constant sign and magnitude at least $c_0\ell/M$ there, by strict curvature. It must have absolute value at most $2w$. This leaves at most $4Mw/(c_0\ell)$ length in $t$, and then at most $2w$ in $r$. Divide by the rectangle area $4R^2/\ell$.

The original large-count event implies $Z_+\ge k$, so averaging gives a bound

$$
 \ll \frac{M w^2}{R^2}\mathbb E[Z_+^2\mathbf1_{\{Z_+\ge k\}}]
 \le \frac{4M w^2}{R^2}\operatorname{Var} Z_+
$$

up to a fixed factor. Equation (5) proves (7).

## 4. Iteration over narrow intervals

Write $T(I,k)=\mathbb E[Z_I(w)^2\mathbf1_{\{Z_I(w)\ge k\}}]$ and partition $I$ into $M$ equal children $I_i$. If $B_I<Z_I(w)^2/2$, some counted abscissa has at least half of all abscissas within $\ell/M$, including itself. They meet at most three children up to null boundaries. One child thus contains at least $Z_I(w)/6$ points. Consequently for $k\ge k_0$,

$$
 T(I,k)\le C_W w^2(\ell^2/k+\log(2N)/N)+36\sum_{i=1}^M T(I_i,k/6). \tag{8}
$$

At thresholds $k_0/6\le k<k_0$ the same bound holds with the children omitted, by $Z^2\mathbf1_{Z\ge2}\le2Z(Z-1)$ and (4), increasing $C_W$. Fix $k_0$ large enough that every nonzero node including these terminal ones satisfies $k\le C_W\ell N^{2/3}$ by (6).

Start at $J$ with $k\ge k_0$. At depth $j$, the total first-term cost in (8) is at most $C_W w^2(216/M)^j/k$. For the error term it is at most $C_W w^2(36M)^j\log(2N)/N$. A nonzero node requires $(M/6)^j\le C_W N^{2/3}/k$. Since $\log(36M)/\log(M/6)=10/7$, summing the errors costs at most

$$
 C_W w^2 (N^{2/3}/k)^{10/7}\frac{\log(2N)}{N}\ll_W w^2/k.
$$

Here $N^{20/21-1}\log(2N)$ is bounded. This proves (1) for $Z_J(w)$, using (4) directly when $2\le k<k_0$.

For large $N$, $X_N(w)\le Z_J(Cw)$ with $C$ fixed by the inverse function theorem at the compact resonant arc. This proves (1). Uniform integrability for positive powers below three follows by summing dyadic tails. For the sharp first and second terms in (2), the vertical band at $x$ in residual coordinates has endpoints $\pm wq(x)/2+O_W(w^2/N^2)$. Unfolding as in Section 1, or the argument of the proposer's note, gives

$$
 \mathbb E X_N=\lambda w+O_W(w^3/N^4),\qquad
 \mathbb E[X_N(X_N-1)]=\lambda^2w^2+O_W(w^2\log(2N)/N). \tag{9}
$$

The first error uses cancellation of the quadratic term of the inverse height. For the second, integrate instead over $u=N^2F$, $v=N^2F'$ where $F'$ denotes the second point's level. The secant becomes $(h_{v/N^2}(x+d)-h_{u/N^2}(x))/d$, with $h_t$ the height at level $t$. Its change in $C^2$ is $O_W(1/(N|a|))$. The inverse derivative in the quadrature acquires the smooth bounded weights $\partial_t h_{u/N^2}(x)\partial_t h_{v/N^2}(x+d)$, still with uniformly bounded variation. The continuum sum is the Riemann sum of translated correlations of those weights with the zero offset omitted, with $O_W(1/N)$ error before integration over the two levels. This proves (9) uniformly down to arbitrarily small positive $w$.

Finally $p_N=1-\mathbb E X_N+\mathbb E(X_N-1)_+$. The last expectation is bounded above by half the factorial second moment. Choose a fixed large $k$ so (1) makes the factorial second moment on $X_N\ge k$ at most $\lambda^2w^2/4$. On the remainder $(X_N-1)_+\ge X_N(X_N-1)/k$. This proves (2).

## 5. The stationary line limit

Record all the points $(x,z)$ defining the strip process on $J\times\mathbb R$, without a vertical cutoff, as a locally finite counting measure $\Pi_N$. Every sequence admits a subsequence converging in distribution for the vague topology. Indeed the first intensity is exactly $dx\,dz$, which bounds the probabilities of large compact counts by Markov's inequality on an exhaustion. Bounded counts on each compact of the exhaustion give relative compactness by diagonal extraction. Denote a limit by $\Pi$.

Its first and ordered factorial second intensities are respectively

$$
 dx\,dz,\qquad dx_1\,dz_1\,dx_2\,dz_2. \tag{10}
$$

For the latter, use the same quadrature as (4) on two possibly different rectangles in $(x,z)$. The domain in $x$ becomes $I_1\cap(I_2-d)$ and the two residual ranges are arbitrary bounded intervals. The zero offset contributes no distinct pair for large $N$. The limiting integral is the product of the two rectangle areas. This calculation also gives convergence against continuous compactly supported tests by rectangular approximation. The estimate (1) for strip counts gives uniform integrability of the squares of compact counts, so both expectations pass to the limit, using the diagonal subtraction in factorial moments. In particular almost surely all abscissas are distinct.

Put $s(x)=h'(x)$. The law of $\Pi$ is invariant under every transformation

$$
 (x,z)\longmapsto(x,z+r-s(x)t),\qquad (t,r)\in\mathbb R^2. \tag{11}
$$

Indeed a translation of the uniform twist by $(t/N,r/N)$ sends the residual to the stated value up to $O_t(N^{-2})$ and the abscissa moves by $t/N^2$. The expected boundary loss or gain on compact residual sets is $O_{t,r}(N^{-2})$ by unfolding on $J_*$. Testing against continuous compactly supported functions proves the asserted invariance.

In the plane with coordinates $(t,r)$ each atom represents the line $z+r-s(x)t=0$. The family is locally finite since slopes are bounded and the original counting measure is locally finite. Write $X(w;t,r)$ for the number of lines satisfying $|z+r-s(x)t|\le w q(x)/2$. Then

$$
 p(w)=\Pr(X(w;0,0)=0)
$$

is the subsequential limit of $p_N(w)$. The limiting boundary has zero intensity and the inverse-height error changes the probability by $O_W(w^2/N^2)$ by unfolding. Convergence is locally uniform by monotonicity and continuity, since (10) gives $|p(w)-p(v)|\le\lambda|w-v|$. Thus any already convergent subsequence of void functions is represented after further extraction.

## 6. The coefficient at zero

Index unordered pairs by $x_i<x_j$ and denote their unique line intersection by $P_{ij}$ in the $(t,r)$ plane. Mark it by the entire line configuration centered there, with the two distinguished lines. Write $\nu$ for the expected measure of these marks over intersections in the unit square. More generally the joint intensity of intersection locations and marks is Lebesgue measure times $\nu$. Indeed, for any fixed measurable mark condition the location intensity is translation invariant by (11) and locally finite by (10), hence a constant multiple of Lebesgue measure. This proves the product statement on rectangles and then for all nonnegative measurable tests. The marginal of $\nu$ on $(x_i,x_j)$ is

$$
 |s(x_i)-s(x_j)|\,dx_i\,dx_j,\qquad x_i<x_j,
$$

by changing variables from the two intercepts to their intersection in (10).

In a marked arrangement $\zeta$, write $Q_{ij}$ for the parallelogram

$$
 |r-s(x_i)t|\le q(x_i)/2,\qquad |r-s(x_j)t|\le q(x_j)/2.
$$

Its area is $q(x_i)q(x_j)/|s(x_i)-s(x_j)|$, with $\nu$-integral $\lambda^2/2$. For $u=(t,r)\in Q_{ij}$ let $K_\zeta(u)$ count those lines through the marked origin satisfying $|r-s(x)t|\le q(x)/2$. This count is at least two and finite. Let $X_\zeta(w;wu)$ count all lines in the marked arrangement at the indicated width and location. It is always at least $K_\zeta(u)$ and tends to it as $w\downarrow0$, by local finiteness.

At a point covered by $n\ge2$ strips, give each of the $\binom n2$ pairs weight $2/n$. Their total is $(n-1)_+$. Apply this identity at the origin and integrate using the location and mark intensity, changing variables from intersection location $P_{ij}$ to $u=-P_{ij}/w$. We get

$$
 \frac{p(w)-1+\lambda w}{w^2}
 =\int \nu(d\zeta)\int_{Q_{ij}}\frac{2}{X_\zeta(w;wu)}\,du
 \ \le\ C:=\int \nu(d\zeta)\int_{Q_{ij}}\frac{2}{K_\zeta(u)}\,du. \tag{12}
$$

Dominated convergence gives equality in the limit at zero. The upper bound on $C$ is the integrated area, and the lower bound follows by inserting $w=2/\lambda$ into $0\le p(w)\le1-\lambda w+Cw^2$. If a third line goes through a marked origin then all three strips cover a neighborhood of $u=0$, making the inner inequality against area strict. Conversely with no concurrence the integrand defining $C$ is one. Positive probability of any concurrence is equivalent to positive $\nu$-measure of such marks, by stationarity and a countable unit-square covering. This proves Theorem 2.

## Scope

The point-process representation does not identify a unique limiting law. The fixed-width question requires information about the other lines seen from an intersection in (12). The translated thin-annulus problem reviewed by [Schlie, Section 4.2](https://arxiv.org/html/2611.16769v1#S4.SS2) also distinguishes the first two moments from a full Poisson statement. The variance result of [Colzani, Gariboldi and Gigante](https://arxiv.org/abs/1807.06889) concerns thin annuli. Our estimates use the curvature and a graph patch from [Zhang and Cui's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9818).

