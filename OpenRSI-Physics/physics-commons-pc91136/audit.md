The main proof reviewed as proof.md is distributed as [solution.md](solution.md). The companion files use this link. The two reviews follow.

# Independent assessment of the power bounds for PC-91136

Reviewed on 2026-12-27 UTC against [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/10028) and [the proposers' pinned note](https://github.com/DelicateNorman/liouville-tank/blob/c1e33c073afb6e3ec48d7bf3574922d890fca2b5/proof.md). SHA-256 of the files examined follows.

| File | SHA-256 |
|---|---|
| proof.md | F384A797EA1808562F4871E4FE2CB8BC1A616BD4D77AC6A194AE50F9F29DE609 |
| stronger.md | C9564F5EA3FE7F43B079868EC824B2EFA5E7F3116970E2C3C544E2358C53E532 |
| check.py | 026A25E89944ACA191B6CDF91C4B2209A5D4872B306DA9D228242BF0C977FCED |

**Verdict.** I find no required correction. For a fixed frequency the construction gives one tank for all the sources. The estimate with exponent $40/41$ uses (2). The estimate with exponent $4/5$ uses the additional denominator choice (S3) and the particular conjugating maps. Both are simultaneous upper estimates for the spatial velocity norm. Neither identifies the exact limsup exponent. The logarithmic factors do not affect the disproof.

## From the constructed stages to odd cancellation

The [growth sequence in Watanabe, Theorem 1](https://arxiv.org/pdf/math/0602447), takes the maximum over both signs of the iterate. Its $o(j^2)$ estimate under the stated $C^2$ and aperiodicity assumptions is sufficient for (3). The assumptions apply to the limiting map, whereas the rational stages need no such theorem.

For $q\le N\le q^{10}$ the odd mean vanishes because reflection carries the invariant measure to an invariant measure of the inverse and uniqueness applies. The conjugacy need only preserve cyclic order, since composing with a homeomorphism preserves total variation. A displacement below $1/q$ of each point of a regular grid affects arc counts only within $1/q$ of the two endpoints. The resulting absolute sum error is bounded by a constant times the variation, even if the conjugacy is singular.

For $N>q^{10}$ the important comparison is one-sided. Increasing lifts preserve the order $B^k\ge G^k$ under iteration. Put $R=B^q-p$ and $h=R-\mathrm{id}$. For $z$ on the nearest lifted periodic orbit, $|x-z|\le q^{3/2}\sqrt{h(x)}$. The upper bound in (5) follows from
$$
 G^jz\ge B^{-(q-j)}(z+p),\qquad
 B^jx=B^{-(q-j)}(x+p+h(x)).
$$
The lower bound follows from $B^jz\ge G^jz$. Both estimates use the derivative bound only for $B$. The $q$-block absolute average is therefore at most $C\|\psi'\|_\infty q^{7/2}\sqrt h$ after subtracting the symmetric orbit sum. The displacement of an increasing degree-one lift has oscillation at most one, so $0\le h\le 1+2/b$ and $\sum_{i<m}h(R^ix)\le1+2m/b$. Taking the square root after averaging gives $O(q^4/\sqrt N)$ at $m=\lfloor N/q\rfloor$, as needed. This argument would fail with only a lower bound for the maximum displacement. The extra content of (2) is essential for this derivation.

## Checking (2) and the realization

The time normalization of $K$ gives unit degree, and $K$ conjugates the perturbed flow through time $\eta/q$ to a step $1/(qb)$. Thus the rational model $P$ is strictly above the old stage by scalar flow comparison. Conjugation by $M$ is delicate because its derivative can be of order $b$. At a midpoint $\xi'$ the exact chart identity is $M(\xi'+s/b)=\chi(\Phi_w^{\eta s}\xi')$, including at negative $s$. In a fixed compact range of $s$, the limiting positive velocity on this trajectory gives uniform inverse estimates. The old denominator remains fixed during this argument.

The drift of each of the first $b$ backward iterates of $Q$ from the rational grid is at most $2\delta/b$. Hence one cutoff is exactly one, and the closed support can meet only a bounded number of factors. The vanishing last product makes the recurrence for $A$ exact. In reflecting the correction, $QSQ=S$ gives $h_0(-\theta)-h_0(-Q\theta)$ as the second time difference in (11), with the correct sign. Bounds on derivatives in the scaled coordinate follow by differentiating the bounded number of nonconstant factors at each point and dividing the sum by $b$. The support after applying $H$ lies at distance at most $(2+1/q+4\delta)/b$ from one of the two specified midpoints, modulo integers. Their images after the old rational shift are still midpoints. Thus the input and output charts both allow the uniform composition estimate. The extra derivative for that estimate is available from the flow formula.

The new displacement loses a factor $c/b$ in transporting the positive motion, and at most $(Cb)^2$ in replacing the squared distance to the grid by squared distance to its image. Together with the factor $b$ in the velocity this gives $c'\delta b^{-2}$ with stage-dependent $c'>0$. Choosing $b$ after $\delta$ gives $b^{-3}$. Coprimality gives one orbit and oddness of $MH$ gives its reflection symmetry. Smooth summable tolerances and pointwise order give the required comparison for the limit. The positive tail of successive differences $1/(q_j q_{j+1})$ excludes eventual equality to any rational and forces the claimed Liouville accuracy. The construction of the boundary agrees with §18 of the pinned note. An invertible linear change keeps the curvature numerator nonzero. Reversing the boundary parameter if needed only negates the rotation number modulo one.

## Stronger estimate

I checked the uniformity through the long gaps as follows.

* The logarithmic derivative of $M'$ is at most $C_{\rm old}q$ in absolute value, with the new denominator $q$. On each interval of length $1/q$, the point $H(s)$ is within $2/q$ of every point of that interval when $s$ is the left endpoint. Integrating the pointwise comparison with $M'$ over a translated grid proves (S2) using $\int_0^1 M'=1$. Even a very large stage-dependent bound is absorbed into (S3) by choosing $q$ after fixing the positive stage time. This condition does not constrain the subsequent denominator from above.
* The displacement minimum of $T^{(m+1)q}$ is bounded by its translation number. At a minimizing point each partial excess above the rational translation is between zero and $2(m+1)/b\le4/q$, since these excesses are nondecreasing. The extra block permits a shift of this initial point by any of the first $q$ iterates. The rational grid then supplies the comparison from above for every starting point, costing at most another $1/q$. This checks (S4) without assuming a uniform derivative bound for $Z^{-1}$.
* In the variable $q\theta_i$ only a bounded number of cells is visited. In each dyadic distance interval of size $r$ on one side of a cell, every visit except possibly the last uses at least $c\delta r^2$ of its length. The weighted cost is $O(1/\delta)$ per scale. Distances below $1/m$ contribute at most one in total. This also covers visits exactly on a grid point.
* The bracket in §3 of the supplement is in lifts. For each $j$ the error in physical coordinate is bounded by the integral of $Z'$ from $\min(\xi_i,\theta_i)+jp/q$ to $\max(\xi_i,\theta_{i+1})+jp/q$. Summation before taking the supremum gives $D_q$ and avoids a loss from $\sup Z'$. The subtracted grid sum is zero because the grid is reflection invariant modulo one. Combining the previous bounds gives (S7) uniformly, including the case $m=1$.

## From arbitrary forcing to the velocity norm

The inverse of $L=4\partial_{r_+}\partial_{r_-}$ needed for the particular solution is a rectangular double primitive of the zero extension with factor $1/4$. The transformed source is evaluated at the inverse coordinate map. No volume-density factor enters the differential equation in those coordinates. Each first derivative of the primitive is controlled by the supremum of the source times a fixed coordinate length. Consequently the boundary $C^1$ bound is uniform even over supports approaching the wall.

For the boundary algebra, the difference $A_+-A_+\circ S$ equals
$$
 \tfrac12[(U-U\circ B)-(U-U\circ B)\circ S]
 =\psi-\tfrac12(E-E\circ S).
$$
Averaging the remaining datum over $S$ gives exactly $\rho=(E-E\circ S)/4$. The shift of the averaging window by one is harmless because the observable estimate is uniform in its starting point. The fixed involutions have bounded composition operators on $H^1$. For each iterate the square of the derivative has integral at most its supremum by degree one, so the cost per term in $U$ is $O(1+j)$.

Normalize $\|g\|_{C^1}\le1$ and let $a_N$ denote the bound on $\|\rho\|_\infty$. The squared half-order norm is bounded by
$$
 C\left(a_N^2+N^4N^{-6}+
       a_N\int_{N^{-6}}^{1/2}\frac{dr}{r}\right).
$$
This follows from the minimum of the squared Lipschitz estimate $C N^4r^2$ and the variation estimate $C a_N r$ for the squared difference in $L^2$. Both claimed logarithmic factors follow on taking square roots. The chord extensions satisfy the bound of §6 of the pinned note because their gradient integral has weight proportional to the chord length divided by the absolute derivative of the chord coordinate. This ratio remains bounded at both tangencies. A standard bounded trace right inverse on the smooth tank handles the residual, giving a zero-trace test function $v$.

Finally $\Delta_D^{-1}Lv=(\mathcal A-\lambda^2)v$ in the weak gradient norm. The transfer function has removable value $t\sin(\lambda t)/(2\lambda)$ and solves the scalar equation with zero initial data. The spectral estimate is uniform on $[0,1]$, including zero and the driving frequency. The two terms cost $N^2$ and $t$ times the half-order norm above. Balancing them yields $40/41$ with the stated logarithmic allowance in the main argument and $4/5$ with log power $6/5$ in the supplement. No choice of force or disk enters the construction.

I reran `python -B check.py`. The 834 boundary checks and 100 cutoff checks passed. The four numerical steps had respectively 21, 21, 38 and 38 active samples. These checks are only finite consistency tests. The arguments above address the uniform and limiting steps.

# Independent review of PC-91136

## Scope and verdict

I checked the rational-stage construction, its limit, the average estimates and the passage back to the wave equation against [issue 10028](https://github.com/OpenRSI-Foundation/physics-commons/issues/10028) and the [fixed prior note](https://github.com/DelicateNorman/liouville-tank/blob/c1e33c073afb6e3ec48d7bf3574922d890fca2b5/proof.md). I reviewed both versions of the main proof. The sharper estimate in the separate supplement arose during this review, in collaboration with the author of the main proof.

| File | SHA-256 |
| --- | --- |
| Original proof.md | D005889ABDC01B27A4B2354E705212ABA6D689FB205B59413E06852DA5A2F6D5 |
| Revised proof.md | F384A797EA1808562F4871E4FE2CB8BC1A616BD4D77AC6A194AE50F9F29DE609 |
| check.py | 026A25E89944ACA191B6CDF91C4B2209A5D4872B306DA9D228242BF0C977FCED |
| stronger.md | C9564F5EA3FE7F43B079868EC824B2EFA5E7F3116970E2C3C544E2358C53E532 |

I found no required mathematical correction. For each prescribed frequency the construction produces a tank with a common sublinear power bound for **all** smooth compactly supported sources, hence for the sources of any interior disk. The fixed note gives exponent one under rapid uniform returns and obtains unbounded response more generally. Its examples of slow maximum returns alone would leave the exponent undecided. The proof reviewed here supplies quantitative lower displacement off a symmetric orbit and turns the resulting odd cancellation into a wave upper bound. This is compatible with unbounded growth.

## Rational step, §§5–6

1. Keeping the old stage fixed gives $\tau=\sqrt{q^{-2}+(\eta b)^{-2}}-q^{-1}\sim q/(2\eta^2b^2)$. On each cell the integral coordinate $K$ has an explicit formula. With $y=qx-\lfloor qx\rfloor$, the new fractional part of $qK(x)$ is
$$
 \frac1\pi\operatorname{atan2}\left(
 \sqrt{(\tau+2/q)/\tau}\sin(\pi y),\cos(\pi y)\right).
$$
The midpoints are therefore fixed. Since $qa-pb=1$, the difference of the two rotations is exactly the rectified time $\eta/q$ of $w$. Strict flow comparison holds even on the old zero orbit, and smooth convergence of $P$ to $G$ follows in the original flow coordinate.

2. The global bounds on $M'$ by themselves would lose derivatives. In the charts of (9), the limiting trajectory is explicitly given by $\cot(\pi q x)=-2\pi\eta s$ in its old cell. For any fixed chart radius the trajectory stays in a compact subset of that open cell. The positive lower derivative bound and the upper derivative bounds therefore hold uniformly for large $b$ at each finite order, including $r+1$. The inverse estimates have the same uniformity.

3. In (10) the true orbit differs from the grid by less than $1/(8b)$. The grid point nearest the cutoff center lies within $1/(2b)$, leaving room inside the plateau. Points visiting the closed support come from a grid interval of length at most $4.25/b$, containing at most five grid points for large $b$. This also handles points at the edge of the support. At any input all other factors are constant one on a neighborhood, so product differentiation at that input has bounded cost for each fixed order. Dividing the sum by $b$ gives uniform bounds in the scaled coordinate.

4. Dropping the last vanishing product proves the recurrence for $A(Q\theta)$. The sign of the second contribution in (11) follows from $QSQ=S$. The variable flow times add because the translation commutes with the flow. The term with $Q\theta$ in the support moves the input center by at most $(2+1/q+4\delta)/b$ from $\xi-p/q$. The other term stays within $(2+2\delta)/b$ of $-\xi$. Those centers can agree, which does not change the estimate. The scaled output centers are again old midpoints up to the displayed small shifts. In particular, the mean value estimate for the outer chart uses one additional derivative on a fixed compact interval. The inverse of $H$ has uniform scaled bounds by its positive derivative and the scaled displacement estimate. Thus the composition loses no positive power of $b$. One can choose $\delta$ first, then take arbitrarily large $b$.

## Displacement, limit and average, §§2–3 and 7

The speed along the model orbit is at least its initial value times $e^{-2\pi\delta}$. Initial speed is bounded below by $8b$ times squared distance to the grid. The change back by $Z$ costs one lower derivative factor $c/b$ and two inverse upper factors $(Cb)^{-1}$, leaving the claimed $\delta b^{-2}$ order. Increasing $b$ absorbs the old-stage constant. Coprimality and oddness give one reflection-invariant orbit. Summable errors after each fixed order first appears give a smooth limit with derivative bounded below by choosing the initial $C^2$ budget small. The lift identities pass to the limit. The successive rotation increments are exactly $1/(q_nq_{n+1})$, with tail less than twice the initial summand. This excludes a rational limit and gives the required Liouville inequalities.

[Watanabe, Theorem 1](https://arxiv.org/pdf/math/0602447) applies in both time directions. In (5) the upper comparison uses the inverse iterate of $B$, including when $x+h(x)<z$, where monotonicity already suffices. The lower comparison uses the forward iterate. The bound on the block errors is $O(q^{7/2}\sqrt{h})$ and the telescoping sum of $h$ is at most three. This gives $O(q^4/\sqrt N)$ for $N>q^{10}$. For the other regime the Denjoy conjugacy preserves total variation, and reversibility preserves the unique invariant measure under reflection. The rotation grid comparison therefore costs $O(1/q)$. Both estimates give the asserted uniform exponent $1/10$.

## Wave transfer and the optional bound

Direct substitution using $JS=B$ gives $\rho=(E-E\circ S)/4$. The squared fractional seminorm for shifts up to $N^{-6}$ costs $O(N^{-2})$ after factoring out the data norm. Larger shifts cost the supremum estimate times $O(\log N)$ by bounded variation. The $H^1$ cost of the triangular sum is $O(N^2)$ because $\int (D B^j)^2\le\sup D B^j$. The strict curvature and the smooth boundary parameter give the same linear vanishing for the chord length and the derivative of the chord coordinate at its extrema. The two characteristic integrations bound the trace in $C^1$ by the source supremum alone. I verified the factor four in $L$ and the sign in $d_t$, including the two bounds by $2$ and $t/\lambda$ after and before multiplication by $s-\lambda^2$. The orientation change in §8 can only negate the rotation number. The constructed boundary is a small $C^2$ perturbation of an embedded ellipse before the fixed linear change of coordinates. The strengthened source norm in the revision is valid.

The supplement imposes an additional denominator choice. Its differentiated grid bound uses only $M'$ over one cell and the displacement and first derivative of $H$, so its constant divided by $\delta$ can indeed be absorbed by $\log(2q)$ at that step. The handoff from the minimum-displacement point to every starting point uses the extra $q$ steps in (S4). The resulting path visits at most seven cells in scaled coordinates. Counting visits separately on both sides of each cell gives (S6), and integrating the grid derivative over a common interval yields (S7). The wave error is then $O(N^{-1/2}\log^{3/2}(2N))$ in the normalized data norm. Balancing the two terms gives exponent $4/5$ with logarithmic power $6/5$. Neither this bound nor the basic $40/41$ bound asserts sharpness.

## Reproduction

I ran `python -B check.py` with assertions enabled. The exact checks passed in 834 boundary tests and 100 cutoff tests. The four floating-point smooth-step tests passed with 21, 21, 38 and 38 active samples out of 235, 745, 985 and 1625. These are consistency checks. The uniform derivative estimates and the limiting construction rely on the analytic arguments above.
