# Two obstructions to embedded strings of nearly uniform speed

## Results

Use the conventions of [Physics Commons PC-91114, issue 9754](https://github.com/OpenRSI-Foundation/physics-commons/issues/9754), proposed by Xinglang Zhang and Zhiqing Cui. Their [research note](https://github.com/DelicateNorman/string-peak-speed/blob/6888452a514317e0879c50b3eb8cac42ff002de3/proof.tex) proves the lower bound 8 on the limit inferior below, an upper bound $\sqrt{34/K}$, and the matching lower order in a class with a specified repeated meridian and an additional half-period symmetry. The first result here is

$$
\boxed{\displaystyle \liminf_{K\to\infty} K m_{\rm emb}(K)\ \ge\ 12.}
$$

We also obtain the conjectured lower order $m\ge c/\sqrt K$ under either of two hypotheses.

1. For each wave its dominant scalar component is within $C m$ in $L^1$ of a balanced sign function with at most four switches. All run lengths may vary with $K$.
2. For one wave alone the dominant scalar component has opposite signs and magnitude at least $1/2$ on the two half-periods away from $C m$ neighborhoods of their endpoints. The other wave is arbitrary.

The constant $c>0$ may depend on $C$. The first hypothesis permits arbitrarily many small excursions of the tangents. The second includes the upper-bound family of Zhang and Cui and imposes no symmetry on either vertical component. The question about the $K^{-1/2}$ order without either hypothesis remains open in this work.

## 1. Setting and common estimates

Both waves $p,q$ have mean zero on the unit circle, take values on the unit sphere in three dimensions and have Lipschitz constant at most $K$. Set $m=\max_{u,v}p(u)\cdot q(v)$. As in the question, a spatial self-intersection means equality of the two vector integrals on some pair of independently placed arcs of the same length $0<h<1$. Write $P,Q$ for these integrals. Endpoints and centers are always measured in the traveling-wave coordinates.

Use the frame from page 3 of the cited note. For sufficiently small $m$, the dominant components $f=p_X,\ g=q_Y$ and the vertical components $z=p_Z,\ w=-q_Z$ satisfy
$$
|p_Y|,|q_X|\le 30m,\qquad z,w\ge-40m,\qquad
\int(1-|f|),\ \int(1-|g|)\le 110m.
\tag{1}
$$
Any frame satisfying (1) will do for the hypotheses above. We can swap waves by swapping $X,Y$ and reversing $Z$, or change the signs of the two horizontal axes independently. Here is the argument for the frame. The dot product has zero average in either variable, so its absolute value averages at most $2m$ in either variable. A top unit eigenvector $X$ of $\int pp^T$ has eigenvalue at least $1/3$, whence $|q_X|\le6m$. The analogous eigenvector $Y_0$ for $q$ satisfies $|p\cdot Y_0|\le6m$ and $|X\cdot Y_0|\le18m$. Orthogonalization gives $|p_Y|\le30m$. At a zero of $f$ choose the remaining axis so $z>0$. There $z=1-O(m^2)$, forcing $q_Z\le40m$ everywhere by the dot product inequality. Using a zero of $g$ gives $z\ge-40m$ in turn. Thus $\int|z|,\int|w|\le80m$, giving the last bounds of (1) by the unit length condition. Also $m>0$, since otherwise all dot products vanish by averaging, whereas each connected balanced image spans at least two dimensions.

We work by contradiction along a sequence of embedded examples with $K\to\infty$ and
$$
K m^2\longrightarrow 0.
\tag{2}
$$
Whenever $|f|\le1/4$ at some point, $z$ there exceeds $0.9$ for small $m$ by (1) and the unit length condition. Hence $z\ge1/2$ out to distance $1/(4K)$. This also holds for $g,w$. Zeros exist and $\int z^+\le40m$, so $1/K\le160m$. In particular a gap of size much larger than $m$ around such a zero contains a positive contribution at least $1/(4K)$.

A common argument below uses a box with variables for the two chord positions and the length $h$, with the position intervals continuously parameterized by two copies of $[0,1]$. On the position faces $P_X-Q_X$ and $Q_Y-P_Y$ respectively have opposite strict signs. To force equality by Poincaré–Miranda it suffices to check opposite strict signs of
$$
D=P_Z-Q_Z=\int_P z+\int_Q w
$$
on the length faces **only where the two horizontal differences vanish**. Indeed add to $D$ a continuous multiple of the sum of squares of these differences, with a sufficiently large positive coefficient on the positive face and a sufficiently large negative one on the other. Compactness gives the desired signs on the full faces and preserves the simultaneous zeros.

Choose a length scale $e$ with
$$
m=o(e),\qquad e=o(1),\qquad me=o(1/K).
\tag{3}
$$
Such a scale exists by (2). We may further require $e=o(L)$ for any fixed finite list of positive scales $L$ satisfying $L/m\to\infty$, by choosing $e/m$ to grow sufficiently slowly. At $h=e$ horizontal equality gives $|\int_P f|\le30me$. Somewhere on this arc $|f|\le30m$, so even a one-sided window of length $1/(4K)$ contributes at least $1/(8K)$ to $D$. Elsewhere the total possible loss is at most $80me$. Thus $D>0$. At $h=1-e$ complements give $D<0$ under horizontal equality.

## 2. Both waves close to at most four switches

Assume hypothesis 1. Replace the dominant scalar components in horizontal tests by their balanced sign functions. The error in each horizontal difference is uniformly $O(m)$ by the hypothesis and (1), independently of the endpoints. We never replace a vertical component by a step function.

### Classification and position intervals

By passage to a subsequence, each nonnegative parameter used in the following classification is either $O(m)$ or has ratio to $m$ tending to infinity. A balanced two-switch profile has runs of length $1/2$. For a four-switch profile the two positive lengths add to $1/2$, as do the two negative lengths. Let $a\le b\le1/4$ denote the shorter lengths of the two signs, sorted by size. The other lengths are $c=1/2-a$ and $d=1/2-b$. By a phase shift, an axis sign and a choice of orientation we can work with the order
$$
+a,\quad -b,\quad +c,\quad -d.
\tag{4}
$$
Here $+a$ denotes a positive run of length $a$. Reversing the parameter of a wave simply reflects all its candidate integration intervals and preserves the set of chord integrals. If $a=O(m)$ the profile is $O(m)$ in $L^1$ from a balanced two-switch profile. Indeed delete the short run by changing its sign and adjust the opposite sign boundary by $a$ to restore balance. If $1/4-a=O(m)$ we can instead use the exact four-quarter profile at an $O(m)$ cost. Make these replacements first. Select $e$ as in (3) smaller in order than every remaining large scale among $a,b,1/4-a,1/4-b$ for both profiles.

For any profile other than the four-quarter one there is a phase $s_*$ so the integral over the forward interval from $s_*$ of every length $h\in[e,1-e]$ is at least $e$. For two switches take the beginning of the positive run. For (4) go around the circle starting with $+c$ followed by $-b,+a,-d$, reflecting and rotating if needed. The intermediate local minimum of the primitive is $c-b=(1/4-a)+(1/4-b)\gg e$, where here and below $\gg e$ means the ratio tends to infinity. All other values in this length range are at least $e$ as well. Thus arcs starting at $s_*$ and arcs ending there give opposite signs with room for the $O(m)$ errors. For left endpoints use either interval
$$
[s_*,s_*+1-h]\quad\text{or}\quad[s_*+1-h,s_*+1].
\tag{5}
$$
If neither profile has four equal quarters, these tests for both waves and the length faces $e,1-e$ already give a collision.

A second useful position interval is centered at a specified turn of the sign function. Suppose a final radius $R$ is no larger than either adjacent run, and $R\gg e$. Let $h$ run from $e$ to $2(R-e)$. Vary the center over offsets $[-e/4,e/4]$ from the turn. The model horizontal integral is plus or minus twice the offset, giving strict opposite signs on the position faces. On the final face all these intervals are inside the arc of radius $R-e/2$ at that turn. We call the latter the enclosing arc. For selected cuts in an exact partition of the circle by arcs of radii $R$, summing the vertical integrals over enclosing arcs gives at most $O(me)$ if the number of arcs is bounded, by (1) and mean zero. If the uncovered gaps contain a full window about a zero, the sum is at most $-1/(4K)+O(me)$. Replacing any enclosing arc by an allowed final interval increases its integral by at most $O(me)$, since only $O(e)$ of length is removed. A model turn lying in the middle of a gap of radius at least $e/2$ with both neighboring runs $\gg e$ supplies a zero within $e/4$, by the $L^1$ error bound and continuity.

### One profile with four equal quarters

Let the first wave have the four-quarter profile. One pair of arcs of radius $1/4$ centered on opposite turns tiles the circle. The gaps left by shrinking them contain the other two turns. Thus one of the two enclosing arcs has vertical integral at most $-1/(8K)+O(me)$. Its position interval works up to $h=1/2-2e$.

If the second profile also has four equal quarters, use the same choice for it. If it has two switches, use the same radius at the two opposite switches, which gives at least one enclosing integral $\le O(me)$. In both cases the box forces a collision.

Suppose next the second profile has four runs (4) with $1/4-b\gg e$. Orient and translate it to start with $+c,-b,+a,-d$ at phase zero. The two intervals in (5) are available. At $h=1/2-2e$, any horizontal zero for the second wave has left endpoint within $O(m)$ of one of
$$
1-h/2,\qquad (1-h)/2 .
\tag{6}
$$
Indeed if the endpoints lie on runs of the same sign, the absolute model integral is $h$ or $|h-2L|$ where $L$ is a complete intervening run. The interval cannot cross all four turns since its complement of length $1-h>1/2$ would then fit in a single run. Each possible magnitude is much larger than $m$ since $1/4-b\gg e$. For opposite signs the forward interval or its complement goes through just one turn, since there are four turns. A model integral of size $O(m)$ forces centering within $O(m)$ of that turn. Both incident runs must have length at least $h/2-O(m)$, so they can only be $c,d$. This gives (6), including the possibility of a complementary interval.

The two left endpoints of (6) lie in the interiors of different intervals (5). Their chords are centered at $0$ and $1/2$ and are contained, even with the $O(m)$ errors, in the arcs of radius $1/4-e/2$ at those points. Their combined enclosing integral is at most $O(me)$. Use the interval (5) selecting the smaller one. This makes $D<0$ at every simultaneous horizontal zero of the final face when paired with the previously selected first wave. The box again forces equality.

### A quarter-length tie

The remaining second profile has $b=1/4+O(m)$ and $a,1/4-a\gg e$. Change $b,d$ to $1/4$ at an $O(m)$ cost and use the order (4) beginning at phase zero. The following three ordinary centered arcs exactly tile its circle.

| Turn center | Radius | Covered interval |
|---|---|---|
| $a$ | $a$ | $[0,2a]$ |
| $a+1/4$ | $1/4-a$ | $[2a,1/2]$ |
| $3/4$ | $1/4$ | $[1/2,1]$ |

All radii fit the adjacent runs. The turn at zero is omitted by the enclosing arcs. For paired tests we need two copies of this tiling. On the first wave use one tiling centered at the four successive turns with radii
$$
a,\quad 1/4-a,\quad a,\quad 1/4-a,
$$
and another centered on two opposite turns with both radii $1/4$. The multisets of radii now agree. Pair the six tests by equal radius. Their combined sum of vertical integrals over enclosing arcs is at most $-1/(4K)+O(me)$, since each side covers twice before shrinking and at least one turn is omitted after shrinking. One paired test therefore has $D<0$ uniformly on its final face by (3). The two position intervals at its turns and the initial face $h=e$ yield a collision. This proves the first conditional result by contradiction.

## 3. The unconditional limit inferior

Suppose $Km\le12-\epsilon$ along an embedded sequence with $K\to\infty$. Then (2) holds. Choose fixed $\rho<1$ close enough to one that $12\rho>12-\epsilon$. The following count extends the argument on page 5 of Zhang and Cui.

If the closed sets $f\ge\rho$ and $f\le-\rho$ are visited in alternating order six times cyclically, take a zero of $f$ in each intervening interval. Its distance in the parameter from either endpoint is at least $(\arcsin\rho)/K$, by the speed bound on the sphere and the distance of each endpoint from the great circle $f=0$. At a zero of $g$ put $E=-q$, a fixed vector within $O(m)$ of $Z$. Then $p\cdot E+m\ge0$ everywhere and its integral is $m$. In the six disjoint windows of radius $(\arcsin\rho)/K$ around the selected zeros $s_i$ it is at least $\cos(K|s-s_i|)-O(m)$ by (1) and the spherical speed bound. Integrating gives
$$
Km\ge12\rho-O(m),
$$
a contradiction. The same holds for $g$.

Both large-sign sets of each wave are nonempty by (1) and mean zero. There are therefore at most four transitions between them. Keep the current sign until the next opposite set is reached, starting on a large-sign set and going once around the circle. The resulting sign function with at most four switches is within $O(m)$ in $L^1$ since the region $|f|<\rho$ has measure $O(m)$ and $\int (1-|f|)=O(m)$. Its two signs have durations $1/2+O(m)$ by mean zero. Moving a boundary of a longest excessive-sign run to restore exact balance costs another $O(m)$ and creates no extra switch. Repeat for $g$. Section 2 applies and proves the claimed limit inferior, since a strictly smaller limit inferior for the infimum would yield such a sequence by approximation.

## 4. One wave with two sign changes outside narrow bands

Here we drop all step approximation requirements on the first wave. Assume for the second wave that $g\ge1/2$ on $[Cm,1/2-Cm]$ and $g\le-1/2$ on $[1/2+Cm,1-Cm]$ after a translation and possible sign change. We again argue under (2). We can also use the weaker strict bounds $g>\|p_Y\|_\infty$ and $g<-\|p_Y\|_\infty$ on the same arcs. The proof uses just those weaker bounds. By (1) the $L^1$ distance of $g$ from the balanced two-step function with rising switch at zero is $O(m)$.

In the example on pages 6–7 of Zhang and Cui, the first wave reaches both $X$ and $-X$, and $\|q_X\|_\infty=\eta$. Hence $m\ge\eta$. The ramp half-width of the second wave is at most $\eta/2\le m/2$, and outside these bands $|g|\ge1-\eta^2>1/2$ with the prescribed signs. The example's coordinate frame satisfies (1) directly by the displayed formulas of that construction.

Fix a right endpoint $t$ of the first interval. For every $e\le h\le 1-e$ there is a unique center $v$ in $[-e/4,e/4]$ for which the second interval satisfies $Q_Y=P_Y$. At the faces the model integrals are $\pm e/2$, with $O(m)$ errors. The derivative with respect to $v$ is strictly positive since the two endpoints lie on the prescribed opposite arcs. Thus $v=v(t,h)$ is continuous. Moreover these second intervals are nested as $h$ increases at fixed $t$. Indeed if the left endpoint moved right by $d>0$ under an increase $\Delta h>0$, the right endpoint would move right by $d+\Delta h$. This increases $Q_Y$ by more than $\|p_Y\|_\infty\Delta h$, impossible for $P_Y$. The reversed motion of the right endpoint is ruled out by the same comparison with a decrease in $Q_Y$.

On these intervals consider the continuous pair
$$
H(t,h)=P_X-Q_X,\qquad D(t,h)=P_Z-Q_Z .
$$
There are no simultaneous zeros by embedding. In fact $D>0$ everywhere at $h=e$ and $D<0$ everywhere at $h=1-e$, since the short second interval or its complement contains a full window at a zero of $g$ close to the corresponding switch. Use (1) and (3).

Let $F$ be the periodic primitive of $f$. If $t$ is a global minimum of $F$, then wherever $H\ge0$ we have
$$
0\le F(t-h)-F(t)\le30m .
$$
At a global maximum the analogous bound holds with reversed difference wherever $H\le0$. Select the open side $H>0$ at a minimum and $H<0$ at a maximum. We claim that on each component interval $(l,r)$ of the selected side in the length range, the endpoint values of $D$ cannot change from positive on the left to negative on the right.

First let $r-l\ge 240m$. Subdivide $[l,r]$ into equal pieces of lengths between $240m$ and $480m$. Throughout any one piece, $F(t-h)$ stays in an interval of width $30m$. Hence the piece of the first wave added as $h$ increases contains a point with $|f|\le1/8$. It contains a one-sided window of length $1/(4K)$ at that point by $1/K\le160m$. By nesting the second wave adds a set of the very same length as the piece. The increase of $D$ is at least $1/(8K)-80m(480m)>0$ on each piece.

If $r-l<240m$ and neither endpoint is an outer length face, $H(l)=H(r)=0$. Nesting bounds the integral of $f$ on the added interval in magnitude by $30m(r-l)$, by subtracting the two equalities in $X$. It therefore contains a point with $|f|\le30m$. As before the increase of $D$ is at least
$$
\tfrac12\min\{(r-l)/2,1/(4K)\}-80m(r-l)>0 .
$$
If a short component meets the initial or final length face, use the full second-wave window at that face and a possible loss of at most $80m(e+240m)=o(1/K)$ over the whole short arc or complementary arc. This proves the claim also in that case. Here the argument of $H$ on a length face suppresses the fixed variable $t$.

For clarity, the planar winding argument finishing the proof can be given with a single lifted angle. Join $(H,D)$ at the two length faces to $(0,1)$ and $(0,-1)$ by straight segments in their respective open upper and lower half-planes. For any $t$, lift the angle of this path continuously from $\pi/2$. Its final value is independent of $t$ by homotopy invariance and the absence of zeros. At a minimum of $F$ the final angle must be at least $3\pi/2$. Otherwise the lift would pass from $\pi/2$ to $-\pi/2$ through the open right half-plane, taking the last visit to $\pi/2$ before the first visit to $-\pi/2$. The added segments preserve the sign of $D$ at their respective length faces, so trimming them leaves a component of $H>0$ on the length interval with $D$ changing from positive to negative across its endpoints. This was already excluded. At a maximum the final angle must instead be at most $-\pi/2$, by the identical argument in the left half-plane. These conclusions contradict each other. This proves the second conditional result.

## Scope and checks

Section 2 is a finite geometric case analysis. Section 4 uses nesting for a single selected branch of second-wave chords. For arbitrary waves with many excursions neither the list of partitions in Section 2 nor the nesting argument in Section 4 is guaranteed. The unconditional bound in Section 3 has order $1/K$ and does not settle the asymptotic requested in the issue.

The accompanying Python checks use rational arithmetic for the finite partitions, the ordering of the test positions and numerical constants. The proofs above cover real parameters and all phases. The checks are supplementary and do not verify the topology or the passage to limiting sequences.
