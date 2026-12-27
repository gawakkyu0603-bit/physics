# What the limiting stationarity can and cannot establish

This auxiliary example for PC-91116 concerns abstract processes satisfying (10) and (11) in `proof.md` with the **same** functions $h',q$. No realization by a subsequence of the capillary grid is claimed. Its purpose is to distinguish the open part of the physical question from the properties already proved for every subsequential limit.

## A stationary example with simultaneous crossings

Write $s=h'(x)$, $I=h'(J)$ and $g(s)=1/|h''(x(s))|$. Then $dx\,dz$ transforms to $g(s)\,ds\,dz$ in direction-intercept coordinates. Choose $c\ge\max_I g$ and a Haar-distributed planar lattice $\Lambda$ of covolume $1/c$, translated independently and uniformly in its fundamental cell. Keep points with $s\in I$ and independently retain each with probability $g(s)/c$. Return to the coordinates $(x,z)$.

The resulting process is invariant under $z\mapsto z+r-st$, since this is an area-preserving affine map and the retention probabilities depend only on $s$. Its first intensity is $dx\,dz$ and its ordered pair intensity is the product. Indeed uniform translation unfolds the first point with density $c$. The remaining differences are the nonzero vectors of the linear lattice, whose mean counting measure is $c$ times area by Siegel's mean value theorem. Independent retention gives the two claims.

For clarity, the planar mean value formula follows by writing a covolume-one oriented lattice basis as $(v,tv+Jv/|v|^2)$ where $J$ is the counterclockwise quarter-turn. The invariant measure is $dv\,dt$, since left multiplication by a determinant-one matrix preserves $dv$ and shifts $t$ by a function of $v$. A reduced-basis domain has volume $\pi^2/6$. Indeed put $v=r(\cos\theta,\sin\theta)$, $y=r^{-2}$, and take $0\le\theta<\pi$, $|t|\le1/2$, $t^2+y^2\ge1$. The first vector is shortest, unique up to sign off a null set. Conversely choosing a shortest primitive vector with that sign and reducing the other vector modulo the first gives these inequalities. Integrating $d\theta\,dt\,dy/(2y^2)$ gives the stated volume. Unfolding over all possible first primitive vectors simply gives $v$ arbitrary nonzero and $0\le t<1$. Thus the primitive mean density is $6/\pi^2$, and summing over positive multiples gives one. Rescaling gives $c/\zeta(2)$ and $c$ respectively.

The process has collinear triples in $(s,z)$ with positive probability, hence concurrent triples of lines in the twist plane. We verify more precisely that for some $w_0>0$ its count $X(w)$ in $|z|\le w q(x)/2$ satisfies

$$
 \Pr(X(w)\ge k)\ \asymp\ w^2/k^3
 \qquad(0<w\le w_0,\ k\ge2).
$$

For the upper bound, if $w_0$ is small enough then the containing rectangle $I\times[-Cw,Cw]$ cannot contain three noncollinear points of a lattice translate of covolume $1/c$, by triangle area. Thus $k$ points require a primitive vector with components $O(1/k)$ and $O(w/k)$. The probability of such a vector is $O(w/k^2)$ by its mean count. Conditional on the linear lattice, the expected unthinned count in that rectangle under translation is $O(w)$, giving a further factor $O(w/k)$ by Markov's inequality.

For the reverse inequality let $p_0=\min_I g/c>0$, $n=\lceil2k/p_0\rceil$, and fix $s_0$ in the interior of $I$. Choose a sufficiently small constant $a>0$ depending only on the patch. Ask for a primitive vector $v$ with

$$
 a/n\le v_s\le 2a/n,\qquad |v_z|\le aw/n.
$$

There is at most one such primitive vector, since determinants of two vectors in this rectangle have absolute value less than $1/c$ for small $w_0$, and opposite signs cannot both occur. Its probability is therefore the primitive mean count, comparable to $w/n^2$. Given that vector, ask the translate to place a point in $[s_0,s_0+a/(2n)]\times[-aw,aw]$. Again at most one is possible. The determinant of a difference with $v$ would have absolute value less than $1/c$, forcing the difference to be an integer multiple of the primitive vector, incompatible with the horizontal width. The translation probability is therefore comparable to $w/n$. Starting with that point, the first $n$ consecutive points in direction $v$ all fit in the required window when $2a<\operatorname{dist}(s_0,\partial I)$ and $2a<\min_J q/2$. After thinning their expected number is at least $2k$, and the probability of keeping at least $k$ is at least $k/n$, by bounding the count by $n$ on success and $k$ otherwise. This proves the lower bound.

Thus the power three in (1) cannot be improved using only the stated stationarity and pair intensities. This observation says nothing about sharpness for the actual capillary sequence.

## Removing exact concurrence still leaves a void discrepancy

By (12) in `proof.md` the preceding process has quadratic coefficient strictly below $\lambda^2/2$. Its void probability is therefore strictly below $e^{-\lambda w_*}$ at some fixed $w_*>0$. Now add to each retained intercept $z$ an independent continuous jitter supported in $[-\delta,\delta]$. This operation commutes with the shear and the vertical translation. Both intensities stay unchanged by convolution in the respective intercept coordinates. Given the original countable configuration, each prescribed triple has zero probability of concurrence because its three intercept perturbations are independent with densities and the slopes are distinct. Thus almost surely no concurrence survives.

The change in void at $w_*$ is bounded by the expected count within distance $\delta$ of either vertical band edge, at most $4\delta |J|$ by the first intensity. Take $\delta$ small enough to preserve the strict discrepancy. The modified process now has the full Poisson quadratic coefficient by (12), with a different void value at $w_*$. In particular a proof of the exponential law must exploit further information about the capillary sequence, even if all exact concurrences in its limiting arrangements can be ruled out.

