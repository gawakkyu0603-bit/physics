# Review of the receiver disjointness argument

Reviewed SHA-256 2DA4B6D0899F5DD7BC58ECD8D5C0AF22CE6545D2923F61BDF3ACCFD2E5DAFD60 of the receiver proof against [PC-91621](https://github.com/OpenRSI-Foundation/physics-commons/issues/15879), [Umekawa, Ono and Wen, Lemma 4.6(ii)](https://arxiv.org/pdf/2612.45218#page=14) and [Cao, #16106, fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/4dec2cc3984589d2e5ebd0f03fb569eae4a77aa1/pc91621/proof.md). The revised results hold as stated. I found no remaining defect.

## Receiver and fixed-unit test

The strict midpoint deficit follows from the positive quadratic lower bound in Lemma 4.6(ii). The maximizing face of the weak-star compact order interval has an extreme point, extreme also in the interval itself. A nonzero common positive part would give a segment through it. The principal ideals are linear, and membership of the perturbation in their sum would allow both signs of a small perturbation of the two positive pieces, contradicting the deficit.

Two corrections in the reviewed revision matter.

- On maximizing a common positive part $c$, disjointness follows immediately for the **two reduced elements**. The revised argument decreases both elements at each step. It decreases the total by the same amounts and uses inclusion of the new ideals in the old ideals. This resolves the concern about subtracting a common part from only one argument.
- For the crossed positive map, the exact opposite cell is
$$
 p(1-e)x+q(1)(H-x)-\big(q(1)-r(1-f)\big)d .
$$
The first term vanishes under the revised condition (1). A mere upper bound by $q(1)x$ would not justify dropping it. In §5, where (1) is relaxed, a separate mass estimate is supplied.

The split $c=c_1+c_2$ in the positivity check is available for each positive input and need not be linear in that input. All four terms in the resulting expression are positive because $H\ge x,d$. The common cell of the selected outputs vanishes by disjointness, including the case of a zero scalar multiplier. The opposite cell is then forced and fails positivity. In the limiting version boundedness controls the masses of unnormalized tables, and weak-star compactness applies without sequential compactness. Rank at most three and normalization at the two units follow directly. All measurement complements are retained.

## Measured cones and scope

The quadrilateral ray normalization uses only the unique linear relation and positivity of the chosen unit. The two separate coefficient shifts in §4 preserve the total and remain nonnegative even with ties at the minima. All ray assignments annihilate the unique relation and vanish outside its support. Positivity of $p+r-q$ holds on the generators, including every unused ray.

In §5 the positive and negative parts of the difference of two states are a minimal base-norm decomposition. Equal mass and the claimed mass of $H$ follow. Pairwise disjoint extreme states need only be distinct, so a nonconstant norm-continuous arc provides the required close pairs. A pyramid over every facet would omit exactly one vertex at each facet, a property inherited by every base via its lateral facets. This proves the simplex conclusion by induction. The adjoining facets of a ridge give two independent affine equations. The normalized vector $q/(s+t-1)$ is in the resulting affine hull and approaches a relative interior point, ensuring positivity. This also works for a zero-dimensional ridge and when one of the two points is kept fixed as in the last paragraph.

For arbitrary receivers the statement covers a measured cone with one independent ray relation and the specified extra facet incidence. For general nonsimplex measured polytopes the argument assumes close disjoint receiver states. It does not assert necessity of this assumption for steering itself. For instance, on a regular pentagon the maximum of an effect vanishing on an edge is attained at the opposite vertex, outside either adjacent edge. The extra incidence alone would not cover that example. Cao already treats all finite pairs. The advance is the stated coverage of receivers without a finite-dimensionality assumption or a given nonsimplicial finite face or retract.

## Additional checks

Exact rational tests covered 2,304 single-relation examples. Both sides of the relation had sizes two through nine, with zero to two unused generators and twelve positive coefficient lists per case including ties. Checks covered the two coefficient shifts, the three functionals on the relation, the required zeros, strict mass gap and coefficientwise domination.

For a second test, convex hulls of random integer points gave 249 nonsimplex polygons. At each corner $w$ with neighbors $a,b$, the adjacent signed areas were normalized to give the effects $e,f$ vanishing respectively on $[w,b]$ and $[a,w]$. A maximizer $z$ of $e+f$ gave a strict gap at 2,044 corners, including at least one in every polygon. In all such cases the exact identity
$$
 s a+t b-z=(s+t-1)w,\qquad s=e(z)/e(a),\quad t=f(z)/f(b)
$$
held with positive mass and the required strict inequality. Only 50 of these corners also had $e(a)=1$ or $f(b)=1$. These finite tests supplement the proof and illustrate why the two scopes should remain separate.
