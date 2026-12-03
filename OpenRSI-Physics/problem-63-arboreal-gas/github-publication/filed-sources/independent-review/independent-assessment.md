# Independent audit of the weighted wheel and whirl manuscript

**Verdict, 3 December 2026.** The fixed-wheel threshold \(0\leq\lambda\leq1\), strict signs for positive fields, all three sharp infima at fixed rim fields, and the coefficientwise statements restricted to the two same-type pairs pass. The proof covers every \(n\geq3\). The mathematical contribution should be identified through the explicit sharp quantities and the interpolation theorem. Earlier results already imply the qualitative sign on arbitrarily weighted graphic wheels. The official Problem 63 requires a forest counterexample. At \(\lambda>1\) the positive covariance belongs to the larger, nongraphic forest-plus-rim model.

The reviewed source was **weighted-wheel.md**, SHA-256 **b01ffb8a445ee61b2d60aa0587b817ae9078f3ce8875e76fec5723d781ef345d**. The checker here uses no computational routines from the researchers who wrote that source. The reviewer is an AI subagent separate from the authoring agent.

## Arbitrary activities and every type of pair

In the normalized variables \(x_e\) for selected spokes and \(t_e=1/y_e\) for missing rims, the term with no variable is exactly the added full-rim configuration, of weight \(\lambda\). For any nonempty set of rim cuts, a component of the remaining rim paths independently chooses zero or one of its incident spokes. Thus its factor is \(1+\sum x_i\), including singleton path components. In the trace expansion \(C=uv^\top\) factors the trace into those same component factors. For no cuts the trace of the unipotent upper-triangular product equals two. This proves \(F=\mathrm{tr}\prod UT-(2-\lambda)\), for empty and nonempty cuts and every incidence ordering. Multiaffinity allows deletion of both marked parameters in calculating their Rayleigh difference. Complementing two indicators preserves covariance and complementing just one reverses it.

The symbolic calculation in **verify.py** treats all eight entries of the two unmarked products as free indeterminates. Its three identities are therefore polynomial identities of generic matrices, independent of length or edge activities. For two spokes the signed numerator is \(c^2D_B+g^2D_A+\kappa cg\), where \(\kappa=2-\lambda\). For positive fields the two oriented arcs each contain a rim, so \(c,g>0\). Coefficientwise \(c\ge D_A-1,\ g\ge D_B-1\), as specializing the nonnegative-entry products at zero spokes gives \(I+(D-1)C\).

For rim–rim, conjugating \(C\) to its rank-one diagonal projection gives \(\Delta=\kappa ae-D_AD_B-D_Afg-D_Bbc\). In that basis \(b,f\le0\) coefficientwise and \(c,g\ge0\) coefficientwise. Indeed the difference of the two components when acting on \((1,1)^\top\) is preserved by a rim and increased by a spoke. The first component is at least \(D\) coefficientwise, because a rim multiplies it exactly by \(1+t\) and a spoke adds \(x\) times the nonnegative second component. Each of the two arcs contains a spoke, so both \(a>D_A,\ e>D_B\) even when the selected rims meet. These facts give positivity also at the closed endpoint \(\lambda=1\). They prove coefficientwise positivity of the excess over the zero-spoke value.

For a mixed pair put
\[
 Q=e(c+d),\quad H=D_A e(e-g),\quad K=D_Bd(c+d),\quad
 R=D_Ad-(c+d),\quad S=D_B(e-g)-e .
\]
The generic identity is \(\Delta=(2-\lambda)Q-H-K\). The two products between a selected spoke and a selected rim are respectively \((TU)^j\) and \((UT)^{n-1-j}\), with differing activities on each letter. For \(A\), appending \(T(t)\) changes \(R\) to \((1+t)R\). Appending \(U(x)\) adds \(xc(D_A-1)\). For \(B\), prepending \(T(t)\) changes \(S\) to \((1+t)S\). Prepending \(U(x)\) adds \(xg(D_B-1)\). These identities prove \(R,S\ge0\) coefficientwise. Any first applicable pair \(TU\), or \(UT\) built in reverse, produces a strictly positive surplus of size \(xt^2\). At least one of the blocks is nonempty, also for adjacent marked edges. In particular \(Q>0,H>0\).

A separate rational proof of the decisive sign avoids radicals:
\[
 H(-\Delta-\lambda Q)
   =(H-Q)^2+Q\big((c+d)S+eR+RS\big)>0 .
\]
Indeed \(HK=Q(c+d+R)(e+S)\). This argument establishes the strict mixed inequality for every \(n\) and also makes clear why a generic sum-of-positive-coefficients claim would be excessive. For \(W_3\) with opposite edges \(s_0,r_1\) and \(\lambda=0\), the coefficient of \(t_0x_1x_2t_2\) in \(-\Delta\) is **−2**, as counted directly from forests.

## Bounds and sharpness

Fix positive \(y_i\). At zero spokes the two arc products in the original basis are \(I+(D-1)C\). The signed lower envelopes are therefore

| Markers | Sharp infimum over positive spoke fields |
| --- | --- |
| Two spokes, \(\Delta\) | \((D_A-1)^2D_B+(D_B-1)^2D_A+(2-\lambda)(D_A-1)(D_B-1)\) |
| Two rims, \(\Delta\) | \((1-\lambda)D_AD_B\) |
| One of each, \(-\Delta\) | \(\lambda D_AD_B\) |

For the mixed row, the top component of \(B(1,0)^\top\) is at least \(D_B\). The bottom component of \(A(1,1)^\top\) is at least \(D_A\): for a new \(T(t)\) this follows because the upper component before the step is also at least \(D_A\). A new \(U(x)\) leaves the lower component fixed. Consequently \(Q\ge D_AD_B\). At zero spokes \(R=S=0\) and \(H=Q=K=D_AD_B\); continuity gives the sharp infimum. For two rims direct variable inversion gives \(\Delta_{y_i,y_j}Z=Y^2t_i^2t_j^2\Delta_{t_i,t_j}F\), as can also be verified from the four coefficients in those two variables. At \(\lambda=0\) the lower bound in the original variables is exactly \(\prod_{k\ne i,j} y_k(1+y_k)\). None of these conditional extremal statements is an infimum of the physical covariance after normalization.

For each fixed \(n\ge3\), take two distinct rims with positive rim fields and send all spokes to zero. The rim–rim numerator tends to \((1-\lambda)D_AD_B\). It is negative for \(\lambda>1\) and remains negative for sufficiently small positive spokes. At \(\lambda=1\) the signed numerator is strictly positive with all activities positive and can tend to zero. At \(\lambda=0\) the mixed infimum of zero has the analogous interpretation. For \(\lambda<0\) the added configuration has negative mass, outside the probability model. The theorem requires distinct edges and a simple rim of length at least three. On the closed boundary that includes zero edge fields, deterministic absent edges can have zero covariance.

## Reproduction and attempts to falsify the theorem

From the workspace root, run **wsl --exec python3 -B work/post-bench20-wheel-review/verify.py**. SymPy proves three matrix identities and the rational mixed certificate by symbolic expansion. A different part of the program constructs the support by union–find over subsets of the actual graph edges. For \(n=3,4,5,6,8\) it finds 38, 134, 462, 1,582 and 18,462 forests. At each size it tests every marked pair with unequal positive fields and directly recomputes the boundary values, for \(\lambda=0,2/3,1\). In all this gives 1,644 exact checks. It finds the above negative mixed monomial and a positive-covariance control beyond the threshold: for \(W_3\), unit rims, all spokes \(1/100\), and \(\lambda=2\), the two-rim numerator is \(-199889399/100000000\). These computations are reproducible in **output.json**. The general assertions above follow from the invariants of products of arbitrary length.

## Priority and reference boundaries

* Bado's published Theorem 1.1 gives all sizes at unit activities, using the multivariate two-state transfer and the same three distinguished pair types. Remark 7.2 explicitly asks for the arbitrary-weight sign. The transfer, the three cases and the unit-activity theorem need appropriate attribution. Wagner's Example 5.2 records all-weight I-Rayleigh for the fixed wheel \(W_7\); Erickson's thesis also covers graphs on at most seven vertices. [Bado, article and Remark 7.2](https://www.sciencedirect.com/science/article/abs/pii/S016771522600324X) · [Wagner, Example 5.2](https://arxiv.org/pdf/math/0602648#page=22) · [Erickson, thesis](https://uwspace.uwaterloo.ca/items/fac5cdd5-a289-460d-969a-5f51d0c60793/full)
* Schubr's three-terminal replacement gives an indirect previous route to the wheel's qualitative result, notwithstanding Bado's earlier open remark. For disjoint rim edges, split the two intervening arcs into fans with their internal spokes. Each fan has width at most two and boundary equal to the hub and the two ends. Replacing each leaves the hub, four marked endpoints and at most two new sites. For a disjoint spoke and rim there are only three peripheral boundary vertices and two such fan replacements, leaving at most six vertices. A positive terminal partition connecting both ends separately from the hub ensures a surviving hub-avoiding end-to-end path in each replacement. A common cycle through the marked pair can therefore be chosen. For incident pairs the general positive-cycle criterion applies directly. This deduction uses the earlier replacement and finite-vertex results; the cited articles need not name the final wheel corollary. [Schubr, edition 10](https://research.luminaryoddities.org/all-research?edition=10&paper=negative-edge-correlation-three-terminal-forest-interface) · [Schubr, star marginals](https://research.luminaryoddities.org/degree-laws-and-edge-correlations-for-random-forests/v/3) · [Erickson](https://uwspace.uwaterloo.ca/items/fac5cdd5-a289-460d-969a-5f51d0c60793/full)
* The whirl as relaxation of the rim circuit-hyperplane is classical. The IGNI bulletin of 3 November 2026 explicitly considers exactly the whirl support and computes certain unequal-field endpoint covariance deficits. Its positive roots are roots of a deficit-comparison equation in a spoke weight. The bulletin explicitly excludes a sign theorem for all choices of fields. This is important prior work on the model; it does not give the three infima or the independent full-rim multiplier threshold. [Seymour, §6](https://web.math.princeton.edu/~pds/papers/regular/paper.pdf#page=18) · [Denham, Schulze and Walther, Example 2.26](https://doi.org/10.1007/s11005-020-01352-3) · [IGNI bulletin, scope and date](https://igni-wheel-whirl-three-roots.vercel.app/)
* The reported official research covers cycle rank at most six or at most fifteen edges, comprising all wheels through \(n=7\) directly. Its requested output is a positive covariance of genuine forest indicators. A recent preprint gives connected-spanning-subgraph and cographic-independent-set counterexamples and specifically leaves the graphic forest question open. The universal isolated wheel/whirl claims supported here are the positive-field threshold and sharp numerator envelopes. An exhaustive global priority claim would require additional evidence. [Official Problem 63](https://openrsi.foundation/openrsi-physics/#task-frontier-arboreal-gas-correlation) · [Official prior results](https://openrsi.foundation/openrsi-physics/data/tasks.json) · [Guo preprint](https://hexagonmath.org/2611.01368v1)

## Addendum. Complete coefficientwise classification

**Independent verdict.** For each fixed \(n\ge3\) and \(\lambda\in[0,1]\), the signed Rayleigh difference has nonnegative coefficients in all background fields if and only if the pair is not a nonincident spoke and rim. Equivalently, the only pairs with a negative coefficient are \(s_i,r_j\) with \(i\notin\{j,j+1\}\), indices modulo \(n\). The signs refer to the complete multivariate polynomial, with the rim-complement convention corrected. A specialization that sets activities to zero may erase its negative monomial.

**Incident mixed pairs.** One of the arcs is empty. For \(A=I\), the \(\lambda=0\) polynomial \(-\Delta\) is
\[
(e-D_B)(e-g-1)+S.
\]
Propagate \((1,0)^\top\) from the right through \(B\). The first coordinate dominates the product of rim determinants coefficientwise. Starting at one, the difference of its coordinates is preserved by a rim factor and grows by \(x\) times the second coordinate under a spoke factor. Hence both factors, as well as \(S\), have nonnegative coefficients. When \(B=I\), the corresponding formula is
\[
(c+d-D_A)(d-1)+R.
\]
Propagating \((1,1)^\top\) shows that its second coordinate dominates \(D_A\) coefficientwise as proved above. The diagonal entry \(d\) has constant term one and nonnegative coefficients. For each type of incidence, transitioning from zero to \(\lambda\) adds \(\lambda e(c+d)\), which is coefficientwise nonnegative. Together with the same-type analysis this proves the sufficient criterion at both endpoints and for the entire interval.

**A labelled minor and an explicit coefficient.** For a nonincident pair \(s_i,r_j\), retain precisely the three spokes at \(i,j,j+1\). Leave \(r_j\) uncontracted. Its complementary unmarked rim path from \(j+1\) to \(j\) is split into two nonempty intervals by \(i\). In each retain one rim, denoted \(a,b\), and contract all its other edges. The contracted edges are a forest. Their contraction leaves three distinct peripheral vertices; the retained spokes attach one to each. Every forest of the resulting \(W_3\) lifts uniquely by restoring the contracted edges, without adding any deleted spoke. The marked spoke is opposite the marked rim in this \(K_4\). In \(F\) the deletions and contractions are the substitutions \(x_v=0\) and \(t_h=0\) respectively. The exceptional full rim carries the same constant \(\lambda\). These substitutions commute with the two marked derivatives and preserve each coefficient on the face with all eliminated exponents zero.

On the reduced wheel, the coefficient of the product of the other four variables in \(-\Delta\) is \(\lambda-2\). At zero extra mass the direct sector convolutions count 2 and 4 ordered pairs of background monomials, respectively. Their difference is −2. The coefficient is \([m](p_{00}p_{11})-[m](p_{10}p_{01})\), with \(p_{\alpha\beta}\) the four marked sectors and \(m=t_a t_b x_jx_{j+1}\). The additional constant in \(p_{00}\) contributes exactly \(\lambda\) because the coefficient of \(m\) in \(p_{11}\) is one: that configuration keeps all three spokes and omits all three rim edges. The negative coefficient persists at \(\lambda=1\).

In the ordinary activity polynomial \(Z\), a mixed physical Rayleigh difference equals
\[
\Delta_{x_i,y_j} Z=(\prod_{h\ne j}y_h^2)\,(-\Delta_{x_i,t_j}F)(x,1/y).
\]
Every exponent on an unmarked rim is in \(\{0,1,2\}\); reversing it to \(2-e\) gives a bijection of monomials. In particular,
\[
[x_jx_{j+1}\,y_a y_b\!\!\prod_{h\notin\{j,a,b\}}\!y_h^2]\,
   \Delta_{x_i,y_j} Z=\lambda-2.
\]
Thus the coefficient lifts without contamination from any other term. Neither a limiting sign nor loss of a marked derivative is involved.

**Independent finite falsification test.** **verify_classification.py** enumerates forests by the cycle rule, builds all four marked sectors and convolves their monomials, encoding exponents in base three. For each pair in \(W_3,W_4,W_5,W_6\), it tests all coefficients at \(\lambda=0,1\), giving 308 pair–endpoint tests, with a negative coefficient in exactly 100. Each of those 100 had the predicted value at the specified monomial. Results are in **classification-checks.json**. The incidence decompositions and labelled-minor proof above hold for every rim length.

**Earlier coefficient results.** Wagner's Example 5.2 already exhibits the \(K_4\) adjacent/opposite distinction; Conjecture 5.4 asks whether a negative forest coefficient forces a \(K_4\) minor in which the two specified edges are opposite. The \(\lambda=0\) wheel classification verifies that conjectured implication on this family. Semple and Welsh, Theorem 4.2, classify binary matroids whose differences are coefficientwise nonnegative simultaneously for every pair through exclusion of a \(K_4\) minor. Their result already shows the existence of some bad pair on every graphic wheel. Neither cited theorem classifies all marked pairs for each value of the whirl interpolation parameter. The \(K_4\) obstruction in the ordinary forest should receive explicit attribution. [Wagner, Example 5.2 and Conjecture 5.4](https://arxiv.org/pdf/math/0602648#page=23) · [Semple and Welsh, Proposition 4.1 and Theorem 4.2](https://ir.canterbury.ac.nz/server/api/core/bitstreams/1cf68e98-580e-4f92-8ab6-371751ffd382/content#page=13)
