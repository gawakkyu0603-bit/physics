# Two boundaries for exact qutrit correction in dimension eleven

**Yohtaro Soga**  
Independent researcher

## The question and the result

Can two errors keep exactly three correctable dimensions as their entries vary? There are two ways for this to fail. A perturbation could destroy all three-dimensional codes, or it could make a fourth dimension correctable. The two questions involve opposite quantifiers. We give separate estimates and show why a natural contact in one construction does not settle either question.

Use the unscaled diagonal pair $A,B$ of [#943](https://github.com/OpenRSI-Foundation/physics-commons/issues/943), repeated at the start of [Part I](three/proof.md). Vary $C,D$ over arbitrary complex $11\times11$ matrices and put
$$
 r(C,D)=\max(\|C-A\|_{\rm op},\|D-B\|_{\rm op}).
$$
Let $\kappa(C,D)$ be the largest $k$ for which an isometry $X:\mathbb C^k\to\mathbb C^{11}$ makes all four $X^*E^*FX$ scalar for $E,F\in\{C,D\}$. We impose neither a third identity error nor any channel normalization. The code may depend on the perturbation. Define
$$
 \begin{aligned}
 R_3&=\inf\{r(C,D):\kappa(C,D)<3\},\\
 d_4&=\min\{r(C,D):\kappa(C,D)\ge4\},\\
 R_{=3}&=\sup\{s\ge0:\ \kappa(C,D)=3\ \text{whenever }r(C,D)\le s\}.
 \end{aligned}
$$
Take the infimum of the empty set to be infinity. The four-dimensional condition is closed by compactness of the isometries and feasible at the zero pair, so its minimum exists. The same closedness applies to $\kappa\ge3$. Thus
$$
 \boxed{\begin{gathered}
 \kappa(C,D)=3\quad\text{for all }r(C,D)\le0.116621,\\
 0.2740396030 < d_4 < 0.342201610970707662612856074849,\\
 0.116621\le R_{=3}=\min(R_3,d_4)<0.342201610970707662612856074849 .
 \end{gathered}}
$$
Indeed every smaller radius than both thresholds is safe and every larger radius fails at least one condition. The radius $d_4$ itself cannot guarantee exactly three. The lower bound on $d_4$ alone says nothing about survival of a three-plane. A four-plane contains a correcting three-plane, so our upper witness gives **no finite upper bound on $R_3$**. We have neither proved nor assumed a counterexample to $c(2,11)\ge3$.

## How the guarantee passes two apparent barriers

Start with the three groups $\{1,6,8\}$, $\{3,7,10,11\}$, $\{2,5,9\}$. For some perturbation, when can a correcting frame have one column on each of these prescribed supports? [Part II](structure/structure.md) locates the two minimum distances, to within $10^{-50}$:

- arbitrary perturbations, about $0.1151392720450294$,
- diagonal perturbations, about $0.1165258207781016$.

The former leads to a local obstruction for a specified family of boundary tests. The latter has two directions of opposite curvature once off-block coordinates are allowed. A restriction on the shape of a frame can therefore introduce an apparent endpoint well before the guarantee ends.

[Part I](three/proof.md) instead switches between two trial families. A scalar test on the perturbations either gives a boundary certificate directly or confines the errors near a second center in a weighted norm on ten input columns. In the latter case a sheared positive matrix redistributes the available weights while the full eleven-dimensional output is retained. The phase choice is made **once per test**, before applying the degree argument. In the general phase-selection problem of Part II, in the parameter dimensions specified there, the sharp worst costs for continuous choices are $m$ for affine frames and $m/k$ for weighted orthonormal frames, giving $10$ and $10/3$ for ten sites and three columns. This explains why independent pointwise optimization is insufficient for continuity.

The polynomial checks cover the two closed regions. The radius exceeds the $0.09445$ of [Zhang and Cui, #8491](https://github.com/OpenRSI-Foundation/physics-commons/issues/8491) by about 23.47 percent. Keeping the two tests fixed and retuning only the switch and scalar cutoff cannot reach $0.1166243$. This last figure limits that calculation, not the actual codes.

## Why a four-plane bound needs a different construction

[Part III](exclusion/proof.md) encloses the four scalar compression values in a simplex. Subdivision and row-space separation exclude every four-plane at the stated lower endpoint. The 47 leaves require 2,585 restricted-block tests and 94 weight checks.

[Part IV](four/proof.md) first solves a restricted minimization globally. If the four code vectors are required to have pairwise disjoint coordinate supports, the least distance is between
$0.350690877498236033793422152833$ and $0.350690877498236033793422152834$. The unique winning partition up to reordering is
$$
 \{8,9\},\quad\{1,4,11\},\quad\{2,3,10\},\quad\{5,6,7\}.
$$
Allowing overlap yields a closer four-plane. The three stationary examples have negative Hessian indices 4, 2 and 0 after removing symmetry directions. See the [analyticity supplement](four/analytic.md). The last example has one single-column block and one three-column block. It gives the unrestricted upper witness. Local minimality does not establish its global optimality.

## A result for arbitrary errors

[Part V](defect/proof.md) addresses the difference between local stability and the original worst-case question. For any two errors on eleven dimensions, there is a three-frame for which the simultaneous compressed Gram matrix has the form
$$
 [CX\ DX]^*[CX\ DX]=H\otimes I_3\ \pm\ \zeta\zeta^*,\qquad H\succeq0 .
$$
Either sign can be prescribed, with possibly different frames. In the plus case projecting away one common output direction suffices for exact correction. In dimension twelve the exceptional direction in the two-dimensional error-label factor can be prescribed. This uses the scalar-compression theorem of [Abylkairov, #945](https://github.com/OpenRSI-Foundation/physics-commons/issues/945) on an enlarged space. A rank-one residual still allows a nonzero defect. The assertion for arbitrary pairs is weaker than the exact one on the ball.

## Priority and scope

This is an update to [PC-273](https://openrsi.foundation/openrsi-physics/commons/p/PC-000273/). [#29](https://github.com/OpenRSI-Foundation/physics-commons/issues/29) treated the qubit threshold and its [early qutrit supplement](https://github.com/OpenRSI-Foundation/physics-commons/issues/29#issuecomment-7346563396) preceded [#943](https://github.com/OpenRSI-Foundation/physics-commons/issues/943). The [lifted supplement](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7867586196) reached $0.09441$. [Review #2632](https://github.com/OpenRSI-Foundation/physics-commons/issues/2632), the [reviewers' extension](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7867757509) and [#8491](https://github.com/OpenRSI-Foundation/physics-commons/issues/8491) precede this work. Zhang and Cui raised the lower bound on $d_4$ to $0.27126$. The lifted supplement supplied the upper bound $0.343939591$. [#1045](https://github.com/OpenRSI-Foundation/physics-commons/issues/1045) concerns right normalization. Here the center, input metric and error scale are unchanged.

All five parts and the verification files accompany this paper. They use local equation numbers. The proofs are mathematical and computer-assisted. The registered Lean target concerns a different dimension and rank. We request review as a partial result on the written problem.
