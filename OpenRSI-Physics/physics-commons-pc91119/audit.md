# Reviews of the uniform estimate

The local draft proof.md is published as solution.md. The first reviewer contributed a check of the field lemma and identified an adjoint indexing error, corrected in the current version. The second reviewer assessed the revised proof independently.

# Independent audit of the linear elimination argument for PC-91119

Review date 2026-12-27 UTC. Target [proof.md](solution.md), [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/9874), [pinned starting point](https://github.com/DelicateNorman/dipole-gap/blob/e93c4ac478274581e89e40b2734f017c8857ff41/proof.md).

- Original SHA-256 `E97EA12D2EF6A24999AC610C209C2CEDB26EB84F4D7823BA373171A131F80C1D`
- Revised SHA-256 `8EEC3541A2BE2D92112DC95E572827AF6FE7C47FAE0DA7BA55940BDC5E4326C6`

**Result.** I found a lift relabeling error in the original symmetry argument. The revised version corrects it. I find no remaining obstruction to the claimed uniform estimate, using the classical and hopping inputs of the pinned note. The review is analytic with small finite checks. It is neither a formal verification nor a uniform-in-volume numerical diagonalization.

## Direct inputs and the symmetry correction

In the ordered Fock basis the bitwise complement conjugates $c_j$ to $(-1)^j c_j^\dagger$. The four distinct sites in the monomial have even sum modulo the even period. Reversal costs six interchanges. Thus complement sends
$$
 M_{i,m,t}=c_i^\dagger c_{i+m+t}^\dagger c_{i+t}c_{i+m}
 \quad\text{to}\quad
 M_{i,m,t}^\dagger=M_{i+m,-m,t}.
$$
Changing both lift signs and starting at $i+m+t$ reproduces $M_{i,m,t}$ itself. This is why the correction in Section 1 matters. The single-sign change leaves $A_m(t)$ and the level $|mt|$ invariant. A translation across the seam contributes $(-1)^{(N-1)n_{L-1}}$ on a state, giving a fixed sign for every term of a given displacement after conjugation. Both symmetries preserve the represented bounds and commute as conjugations. The revised definition of a symmetric sum makes clear that this refers to invariance only.

The pinned inputs needed are the block lower bound at length two, the extra length-four cost for non-dipoles with two bad bonds, and the strict $2b_2-d$ margin for four or more. The hopping level bounds suffice because a level $p$ needs size at most $C p$ and there are at most $4p$ shapes per site. These inputs support the stated separation and the small initial norms. The $p=2$ term interchanges $0110$ and $1001$. A dipole has a single pair of adjacent equal-bond defects at bond distance two, so such a move on it shifts both by two sites or reverses that shift. The two alternating words admit no such move.

## Centered fields, displacements and labels

The diagonal convention $W(0)=W(1)$ changes the quadratic form only by a constant in the fixed-number sector when expressed using a full double sum. Inward summation of the second differences using reflection controls $W(1)-W(2)$ independently of circumference. The direct second differences decay quadratically and their next differences have a summable first moment. The $m\ne0$ corrections are direct winding minus exchange, including $t=0$. Each unordered pair gets two orderings. Absolute convergence with distance weights follows from the Gaussian estimate in Section 2. I also derived the field estimates separately in [the probe lemma](../probes/lemma.md).

For $x_j=n_j-\Omega_a(n)_j$ and $b_j=n_j+n_{j+1}-1$, $x_j+x_{j+1}=b_j$. Consequently twice the field equals
$$
 \sum_j K(j-i)b_j+\sum_j [K(j-i)-K(j-1-i)]x_j .
$$
On translating the two field indices together the first sum costs $\|K\|_1 B$. The number of disagreements at each translated site in the second sum is bounded by the length of an arc from the anchor times $B$, giving (3). If the word changes by $\Delta$, the field changes by $\Pi_i(\Delta)$ plus
$$
 -\Delta_a(-1)^{i-a}\sum_j(-1)^jK(j).
$$
This last term is local to overlaps. The first equals the convolution of the retained stencil coefficients with $\partial_2 K$. Long-range interactions therefore require only a first moment of this latter kernel. Neither $\sum_j \rho(0,j)|K(j)|$ nor a diameter-squared weight is needed.

A legal product can retain the union, since the intermediate occupations in either coefficient are determined there. Impossible products can be discarded. Neighbors of every final changed site and all centers of retained stencils remain in the union even after cancellations. Matrix signs across the seam are local in the fixed-number sector by taking complementary parity strings. The canonical creation test fixes a unique orientation at a changed site and agreement on all neighboring sites. Interior toggled bonds keep their status, every boundary bond becomes bad, and a whole-ring complementary flip is ruled out by charge. In particular every such creation strictly increases $B$. Zero-displacement ordinary terms need complement pairing before scalar subtraction. For nonzero displacement, cancellation of a vacuum column kills the summed canonical contribution because the same matrix $C_\delta$ is used for every label. No equality of the inactive parts of the labels is required.

For (7), overlapping translates cost at most $|A||S|$ and their union weight is at most $F_A+F_S$. Disjoint commutators can survive through the field change alone, charged per retained stencil to $F_A+F_S+\rho(i,j+h)$. The relative translation average and the norm together contribute $L^{-2}$, as in the product of the bounds. Commutators are taken only with ordinary canonical creations, so there is no product of two field factors. Expanding the difference of the two quadratic energies and using the unchanged reference at the required input anchor gives (8), including its sign and the half factor for the displacement self-energy.

## Testing the strongest estimate (10)

Fix one prior history of weight $F_S e^{\alpha m_*}$ and current word $y=\Omega+\Delta$ outside the vacuum sector. Put $m=m_*$, $n=n_*$. Strip off $\|f\|_\infty$ from the next coefficient. The sum over translations of the part carrying $F_S$ is at most $C F_S F_A B(y)$ by the marked estimate. For overlaps the excess costs at most $C F_A |S||A|$ by the uniform bound on a single field. For disjoint sets an ordinary marked term vanishes because $y$ agrees with $\Omega$ on the new support. A field term there has anchor matching $\Omega$ exactly. With $d_j$ the prior stencil coefficients, its excess thus costs at most
$$
 \sum_{j\in S}|d_j|\sum_h (F_A+\rho(i+h,j))
             |(\partial_2 K)(j-i-h)| \ \le\ C m F_A.
$$
The weight inequality applies separately for every $j$, including when $\Delta$ cancels locally. This last bound is uniform even for a history with a large empty arc or many repeated stencils. As $F_S\ge m\ge |S|$, $n\ge |A|$ and $B(y)\ge1$, the three costs give exactly (10).

The inverse has the order $D^{-1}\sum_j(-P^\perp R P^\perp D^{-1})^j$. A step is therefore paid by the diagonal at the **incoming** word, which cancels the $B(y)$ above. The factor $e^{\alpha n}$ composes exactly, and averaging the translate supplies the factor $L^{-1}$ of the norm of $R$. The terminal inverse costs a constant. The two initial columns have total weighted cost at most $2 L\|V\|_\alpha$. Converting each retained terminal path to a canonical creation divides the sum by $L$ in the representation norm. No path retained by $P^\perp$ ends at a vacuum. Its nonzero net displacement specifies the initial orientation uniquely, so the second vacuum column receives no spurious amplitude. This proves the loss-free inverse estimate at the level of labeled paths.

## Convergence and gap

For a radius decrement $\sigma$, the first quarter yields $b=O(\delta/\sigma)$. Distributing the next half among $l$ brackets gives $(Clb/\sigma)^l$ before dividing by $l!$. The residual bounds from $V,R,D$ are respectively $O(\delta b/\sigma)$, $O(\|R\|_{\alpha,1}b^2/\sigma^2)$ and $O(b^2/\sigma)$. The last quarter for the marked size factor is affordable because $\delta/\sigma^2$ stays small. Indeed $\delta_j\le2^{-6j}\delta_0$ implies the next upper bound $16C2^{-8j}\delta_0^2$. Marked increments and the individual creation norms thus sum absolutely at the limiting radius. Only fixed-volume convergence is needed for the scalar and the two inverse similarity products.

Centering annihilates scalars and canonical creations on the dipole compression. The first commutator with $D+U$ also gives zero after centering because both vacuum and dipole sectors reduce $D+U$. The remaining first-order bracket carries the additional factor $O(r)$ and the nested remainder is summable at order $r^2$. The quotient by the invariant vacuum space is legitimate even with nonzero upper off-diagonal blocks. Relative column bounds separate the Gershgorin disks along the whole homotopy. On $Q$ the right factorization by $D-z$ yields the stated bound with $D$ on the left of the inverse. The two off-diagonal factors then cost $O(r)$ each with one inverse $D$ on the incoming $Q$ side.

The four charge offsets across the two backgrounds are distinct for the allowed periods. A signed cycle of length $N$ has simple roots, giving at most one dipole vector per joint sector. The rank count by contour continuation and the scalar Schur equation avoid any normality assumption on the quotient or any bound on its full eigenvector conditioning. Taking minima and multiplying by $g\kappa$ gives $g\kappa r^2=(g/\kappa)e^{-6\kappa^2}$.

## Finite cross-checks

I independently applied the four ordered creation/annihilation operators by occupied-prefix parity to every half-filled word, every anchor and the eight lift pairs $(1,2),(2,-1),(-1,-2),(-2,1),(1,3),(-3,-1),(L+2,3),(-L-1,2L+3)$. Checks included adjoint and complement signs, double reversal, seam translation, charge, level-two closure and the four dipole orbits.

| $L$ | Words | Trials | Legal transitions | Legal level-two transitions from dipoles |
|---|---:|---:|---:|---:|
| 12 | 924 | 88,704 | 6,720 | 96 |
| 14 | 3,432 | 384,384 | 28,224 | 112 |

All these checks passed. The separate centered-field tests covered 1,750 random integer-kernel cases on seven even periods, including winding stencils. They test the algebraic identities independently of any asymptotic kernel estimates.

---

# Independent second review of PC-91119

Reviewed 27 December 2026 UTC against [Issue 9874](https://github.com/OpenRSI-Foundation/physics-commons/issues/9874), [Zhang and Cui, Sections 4–9](https://github.com/DelicateNorman/dipole-gap/blob/e93c4ac478274581e89e40b2734f017c8857ff41/proof.md) and the submitted proof with SHA-256
`8eec3541a2be2d92112dc95e572827af6fe7c47fae0da7ba55940bdc5e4326c6`.

**Finding.** I find the all-volume estimate supported. I reconstructed the estimates from the problem and the two manuscripts before consulting any other assessment. The extensive factors cancel in the represented interaction bounds and the centered compression. The uncentered ground energy and the condition number of the similarities need no volume-independent bound.

## Diagonal, symmetries and canonical terms

The half-weight at the antipode in the block formula is essential. The $F_2=B/2$ lower bound, the strictly positive $2b_2-d$ margin and the length-four test for other $B=2$ words give a size-independent isolated band. The $m=0$ direct potential has periodized second derivative with main term $1/(\pi y^2)$ and remainder $O(\kappa^{-2}|y|^{-4})$ away from zero. Triangle averaging and one discrete difference give $O((1+\rho)^{-3})$ for the differenced main term. The absolute remainder is already summable with one distance factor. For diagonal exchange and winding, the extra Gaussian in $m$ controls $t=0$ as well. Choosing $W(0)=W(1)$ changes only the constant self-energy, and summing second differences from the antipode controls $W(1)-W(2)$. Thus (1) requires no first absolute moment of $K$ itself.

Complement in the occupation basis changes a single creation operator to $(-1)^j c_j$. The four indices sum to zero modulo two even after shifts across a seam. Reversing the four distinct operators has even parity, giving the adjoint with its proper sign. The one-step translation signs on an input and output cancel except for the occupation change at the seam. Translation therefore preserves coefficient suprema and carries each canonical creation to a signed canonical creation. Replacing a word by its complement also negates the centered field. The two averaging actions commute on operators at half filling.

For a nonzero charge-conserving displacement legal on an alternating input, any changed site fixes its orientation. The whole ring cannot change, since the other alternating word has charge differing by $L/2$. Agreement on changed sites and their neighbors makes every boundary bond of the changed set initially good and finally bad, and changing both or neither endpoint of a bond preserves its status. Hence canonical creations strictly increase $B$. In particular they have zero dipole and vacuum compressions. This construction depends only on displacement, so cancellation on both vacuum columns really does remove the combined creation operator even when labels differ.

## Translation factors and inverse

If two prototype terms are averaged separately over translations, their product in the norm has a factor $L^{-3}$ before summation over both shifts. Summing out the joint shift leaves $L^{-2}$ before the relative shift sum. This matches the product of the two original norms. Overlaps cost at most $|A||S|$ relative shifts and the union diameter is subadditive there. A change in the anchor reference also requires overlap. In the remaining commutator term the change in the field is the scalar $\Pi_i(\delta')$, with an absolutely summable first distance moment per stencil by (4). The commutator still has at most one field factor, since the generator is field-free. The diagonal difference (8) follows from $\delta^t W(n+\delta/2)$ and the stencil expansion. The energy on the alternating background costs at most one power of the size label because $K$ is summable and all occupations are bounded.

For the inverse in (9), the initial weighted sum over the two vacuum columns is bounded by $2L\|V\|_\alpha$. At a subsequent nonvacuum word, the portion of the union weight $F_S$ costs $C F_S F_A B$ per prototype before the average, apart from the coefficient. Indeed the local mismatch count is bounded by following a containing arc of length at most twice the diameter. The centered field estimate uses the centered bit identity in Section 2 to transfer one difference to $K$, hence requires only the first moment of $\partial K$. For intersecting sets the extra $F_A$ costs at most $n_* F_S$ translates. For disjoint sets, ordinary marked coefficients vanish and the anchor still sees the original vacuum. The extra contribution from a field is bounded by
$$
 \|f\|_\infty \sum_{j\in S}|d_j|
 \sum_h \big(F_A+\rho(j,i+h)\big)|\partial_2 K(j-i-h)|
 \le C\|f\|_\infty F_A F_S .
$$
Dividing by the current energy cancels $B$ and the shift average supplies $1/L$ in this step, yielding $C\|R\|_{\alpha,1}$. The projections only discard paths. The last inverse is bounded by the nonzero classical gap. Each path produces one canonical term with the old union and summed size, so the norm at output divides the initial factor $2L$ by $L$. This proves inversion without increasing the size exponent or requiring a second diameter moment.

## Iteration and spectral comparison

Writing $b=O(\delta/\sigma)$ as in Section 6, the factorial denominator in the similarity series absorbs the $l^l$ growth at the cost of a fixed base to power $l$. Terms from $D$ start with the controlled commutator. The remaining bounds are $O(\delta b/\sigma)$, $O(\|R\|_{\alpha,1}(b/\sigma)^2)$ and $O(b^2/\sigma)$, giving $O(\delta^2/\sigma^4)$ when $\|R\|_{\alpha,1}$ is small. The first-order braces leave scalar vacuum columns by charge and complement. The final radius loss for the new marked part is summable under the indicated $2^{-6j}$ bound. At fixed volume the total generator norm is finite even with the extra factor $L$, which suffices for invertibility of the limiting similarity.

After subtracting the exact common vacuum scalar, the difference of the centered dipole block from its original value receives no contribution from $[D+U,A_j]$, since $D+U$ reduces both low subspaces. The remaining linear commutator costs $O(r\delta_j/\sigma_j)$ and the higher terms cost $O(\delta_j^2/\sigma_j^4)$ by the centered compression estimate. Both series sum to $O(r^2)$. In the quotient, column disks of radii $CwD(n)$ stay separated uniformly, even at high diagonal values. On the high block the resolvent factorization controls $D Q(Q(D+R_\infty)Q-z)^{-1}$, in precisely the order needed for the $P_1 R_\infty Q D^{-1}$ estimate. Each coupling costs $O(r)$ since $U$ reduces the band. The four charges are distinct for $L\ge12$. Within each, two-step translation is a single signed cycle of length $L/2$, so each joint dipole eigenspace is one-dimensional. Counting by contour rank and bounding the scalar Schur action by its full column norm avoids a dimension-dependent change of norm. The final eigenvalues are real by similarity. Restoring $g\kappa r^2=(g/\kappa)e^{-6\kappa^2}$ gives the requested units.

**Finite diagnostic.** I independently enumerated all half-filled words for $L=12,14$ as bit sets. For each vacuum $\Omega$, I chose every distinct final word $w$ of the same charge. With $S=\Omega\mathbin{\triangle}w$ I tested every input agreeing with $\Omega$ on $S\cup(S+1)\cup(S-1)$, flipping $S$. There were respectively 150 and 490 canonical displacements over both vacua, with 486 and 2478 legal input tests. Every test strictly increased $B$. The 24 and 28 dipoles formed four charge classes, each a single two-step orbit. This diagnostic checks the combinatorial conventions. The uniform bounds above are analytic.
