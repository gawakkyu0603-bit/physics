# Six labels at rank five and a bound using the single-label entropies

Yohtaro Soga (Independent researcher) · Supplement to [#16264](https://github.com/OpenRSI-Foundation/physics-commons/issues/16264) for [PC-91576, #15743](https://github.com/OpenRSI-Foundation/physics-commons/issues/15743)

## 1. Statement and inputs

Write $E$ for the six labels including the purifier, $r(S)$ for the dimension of the sum of subspaces with labels in $S$, and $L=\sum_i r(\{i\})$. Dimensions throughout are vector dimensions. Call dimensions one and two points and lines.

**Theorem.** If $r(E)=5$ and $L\le13$, the full rank function transfers to every infinite field, in any characteristic.

This increases the singleton budget in [length11.md](https://github.com/gawakkyu0603-bit/physics/blob/c806ac30b70f9b41d1a6ddfc361f2d16cba81560/OpenRSI-Physics/physics-commons-pc91576/field/length11.md) for rank five only. It does **not** settle length twelve at rank six. We use the rank-four theorem, plane lemma and cyclic-site embedding of [field/proof.md](https://github.com/gawakkyu0603-bit/physics/blob/c806ac30b70f9b41d1a6ddfc361f2d16cba81560/OpenRSI-Physics/physics-commons-pc91576/field/proof.md). Arrangements of smaller rank may be embedded into a prescribed ambient space.

## 2. Reduction and the cases with points

Omit zeros, duplicates, ambient spaces and hyperplanes, keeping the ambient dimension fixed at five. To restore a hyperplane, take a generic hyperplane containing the span of all retained elements originally inside it. Every element originally outside it can still be kept outside by its rank with that span. Distinct hyperplanes span the ambient space, and if a required span already determines a hyperplane, distinctness follows from the original ranks. Thus these omissions preserve transfer.

Here is the precise input from §1 of length11.md. With $n\le6$ remaining distinct elements of dimensions one to three, a hyperplane containing all but $m\le3$ works provided $n\le5$, or $m\le2$, or none of the exterior elements is a point. Indeed for $U_i=A_i+\langle e+b_i\rangle$ exterior to $H$, with $A_i\subset H$, $b_i\in H$ and common $e\notin H$, keep
$$
 A_i,\qquad D_{ij}=A_i+A_j+\langle b_i-b_j\rangle
$$
inside $H$ along with the internal elements. Ranks of sums using exterior labels are one plus the internal rank obtained by including their directions and all their pair spaces. For three exterior elements the space of cycles of differences summing to zero in the three $D$ spaces projects onto each $D_{ij}$, since $D_{ij}\subseteq D_{jk}+D_{ki}$. This inclusion transfers by ranks. For each strict extension avoid $A_i+A_j$ in that coordinate. Finitely many proper linear subspaces cannot cover the cycle space over an infinite field. Integrating the differences gives the $b_i$, with the two-label case immediate.

For clarity, omit prescribed sums and restore hyperplanes before forming the sums. The exterior data need at most two places for two exterior elements, at most four for three. A strict extra space of dimension at most two needs two zero directions, one zero and a point, or two equal points. With no exterior point, the only four-place exception is three equal point directions with three distinct extra lines. These lines and that point are contained in a three-space by the cycle identity. Reduce inside $H$ once more using this three-space: at most three elements are exterior, each contributing on average at most one point (nonzero directions of lines, or pair differences of exterior points). The three internal lines consume no point slots, so at most four points are needed among the resulting plane data. The plane lemma and difference reconstruction apply. In all other allowed cases there are at most six places in $H$, within the rank-four result.

For $n\le4$ put one element in $H$ if the list is nonempty. For $n=5$, a point fits with any other element, and without a point there must be at least two lines since $2+4\cdot3>13$. For $n=6$ put four points in $H$ if available, otherwise all three if there are three. With two points put both and one line there, possible since $2+4\cdot3>13$.

With a unique point $P$, use any hyperplane containing it and two other elements. If none exists, every pair of the other elements spans the ambient space upon adjoining $P$. Thus no proper sum of two or more others contains $P$. If at most one individual element contains it, transfer the five others as above. If one was required to contain $P$, choose the new point generically in that element, otherwise in the ambient space. The required avoidances are possible because containment of the entire choice space in any forbidden sum is ruled out by the ranks of the five others.
If two elements contain $P$, their sum must have dimension five. Hence both have dimension three and their intersection is $P$. The budget forces the other three elements to be lines, none containing $P$. Modulo $P$ we now have five two-spaces in dimension four, any two complementary. Over the target choose five such spaces, for example the graphs of five different scalar multiples of the identity on a two-space. Take the full preimages of the first two in the direct sum of the quotient with $P$. Lift the last three by graphs of functionals into $P$. Any pair involving a three-space among these five elements spans dimension five, as does every pair after adjoining $P$. Two lines alone span four. The remaining choice is the rank of the three lines, either four or five. Use zero lifts on the first two lines, then a zero or nonzero functional on the third, respectively. This realizes both cases and finishes the reduction with points.

## 3. Matching blocks

It remains to treat six lines or five lines and one three-space $T$. If any three elements lie in a hyperplane use §2. Hence suppose every triple spans the ambient five-space $V$. The graph joining two lines when they meet in a point is a matching: a line meeting two others gives a triple of rank at most four. Make each edge a block of two distinct lines spanning a three-space $K$, and each isolated line a singleton block.

Without $T$, choose separate generic invertible linear maps on $V$ for the blocks. For any selection take its span within each block first. The resulting spaces attain the smaller of five and the sum of their dimensions simultaneously for all selections, by the nonvanishing of finitely many minors. This realizes the prescribed pairs and triples.

With $T$, at most one line can be contained in $T$. If present, it is isolated and every other line misses $T$ by the triple condition. For an edge, $K+T=V$, hence $K\cap T$ is a point. Choose the two lines in $K$ through or off that point according to their recorded intersections with $T$. Each of the four choices is possible with distinct lines. For a singleton choose its required dimension of intersection with $T$.

**Generic position fixing $T$.** Act independently on the blocks by generic elements of the stabilizer of $T$. For any fixed selection, write $d_j$ for the dimension of its span in block $j$ and $q_j$ for the dimension of that span projected to $V/T$. The attained rank is
$$
 \min\left(\sum_j d_j,\ 3+\min(2,\sum_j q_j)\right).                  \tag{1}
$$
Indeed the stabilizer is transitive on subspaces with given $d_j,q_j$, by bases adapted to $T$. Choose the $q_j$ projected vectors per block independently within each block and jointly of rank $Q=\min(2,\sum q_j)$. Choose $\sum(d_j-q_j)$ vectors in $T$ in general position, independently within each block. The lifts of the projected vectors have arbitrary components in $T$. Thus their components on a basis of the kernel of the concatenated projection can be prescribed at will by extension of a linear map. The resulting dimension in $T$ is $\min(3,\sum d_j-Q)$. This proves (1) separately for any selection. To impose the ranks simultaneously multiply one attainable minor per condition, including the projected ranks, and the diagonal block determinants in the block triangular stabilizer coordinates. This is a nonzero polynomial on affine space over the target field, so there is a simultaneous choice.

Two lines in distinct blocks have total projected dimension before summation at least one, hence rank four by (1). Any three lines from distinct blocks have projected dimensions adding to at least two. A whole edge already projects onto $V/T$. Therefore triples of lines have rank five. With $T$ and two lines from different blocks, their projected dimensions add to at least two, even if one is contained in $T$, since then the other projects onto $V/T$. They span the quotient generically. Pairs with $T$ and the edge triples with $T$ hold by construction. These exhaust the rank conditions since every larger set contains a triple. This proves the theorem.

## 4. An effective budget

For six subgroups $U_i$ generating a finite abelian $p$-group, put $h(S)=\log_p|\sum_{i\in S} U_i|$, $L=\sum h(\{i\})$, $\lambda(S)=h(S)+h(E\setminus S)-h(E)$. Define
$$
 N=\sum_i\lambda(\{i\}),\qquad R=L-h(E).
$$
**Corollary.** If $N\le13$ and $\min(R,N-R)\le5$, then $\lambda$ belongs, up to normalization, to every cyclic-qudit cone in the question. There is no bound on $L$ in this statement.

Use the character construction in [groups/digits.md §3](https://github.com/gawakkyu0603-bit/physics/blob/c806ac30b70f9b41d1a6ddfc361f2d16cba81560/OpenRSI-Physics/physics-commons-pc91576/groups/digits.md). The dual subgroup profile $h'(S)=\sum_{i\in S}h(\{i\})-h(E)+h(E\setminus S)$ has total rank $R$, individual lengths $\lambda(\{i\})$ and unchanged connectivity. Its actual singleton sum is $N$, so the same-prime representation theorem of that note applies to $h'$ even if the original sum was large. Take a field generator matrix on exactly $N$ columns using bases of these subspaces. Its row code and orthogonal complement give ranks $R$ and $N-R$ with equal connectivity. Transfer the smaller rank using the theorem above or the rank-four theorem, then use finite descent and the cyclic embedding in field/proof.md §4. The same argument for field arrangements uses field duality directly with no subgroup step.

In particular a separating profile of this type with $N\le13$ must have $(N,R)=(12,6),(13,6)$ or $(13,7)$. For example twelve distinct Vandermonde columns of height five over a field with at least twelve elements, grouped by twos, give $N=12$ and $R=7$. This illustrates the increased rank-five range. Adding disjoint private coordinates to individual labels raises $L$ without changing this test. This argument gives neither a separating example nor a classification of general stabilizer states.
