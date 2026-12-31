# A length-eleven obstruction for finite-field CSS witnesses

This extends the total-rank-four result of [the accompanying proof](proof.md). Keep the six labels including the purifier and write $r(A)$ for the dimension of the sum of the selected subspaces.

**Theorem.** If $r(E)=5$ and $\sum_i r(\{i\})\le 11$, the rank function has a representation over every infinite field. Consequently a finite-field CSS code state on at most eleven sites, grouped in any way among the six labels, gives a vector in every $C_d$ from [PC-91576](https://github.com/OpenRSI-Foundation/physics-commons/issues/15743). The comparison allows a change of field and a common positive scaling of entropies.

The conclusion concerns the length of a finite-field generator matrix for a code state, with one site per field coordinate. It gives no classification of arbitrary non-CSS stabilizer states on eleven sites.

## 1. Passing from dimension five to four

Use the omission and restoration rule of proof.md §1 for zeros, duplicates, ambient spaces and hyperplanes. There remain $n\le6$ distinct elements of vector dimensions one to three in a five-dimensional ambient space. Points and lines have vector dimensions one and two. Sums of singleton dimensions only decrease under omission.

Suppose a hyperplane $H$ contains all but $m\le3$ of the remaining elements. As in proof.md §2, for the exterior elements keep inside $H$ the data
$$
 A_i=U_i\cap H,\qquad
 U_i=A_i+\langle e+b_i\rangle,\qquad
 D_{ij}=A_i+A_j+\langle b_i-b_j\rangle
$$
with $e$ fixed outside $H$ and $b_i\in H$. The reconstruction from ranks in §2 works in all dimensions when $m\le3$. The only question is whether the internal elements, $A_i$ and $D_{ij}$ are transferable inside $H$, now of vector dimension four.

Here each $A_i$ has dimension at most two. In counting the necessary data one can omit any $D_{ij}=A_i+A_j$, since adjoining a sum of existing subspaces preserves rank transfer. One can also omit hyperplanes of $H$ by the restoration rule. More precisely one first restores hyperplanes using only the necessary smaller elements and then forms all the prescribed sums. Zero and duplicate labels need no extra places. A pair contributes an extra point or line only in the following situations.

- Both $A_i,A_j$ vanish.
- Exactly one vanishes and the other is a point.
- The two are the same point.

Indeed an extra element must have dimension at most two and strictly exceed $A_i+A_j$.

For $m\le2$, the exterior data need at most $m$ places. If $m=3$, with $z$ zero directions, the number of places is at most four. For $z=3$ there are only the three pairs, and for $z=2$ there is in addition at most one nonzero direction. For $z=1$ with two distinct nonzero directions there are at most two extra pairs, and with two identical ones at most three. For $z=0$, distinct directions need three places and a single repetition needs at most two plus one extra pair. The only way to need four places for $z=0$ is a common point $A$ and three distinct extra lines through it.

It follows immediately from the rank-four theorem that transfer is possible if $n\le5$ or $m\le2$. It is also possible for $n=6,m=3,z=0$. To handle its one exceptional count, the three extra lines and $A$ belong to a projective plane in $H$: their span lies in
$$
 A+\langle b_1-b_2,b_2-b_3\rangle,
$$
of dimension at most three. Choose such a plane. Among the at most seven retained elements there are at most three exterior to that plane, and at least three internal lines. Apply the plane construction of proof.md §2 again. The number of distinct points on the resulting plane list is at most four, since each exterior element contributes at most one point on average by the counting argument of §2 and the three internal lines contribute none. Thus the plane lemma of §1 applies. The differences can be reconstructed at both levels.

## 2. Choosing the hyperplane

For $n\le4$ one element fits into a hyperplane and leaves at most three exterior. The empty case is immediate. For $n=5$ at least two elements have dimension at most two, since $1+4\cdot3>11$. Choose a hyperplane containing them.

For $n=6$ there must be a point since $6\cdot2>11$. If there are at least four points, put four in $H$, giving $m\le2$. With exactly three put all three in $H$. With exactly two put both and one line in $H$, possible since there must be a line by the dimension budget. In the latter two cases there are no exterior points, so $z=0$.

With exactly one point $P$ all other elements are lines. If $P$ and two lines fit into a hyperplane, use it. Otherwise $P$ together with any two lines spans dimension five. The lines are then pairwise skew and $P$ belongs to none of their pairwise sums. Transfer the five lines by the $n=5$ case and restore the point generically off all the pairwise sums. This preserves all the ranks. The proof now covers every case.

## 3. Entropy consequence

For a generator matrix of length $L\le11$ and row rank $r$, one of $r,L-r$ is at most five. The orthogonal complement code has the same connectivity function by proof.md §4. Use the lower-rank presentation. Its sum of singleton ranks is at most $L$, regardless of redundant columns. Apply either the rank-four theorem or the theorem above. Expansion over prime fields and the cyclic-site embedding of proof.md §4 then give the claimed entropy consequence. Hence any field-code witness of dependence for this problem has length at least twelve.
