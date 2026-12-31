# Six subspaces of total rank at most four in arbitrary characteristic

This note concerns [PC-91576](https://github.com/OpenRSI-Foundation/physics-commons/issues/15743). The six labels include the purifier. For an arrangement $U_1,\dots,U_6$ of vector subspaces over a field put
$$
 r(A)=\dim\sum_{i\in A}U_i,\qquad E=\{1,\dots,6\},\qquad
 \lambda_r(A)=r(A)+r(E\setminus A)-r(E).
$$

**Theorem.** If $r(E)\le4$, the same rank function $r$ has a representation over every infinite field. In particular for every prime $p$ there is a finite extension of $\mathbb F_p$ over which it is representable, with no change in ranks.

**Consequence.** Put $N=\sum_i r(\{i\})$. If $\min(r(E),N-r(E))\le4$, then $\lambda_r$ belongs to every cyclic-qudit cone $C_d$. In particular, the entropy ray of any finite-field CSS code state of length at most nine, partitioned among the six labels, belongs to every $C_d$. Grouping any two sites of the seven-site Fano or non-Fano construction cannot separate the cones.

[Song and Cao](https://arxiv.org/abs/2610.18905) relate the entropy problem to linear or subgroup ranks on one additional label. Their six-party separation uses seven labels, and they leave the five-party comparison open. [Dougherty](https://doi.org/10.1109/ISIT.2014.6875348) studies six-variable rank inequalities computationally. The result here is an explicit low-total-rank obstruction to a characteristic-dependent witness. It gives no bound on the total rank needed to generate the whole cone. In particular it leaves the question about arbitrary stabilizer states open.

## 1. Reductions and the projective plane

Use projective terminology. A point, a line and a plane are vector subspaces of dimensions one, two and three. Work over the chosen infinite target field. A generic choice below avoids finitely many proper algebraic conditions on an affine space or a product of projective spaces. Such choices exist over any infinite field by the nonvanishing of a product of nonzero polynomials on some affine chart.

In a fixed ambient dimension we can omit zeros, the ambient space, duplicate subspaces and all hyperplanes, restoring them after representing the smaller elements. Indeed a hyperplane has to contain precisely the previously contained smaller elements. Their sum has dimension at most the hyperplane dimension and contains none of the excluded elements, facts encoded by ranks. If the sum has codimension one the hyperplane is forced. Distinct forced hyperplanes stay distinct by the rank of their combined generating sets. Otherwise choose a generic hyperplane through the sum, avoiding containment of any excluded element and equality with any other already chosen or forced hyperplane. Two distinct hyperplanes span the ambient space, so no further ranks need checking.

In vector dimension three, any arrangement with at most six distinct points and arbitrarily many lines is transferable. By the preceding reduction it suffices to preserve collinearity among the points. Use induction, restoring a last point $P$ after at most five other points. The lines through $P$ determined by pairs of the others have disjoint sets of old points, so there are at most two. With zero or one prescribed line, a generic choice works. With two, their intersection is forced and is not an old point, since the old incidences were preserved. A third distinct line determined by old points must share an old point with at least one of the two, so cannot also pass through the new intersection. This proves the assertion, including repeated labels after restoration. Smaller ambient dimensions are immediate.

## 2. A plane containing three elements

Work in vector dimension four. After §1 only distinct points and lines remain. Suppose a projective plane $H$ contains all but at most three of these subspaces. Choose a vector $e$ outside $H$. For each exterior element write
$$
 U_i=A_i+\langle e+b_i\rangle,\quad A_i=U_i\cap H,\quad b_i\in H,
 \qquad D_{ij}=A_i+A_j+\langle b_i-b_j\rangle.
$$
Here $\dim A_i\le1$. Keep the internal elements and the subspaces $A_i,D_{ij}$ inside $H$. This list determines the original ranks. For a nonempty set of exterior indices $I$, the sum of their subspaces meets $H$ in
$$
 \sum_{i\in I}A_i+\sum_{\{i,j\}\subseteq I}D_{ij}.
$$
Add the selected internal elements to this expression and add one to the resulting rank for the exterior coordinate.

The list in $H$ has at most six distinct points. If $m\le3$ elements are exterior and $z$ of them have $A_i=0$, the nonzero $A_i$ add at most $m-z$ points. A $D_{ij}$ that is a new point must have $A_i=A_j=0$, so there are at most $\binom z2\le z$ such points. Section 1 therefore transfers the whole list with all its ranks.

It remains to choose consistent differences in the target. For each pair set $C_{ij}=A_i+A_j$. The transferred $D_{ij}$ still contains $C_{ij}$ with codimension at most one in $D_{ij}$. For two exterior elements choose a difference in $D_{ij}$ outside $C_{ij}$ when the latter is proper. For three exterior elements consider
$$
 \{(x_{12},x_{23},x_{31})\in D_{12}\oplus D_{23}\oplus D_{31}:
                       x_{12}+x_{23}+x_{31}=0\}.
$$
Each coordinate projection is onto its $D_{ij}$. Indeed $D_{12}\subseteq D_{23}+D_{31}$ and its cyclic variants hold in the original arrangement by the difference identity, and survive by preservation of ranks. Thus a generic tuple avoids $C_{ij}$ in each coordinate where this is required. It is a tuple of differences $x_{ij}=b_i-b_j$ because its sum is zero. With at most one exterior element there are no differences to impose. The formula for $U_i$ now reconstructs the arrangement.

## 3. No plane contains three elements

There are at most two points. With two points neither lies on a listed line, since that line and the two points would be coplanar. With one point, it is either free or constrained to a single line skew to every other line. It can be restored generically after restoring the lines. A point constrained to a skew line avoids every plane generated by an intersecting pair of other lines, since a line contained in such a plane would meet them. Free points avoid the listed lines, all planes spanned by intersecting pairs, and each plane spanned by a line and a previously restored point. The cases with fewer than three elements are immediate. With the no-three-coplanar condition, all ranks of triples and larger sets are four.

For the lines, form the graph joining two lines if they meet. This graph together with the no-three-coplanar condition determines their ranks. A triangle must be concurrent, since three pairwise meeting lines that are not concurrent are coplanar. It follows that a line outside a maximal clique of size at least three meets at most one member. Meeting two would force it through their common point.

We reproduce the graph by induction, with no three lines coplanar. If a vertex has degree at most two, delete it and then restore it as follows.

- Degree zero or one allows a generic line or a generic line through a generic point of its sole neighbor, respectively.
- For two meeting neighbors, take a generic line through their intersection. No other line passes through it, since any other common neighbor would give a triangle, hence would already have met the deleted line in the source. Avoid planes spanned by intersecting pairs of previous lines.
- For two skew neighbors, join a generic point of one to a generic point of the other. No third line is forced to meet every such join. For a fixed point of the first line off the third, the joins sweep a plane through the second. A third line meeting every join would have to lie in this plane. Varying the first point forces it into the intersection of those planes, which is the second line itself. The new line cannot be coplanar with two previous lines since it meets just its two skew neighbors.

It remains to treat at most six vertices with minimum degree at least three. A triangle-free graph of this kind is $K_{3,3}$: the neighbors of any vertex are independent and each needs at least three vertices on the other side. This forces exactly three on each side and all cross edges. Use three lines of each ruling of the rank-one $2\times2$ matrices in projective three-space. Explicitly, take subspaces $u_i\otimes k^2$ and $k^2\otimes v_j$ for three distinct projective points in each copy of $k^2$, with $k$ the target field.

If there is a triangle, choose a maximal clique containing it. A complete graph is realized by lines through a common point with generic directions. Otherwise at least three vertices are outside the clique by the degree bound and the at-most-one-neighbor property. The graph must consist of two triangles and a perfect matching. Take basis vectors $P,Q,R,S$ in the target. Use the three lines joining $P$ to $R,S,R+S+Q$ and the three joining $Q$ to $R,S,R+S+P$, in those orders. Matched pairs lie in the three distinct planes through $PQ$ generated respectively by $R,S,R+S$. Lines from different planes can meet only on $PQ$. Each triangle spans the full four-dimensional space by construction, so no triple is coplanar. This exhausts the graph cases and proves the theorem. Applying it over the algebraic closure of a prime field uses only finitely many entries, hence only a finite extension.

## 4. Entropy and the dual rank

Choose a matrix $G$ of row rank $r(E)$ whose column blocks are bases for the $U_i$. Use these six coordinate blocks to group the $N$ sites. A generator matrix of the orthogonal complement of the row code has block ranks
$$
 r^\perp(A)=\sum_{i\in A}\dim U_i-r(E)+r(E\setminus A).
$$
Indeed the subcode of that complement vanishing on $A$ is the kernel of the complementary column submatrix. Thus $\lambda_{r^\perp}=\lambda_r$ and $r^\perp(E)=N-r(E)$. Apply the theorem to the smaller-rank presentation. For a length-$n$ code with possibly redundant columns the same argument uses the actual block sizes and $n$ in place of $N$.

For clarity, a finite-field CSS code state here is the uniform superposition over a linear code. For a code over $\mathbb F_{p^a}$, expanding each coordinate in a fixed $\mathbb F_p$ basis gives a linear code on prime-dimensional sites. The entropy across the cut $A$ is $a\log_2(p)\,\lambda_r(A)$. In fact the codewords supported entirely on either side span two disjoint subcodes of dimensions $r(E)-r(E\setminus A)$ and $r(E)-r(A)$. The cosets of their sum give mutually orthogonal product terms on both sides in the Schmidt decomposition, all of equal weight. Local translations and character phases preserve this entropy.

For a target $d$, choose any prime $p\mid d$ and apply the theorem in that characteristic. Write $k=d/p$. Embed each prime site by $|j\rangle\mapsto|kj\rangle$ inside a cyclic $d$-site. These basis states span the $+1$ eigenspace of $Z_d^p$, and $X_d^k,Z_d$ restrict there to the prime Pauli pair. The translated code shifts and dual-code phase checks commute in the full cyclic space, as their commutator exponents are multiples of $d$. Together with the local $Z_d^p$ checks their joint $+1$ eigenspace is one-dimensional. Hence this embedding preserves the entropies and is admissible also for composite $d$. Positive rescaling is allowed in $C_d$.

Consequently a finite-field presentation separating two of the cones by such a connectivity vector would require both total rank and complementary rank at least five. The participating dimensions are unbounded in the problem. The argument does not reduce arbitrary six-subspace arrangements to these low ranks.
