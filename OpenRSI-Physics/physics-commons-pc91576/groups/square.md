# Six cyclic coordinates at exponent two

**Theorem.** Let $p,q$ be any primes, let $R=\mathbb Z/p^2\mathbb Z$ and $E=\{1,\ldots,6\}$. For any submodule $C\le R^6$ write
$$
                     h(S)=\log_p|\operatorname{pr}_S C|
                           \qquad (S\subseteq E).
$$
There exists a finite extension $K/\mathbb F_q$ and a linear code in $(K^2)^6$ whose projection to every $S$ has dimension $h(S)$ over $K$. The code over $R$ need not be free.

Consequently every CSS entropy vector from one cyclic $p^2$ coordinate per system, **including the purifier**, occurs up to a constant factor over any prime dimension. This gives an inclusion for a subclass in [PC-91576](https://github.com/OpenRSI-Foundation/physics-commons/issues/15743). It also treats the connectivity functions of any six cyclic subgroups of an abelian group of exponent dividing $p^2$. Only the number of generators in this statement is restricted, not the ambient abelian group.

We use [Song and Cao, arXiv:2610.18905v2](https://arxiv.org/abs/2610.18905v2), Proposition 2 and its proof, for the following correspondence. The entropy vector of the uniform code state is the connectivity function
$$
               \lambda_h(S)=h(S)+h(E\setminus S)-h(E)
$$
times $\log_2 p$. A character of an abelian group restricted to the six chosen generators gives the six coordinates of a code over $R$. The full character group gives projection sizes equal to the orders of the generated subgroups by finite character duality. In the other direction use restriction of scalars on the constructed $K$ code, giving $[K:\mathbb F_q]\log_2 q$ times $\lambda_h$. The proof below addresses the simultaneous transfer of projection sizes. It does not address arbitrary numbers of coordinates per party, as required for equality of the unrestricted cones.

## 1. Elementary facts about six columns

Two indexed matrices have the same matroid here if the ranks of **all** corresponding column sets agree. We will use the following facts.

1. A represented matroid on at most six columns can be represented over the algebraic closure of any finite field.
2. For a full row rank matrix $A$ over $\mathbb F_p$ on at most six columns one can lift its entries to a matrix $\widehat A$ over $R$ so that every zero maximal minor stays zero. Consequently every column subset spans a direct summand of the free ambient module with the prescribed reduction rank.

Here and below only finitely many entries in an algebraic closure are used, hence they all belong to a common finite extension. To prove the facts, ranks at most two require just choosing distinct projective directions and respecting loops and parallel columns. For rank three discard zeros and parallel repetitions and place the projective points in order. A new point can be required to lie on at most two distinct lines through pairs of old points, since these lines use disjoint old pairs and there are at most five old points. With no line or one line, avoid the finitely many unwanted incidences over an infinite field. With two required lines take their intersection. It cannot be an old point by the already fixed collinearities. Any third old-pair line through that intersection would need two further old points, since a line sharing an old point with a required line could meet it only there. This is impossible. For lifting a given configuration use representatives with the required reductions. On one required line lift the two coefficients in the linear combination of its defining vectors. On two lines take the cross product of their line covectors, and multiply by a unit to obtain the specified reduction. The cross product has nonzero reduction because the two reduced lines are distinct. Reinsert any parallel elements with matching scalars. All required dependent triples remain dependent and nonzero reduced minors are units.

For higher rank take the orthogonal complement of the row space and use ranks at most two. Complementary maximal minors agree up to sign and a common unit by writing a generator as $[I\ A']$ and a dual generator as $[-A'^t\ I]$, with column permutations as needed. This works over $R$ as well, and an invertible change of row basis recovers the prescribed reduction. Finally extend a maximal independent set of the chosen columns modulo $p$ to an ambient column basis using the full matrix. Cramer's rule gives zero coefficients at all added basis positions for the other chosen columns, proving the direct summand claim.

## 2. A two-level presentation

Let $M$ be the reduction of $C$ modulo $p$, and let $N=\{x\in\mathbb F_p^6:p\tilde x\in C\}$, with $\tilde x$ any lift. Write $r=\dim M$, $m=\dim N$. Then $M\subseteq N$. Use the same letters for generator matrices when specifying column ranks, and choose a basis of $N$ extending one of $M$,
$$
                M=A,\qquad N=\begin{pmatrix} A\\ B\end{pmatrix}.
$$
A generating matrix of $C$ has rows
$$
             \begin{pmatrix}\widehat A+pD\\pB\end{pmatrix},
$$
where $D$ is an $r$ by $6$ residue matrix and $\widehat A$ is as in §1. Indeed choose any lifts in $C$ of the basis of $M$, then the remaining kernel of reduction is $pN$ and the rows $pA$ are already generated.

Write $r_M(S), r_N(S)$ for the respective column ranks. Define $W_S\le\mathbb F_p^6$ as the relations among columns of $N$ supported on $S$, and $X_S$ as the span of $A$ columns in $S$. Then
$$
    h(S)=r_M(S)+r_N(S)+\delta(S),
    \qquad
    \delta(S)=\dim\big((D W_S+ X_S)/X_S\big).                  \tag{1}
$$
To check (1), column and row images over $R$ have the same order by diagonal reduction over the principal ideal ring. For the column map on $S$, reduce the top rows modulo $p$ and read the bottom rows after division by $p$. This gives image of size $p^{r_N(S)}$. Above zero, a lifted relation has coefficient vector $x$ reducing to an element of $W_S$. Its top part $\widehat A x$ lies in $pX_S$ by the direct summand assertion in §1. All of $pX_S$ is obtained by varying $x$ by multiples of $p$. The remaining term is $pD\bar x$. This proves the formula.

For arbitrary matrices $A,B,D$ over a field the right side of (1) is also the rank of the corresponding pairs of columns of
$$
             \begin{pmatrix}
                         A & 0\\ B & 0\\ D & A
              \end{pmatrix}.                                  \tag{2}
$$
This follows by first projecting onto the top two row blocks. In particular for $q=p$ the theorem already follows. For an arbitrary $q$ we aim to reproduce the ranks in (1) over $k=\overline{\mathbb F}_q$. We may change all three matrices. If $\delta$ vanishes identically, just realize $M$ and $N$ separately by §1 and take their direct sum.

The orthogonal code $C^\perp$ has projection profile
$$
             h^\perp(S)=2|S|-h(E)+h(E\setminus S).
$$
Indeed the annihilator of its projection on $S$ consists of codewords of $C$ supported on $S$. The same formula holds for pairs of field columns, so a transfer for the dual suffices. Its two ranks are $(6-m,6-r)$, either by diagonal form with $r$ unit factors and $m-r$ factors $p$, or by annihilators. When $m=r$, the code is free and this case is treated in the companion proof on free codes. For $r=0$ we have $\delta=0$. In all remaining cases we may assume
$$
          r=1,\quad\text{or}\quad (r,m)=(2,3),(2,4)          \tag{3}
$$
after passing to the dual if needed. Index sets and column directions used below always retain their labels.

## 3. One-dimensional first level

Let $r=1$ and $L$ be the indices of zero columns of $A$. Only subsets of $L$ can have a correction. The span of $N_L$ contains no column of $N$ outside $L$ because the first row is $A$. Thus in any representation of $N$ we can choose a linear functional vanishing on precisely the columns of $L$, by avoiding finitely many proper subspaces. Use it as the first row.

For $S\subseteq L$ the extra term is the rank increase upon adding the row $D$ to $N_S$. If the relation space $W_L$ has dimension at most two, this behavior can be reproduced in any realization of $N$. Indeed the dimensions of all $W_S$ are determined by $N$, and coincidences among their one-dimensional members are determined by $W_S\cap W_T=W_{S\cap T}$. Choose a functional on $W_L$ having the original vanishing pattern on these subspaces. In dimension two a nonzero functional kills just one line, which can be prescribed if marked and chosen generically otherwise. Extend the functional to a row on all columns.

Otherwise consider the matrix consisting of $N_L$ with $D_L$ appended as a row, together with one additional column having only a final $1$. It has at most six columns. Realize it by §1 over $k$, and quotient by that extra column to obtain a realization of $N_L$. The appended coordinate before quotient gives the desired rank increases. If $|L|=5$, the single outside column is independent of $N_L$, so this realization extends to $N$. If $|L|\le4$, the assumption $\dim W_L\ge3$ implies $\operatorname{rank}N_L\le1$. All such representations agree up to ambient basis and individual nonzero column scalings, so the realization fits any realization of $N$. These scalings also apply to the appended row. This completes the first case.

## 4. Two two-dimensional levels facing each other

Let $(r,m)=(2,4)$. Let $Y$ have two rows forming a basis of $\ker N$ as row vectors, and write $x_i,y_i$ for the columns of $A,Y$. Thus
$$
                  \sum_i x_i y_i^t=0.
$$
The ranks of $N$ are determined by the matroid of $Y$ by ordinary duality. Put $Y_J=\operatorname{span}_{j\in J} y_j$ in this section. With $T=DY^t$, the correction is the rank of the map
$$
           (Y_{E\setminus S})^\perp
              \xrightarrow{\,T\,} k^2 \longrightarrow k^2/X_S,       \tag{4}
$$
using the original field first. This follows from writing relation vectors as $Y^t u$. Any $T$ can be implemented by $D$.

Assume some correction is positive. For such an $S$, $\dim X_S\le1$ and $\dim Y_{E\setminus S}\le1$. Hence there are lines $x_*,y_*$ such that each nonzero tensor $x_i\otimes y_i$ belongs to one of the two planes
$$
                x_*\otimes k^2,\qquad k^2\otimes y_*.
$$
Here a line may be chosen arbitrarily when the corresponding span is zero. Keep the patterns of zero columns and of coincident directions on each of the two projective lines, including these auxiliary directions. We can choose directions over $k$ and a matrix $T$ so that (4) has exactly the same rank for every $S$. For invertible $T$, the only further data are coincidences of an $x$ direction with the image under $y\mapsto T(y^\perp)$ of a $y$ direction. Choose any invertible $T$ and assign distinct directions to the distinct classes on the common projective line after this identification. For rank one the further data are coincidences with the image line and with the direction whose annihilator is the kernel. Preserve these separately. Rank zero is immediate.

The matroid of the six tensors is unchanged. Within either plane only zeros and coincident directions matter. The planes intersect in the line $x_*\otimes y_*$, and whether a selected span in either plane contains this line is also determined by those data. The original sum relation has all coefficients nonzero, so each tensor belongs to the span of all the others. Over $k$ the new relation space consequently has no identically zero coordinate. It contains a relation with all coefficients nonzero by finite avoidance. Absorb these coefficients by rescaling the $x_i$. Now $AY^t=0$. Complete the rows of $A$ to a basis of the annihilator of the rows of $Y$ to obtain $N$, and choose $D$ realizing $T$. This proves the case.

## 5. A small affine interpolation lemma

We use the following elementary observation in the final case. Suppose we have at most $s$ labelled affine points $(b_j,z_j)$ in a plane, and $l$ distinct marked finite slopes with $s+l\le5$. We are given new first coordinates over an infinite field with exactly the same equality pattern, and new distinct marked finite slopes, in correspondence with the original ones. One can choose the new second coordinates to preserve all coincidences, all collinear triples, and all pair incidences with the marked slopes. Verticality is already specified.

Discard coincident points and reinsert them afterwards. For one or two points choose the slope when needed and otherwise avoid the marked slopes. If $s=3$, a collinear triple can be placed on the required line, including a vertical line when necessary. For a noncollinear triple, at most two edges can have prescribed finite slopes since these must be distinct. If two do, fit them successively at their common vertex. The distinct slopes ensure noncollinearity and no third finite edge can repeat either of them. If at most one does, the remaining height is free, so avoid coincidences, undesired slopes and collinearity. Vertical edges cause no difficulty since their two heights can be required to differ.

For $s=4$ and one marked slope, use a shear in each field making that slope horizontal. We must respect the horizontal classes. With no horizontal pair we may first realize the collinearities by the unmarked argument below, then shear generically to avoid a horizontal edge. With a horizontal pair and an oblique collinear triple, that triple uses three different horizontal classes. Put it on any line of nonzero finite slope. The fourth point is at the height of one of the three and at a different first coordinate from that partner, so it cannot lie on the oblique line. All triples involving it and two of the original three are therefore noncollinear. Without an oblique triple choose distinct generic heights for the horizontal classes. Each unintended oblique collinearity involving three distinct first coordinates and three different classes imposes a nontrivial linear equation. Triples with repeated first coordinates or heights are already decided.

Finally suppose no slope is marked and $s\le5$. For each nonvertical line bearing at least three points the first coordinates on it are distinct. If one line contains four or more points, place them on that line and choose the remaining point off it. If there are two different nonvertical triples, they must share one point and use all five points. Place them on two distinct nonvertical lines through that point. Every other triple contains two points on one of the lines, so no further collinear triple is introduced. There cannot be three distinct such lines on five points with three points on each, by pairwise intersections of size at most one. With only one such triple place it first, then choose the other heights generically. Without one choose all heights generically. This proves the lemma.

## 6. A plane projected from a point

Let $(r,m)=(2,3)$ and use homogeneous columns
$$
            N_j=(x_j,b_j),\qquad x_j\in k^2,\quad b_j\in k .
$$
Again the data are first taken over the original field. Let $L$ consist of the indices with $x_j=0$. Partition the others into groups $I$ by the distinct directions of $x_j$, and let $d\ge2$ be the number of groups. By simultaneous rescaling of columns in $A,B,D$, write $x_j=x_I$ throughout $I$ and normalize every nonzero $b_j$ on $L$ to one. Write $c_j$ for the column of $D$. In this notation only subsets of $L$ or of $L\cup I$ for a single $I$ can have positive correction.

### Realizing the projection

First realize $N$ and the projection center $O=(0,0,1)$ together over $k$. If there are at most five distinct nonzero projective points among the columns of $N$, apply §1 including $O$. This covers $L\ne\varnothing$. Otherwise there are six distinct points and $L$ is empty. A positive correction now needs at least three points on one of the lines through $O$, since it needs a column dependence in a group. If no correction is positive we already finished in §2. Realize the six points alone. There are at most two groups with at least two points. If there is only one, choose $O$ on that line avoiding marked points and unintended incidences. This is possible since any pair from other groups determines a different line. If there are two, use the intersection of their lines. It is not a marked point and there is at most one remaining point. Such a remaining point cannot lie on either line by the original matroid. Thus all required direction classes are preserved. Choosing coordinates at the center now gives the new $x_I,b_j$ with the stated normalizations.

### Realizing the data on $L$

Choose $c_j$ on $L$ so as to preserve the matroid of the following list in three dimensions,
$$
               (c_j,b_j)\quad (j\in L),\qquad (x_I,0)\quad
                                    \text{for every group }I.       \tag{5}
$$
For $d\le3$ use §1 on at most six columns and then identify the line at infinity and the two or three specified directions by a projective change of coordinates. Indeed a projective line admits arbitrary identifications of ordered pairs or triples of distinct points, and the transformation extends to the plane. Rescale the columns at finite points to last coordinate one. For $d\ge4$ there are at most two columns on $L$. Additional points at infinity are chosen with the right coincidences. For two finite points choose them coincident if prescribed, otherwise choose their difference in the required marked direction or in an unmarked direction. For one finite point its location is immaterial. Zero columns remain zero. These choices preserve (5). For $S\subseteq L$ the correction equals the rank of the columns $(c_j,b_j)$ on $S$ minus the rank of the row $b$ there, so it is now fixed.

### Completing each group

Fix $I$ and a nonzero linear form $\ell$ on the first plane with kernel the line of $x_I$. Use the old and new forms in their respective fields. For $S\subseteq L\cup I$ meeting $I$, $\delta(S)$ is exactly the increase in rank from adding the row $\ell(c_j)$ to the columns of $N$ in $S$. Equivalently keep the ranks of all sublists of
$$
      (1,b_j,\ell(c_j))\quad (j\in I),\qquad
      (0,b_j,\ell(c_j))\quad (j\in L).                             \tag{6}
$$
The original ranks before adding the row are already fixed. The columns on $L$ in (6) are points at infinity or zero. Their coincidences, zero pattern and vertical direction are fixed by (5), because this is projection of (5) from $(x_I,0)$. The points on $I$ are affine with specified first coordinates $b_j$ whose equality pattern is fixed by $N$. The number of these points plus the number of distinct marked finite slopes at infinity is at most $|I|+|L|\le5$, as another nonempty group exists. The lemma of §5 supplies the desired heights. Choose any $c_j$ giving those heights under $\ell$. Different groups use disjoint new columns, so all choices can be made simultaneously. This preserves the ranks in (6), completing (1) and the proof.
