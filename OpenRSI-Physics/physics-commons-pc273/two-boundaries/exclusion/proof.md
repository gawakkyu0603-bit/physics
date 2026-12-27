# Excluding a fourth dimension by an adaptive cover

For the pair $A,B$ and distance $d_4$ of [the companion upper bound](../four/proof.md), we prove
$$
                d_4>0.2740396030.
$$
This is a strict bound on the first appearance of a four-dimensional code. It makes no claim that a three-dimensional code persists all the way to this radius.

We use the outer simplex and row argument of [Soga, §6](https://github.com/gawakkyu0603-bit/physics/blob/23bf92ab38243bfcd3414e054794942464011c52/OpenRSI-Physics/physics-commons-pc273/lifted-radius/expanded/lifted.pdf), which gave $0.27125$. [Zhang and Cui, #8491](https://github.com/OpenRSI-Foundation/physics-commons/issues/8491) verified $0.27126$ with the same data. We change the subdivision, use an adaptive second level of splits and recompute the row spaces and separating matrices. The new cover uses 47 leaves. We also bracket the loss of positivity for this particular finite certificate within $10^{-10}$.

## Four real parameters

Suppose $C,D$ differ from $A,B$ by at most $r$ in each operator norm and have a common correcting four-plane. On it write $\lambda$ for the four scalar compressions of $C^*C,D^*D,\Re(C^*D),\Im(C^*D)$, with Hermitian real and imaginary parts. The entries of the diagonal pair are encoded as real and imaginary parts in SITES in [check.py](check.py).

Each of the five rows $(a,b,c,d,s,t)$ in PLANES gives one constraint. Put
$$
 H=\begin{pmatrix}a&(c-id)/2\\(c+id)/2&b\end{pmatrix},\quad
 T_0=\operatorname{diag}(s,t),\quad
 a_j=(A_{jj},B_{jj})^T,\quad
 g_j=a_j^*\big[T_0(T_0-H)^{-1}T_0-T_0\big]a_j.
$$
We check $T_0\succ0$ and $T_0-H\succ0$. Then
$$
 (a,b,c,d)\lambda\le g_{(8)}+(s+t)r^2,
$$
where the scores are ordered increasingly. Indeed, choose a unit code vector $x$ supported on the eight smallest sites by $4+8>11$. On each output coordinate apply the square completion
$$
 z^* H z - (z-a_j x_j)^*T_0(z-a_j x_j)\le g_j|x_j|^2
$$
to $z=((Cx)_j,(Dx)_j)^T$, and sum. The cost of the perturbations is bounded by the norm hypotheses.

The normals sum to zero, every four are independent, and the right sides have positive sum. The nonnegative slacks therefore parametrize a simplex. Solving each four-row equality system gives its five vertices.

## Row restrictions

At a leaf choose subspaces $L_j\subset\mathbb C^4$ with dimension sum greater than 28. Four columns in the code span a matrix space of dimension 16. Requiring the transpose of row $j$ to belong to $L_j$ costs at most $44-\sum_j\dim L_j<16$ constraints. This leaves a nonzero matrix $X$ even if it lacks full column rank. Denote the transposed rows of $X,CX,DX$ by $p_j,u_j,v_j$ without conjugation.

For Hermitian four-by-four matrices $S,T,K_1,\ldots,K_4$, $S,T\succ0$, set
$$
 M=\begin{pmatrix}K_1&(K_3-iK_4)/2\\(K_3+iK_4)/2&K_2\end{pmatrix},
 \qquad K(\lambda)=\sum_a\lambda_aK_a.
$$
For $\alpha=A_{jj},\beta=B_{jj}$ use the form
$$
 \begin{aligned}
 F_j(p,u,v)={}&(u-\alpha p)^*S(u-\alpha p)+(v-\beta p)^*T(v-\beta p)\\
 &+p^*[K(\lambda)-r^2(S+T)]p
 -\binom{u}{v}^*M\binom{u}{v}.
 \end{aligned}
$$
The sum on the chosen rows is nonpositive. Indeed the first two terms cost at most $r^2\sum_j p_j^*(S+T)p_j$, by factoring the weights and applying the operator bounds to linear combinations of columns. The remaining terms cancel by the four code products. In particular $(CX)^*DX=(\lambda_3+i\lambda_4)X^*X$, giving the positive $\lambda_4K_4$ in the cancellation. This explains why the transpose convention and the sign of $iK_4$ matter.

Strict positivity on $L_j\oplus\mathbb C^4\oplus\mathbb C^4$ for every $j$ contradicts that sum since $X\ne0$. For a fixed leaf these inequalities need only be checked at its vertices by affinity. The row spaces and matrices can vary between leaves. Compactness of the frame space and boundedness of the perturbations in finite dimensions imply attainment of $d_4$, hence the strict distance bound.

## Subdivision and arithmetic

Run the adjacent check.py with Python 3.10 or later and assertions enabled. Its input [branches.json](branches.json) has eleven outer entries. For a nonterminal entry $[i,j,a,b]$ specifies the point a fraction $a/b$ along the edge from vertex $i$ to vertex $j$, numbered from zero. The retained cell replaces $i$ by that point. The continuing simplex replaces $j$ instead. The last entry takes all of the remainder. Each retained cell has its own binary tree, with a pair of indices denoting a midpoint split under the same convention. Both children include the common face. The first four-by-four array for each leaf encodes $S$, followed by $T$ and the four $K$ matrices. Upper entries store the real parts and strict lower entries store imaginary parts for the lower triangle. The common positive scale cancels. Each row basis is a pair of real and imaginary integer arrays. Positivity of the restriction itself implies column independence.

For each of the 47 leaves, check both weights and the $5\cdot11$ restricted blocks. A positive multiple of each Hermitian form is tested by fraction-free elimination over Gaussian integers. All 2,585 restricted matrices pass at $r=0.2740396030$.

The same data have a negative determinant at $r=0.2740396031$ for outer index 9, following the right, left, left, right, right branches, at vertex zero and site eleven. The verifier checks positive leading pivots except for the last, which is negative. The unscaled matrices are affine in $r^2$ because the vertex solves and all affine splits have fixed coefficients. Hence a fixed direction changing from positive to negative there stays negative beyond that point. The certificate cannot extend to that larger radius. This last obstruction does not apply to a different certificate or supply a physical four-plane.
