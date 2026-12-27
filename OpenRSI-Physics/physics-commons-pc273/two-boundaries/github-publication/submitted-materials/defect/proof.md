# Simultaneous low-rank defects in the Knill–Laflamme equations

## 1. Result

This is a partial result for [PC-273](https://openrsi.foundation/openrsi-physics/#commons/p/PC-273). The original question concerns unmodified errors on $\mathbb C^n$. For error matrices $A_1,\ldots,A_e$ and an isometry $X:\mathbb C^k\to\mathbb C^n$ write
$$
W_X=[A_1X\ \cdots\ A_eX],\qquad G_X=W_X^*W_X .
$$
Thus $G_X$ is one $ek$ by $ek$ positive matrix. A code corrects the errors exactly if $G_X=C\otimes I_k$. We allow arbitrary errors, including linearly dependent lists, and impose no normalization.

**Two errors.** In dimension 11 every pair admits a three-dimensional subspace such that
$$
G_X=C\otimes I_3+\zeta\zeta^*,\qquad C\ge0,\quad \zeta\in\mathbb C^2\otimes\mathbb C^3 .
\tag{1}
$$
One may also require the minus sign in place of the plus sign by choosing a possibly different subspace. In dimension 12 one can prescribe any one-dimensional complex subspace $L\subset\mathbb C^2$ and require $\zeta\in L\otimes\mathbb C^3$. In particular, in the original pair one can make the cross products and either chosen diagonal product scalar on the three-plane. The other product then has an eigenvalue of multiplicity at least two with the side of the exceptional eigenvalue prescribed.

For the plus sign there is a unit vector $q$ in the output space such that
$$
X^*A_i^*(I-qq^*)A_jX=C_{ij}I_3,\qquad i,j\in\{1,2\}.
\tag{2}
$$
For the minus sign, appending one row to each error makes the same three-plane correct both augmented errors exactly. Thus the adjustment in (2) acts on a **single common output direction**. Equivalently, (1) bounds the rank of the entire simultaneous Gram defect of the original errors. No claim that $\zeta=0$ is made. The exact values of $c(2,11)$ and $c(2,12)$ remain open in this result.

The argument uses the earlier scalar compression bound of [S. Abylkairov, PC-862 submission 945](https://github.com/OpenRSI-Foundation/physics-commons/issues/945) on a larger input space. The extra coordinates carry smaller matrices with chosen signs. Increasing their size forces the compressing frame into the original space in the limit, while a bounded simultaneous Gram defect survives. The use of both signs and control of the rows on the output side give the assertions above.

## 2. Dimension and direction control

Fix $e,k\ge2$ and put
$$
N=k(e^2+1)-\min(k,e).
$$
Take an integer $0\le d<k$, and fix any complex linear subspace $\mathcal U\subset\mathbb C^{d\times e}$ of dimension $r$. A matrix $Z=[Z_1\ \cdots\ Z_e]$ with blocks $Z_i:\mathbb C^k\to\mathbb C^d$ respects $\mathcal U$ if
$$
[Z_1u\ \cdots\ Z_eu]\in\mathcal U
\quad\text{for every }u\in\mathbb C^k .
$$

**Theorem.** Suppose
$$
n\ge N-r.
\tag{3}
$$
For either specified sign $\epsilon\in\{1,-1\}$ there exist a $k$-frame $X$ in the original input space, a positive semidefinite $e$ by $e$ matrix $C$ and a matrix $Z$ respecting $\mathcal U$ such that
$$
 G_X=C\otimes I_k+\epsilon Z^*Z .
\tag{4}
$$
In particular the entire defect has rank at most $d$. When $\epsilon=1$ we may take $Z_i=Q^*A_iX$ with $Q:\mathbb C^d\to\mathbb C^n$ an isometry. Then $X$ corrects the errors $(I-QQ^*)A_i$. When $\epsilon=-1$ there are linear maps $L_i:\mathbb C^n\to\mathbb C^d$ with $L_iX=Z_i$, and $X$ corrects the augmented errors $\binom{A_i}{L_i}$. One may take $L_i=Z_iX^*$.

Choosing $\mathcal U=\mathbb C^{d\times e}$ gives the following sufficient number of output directions, provided it is below $k$,
$$
 d=\max\{0,\lceil(N-n)/e\rceil\}.
$$
Equation (4) concerns the original errors and the same input inner product. The projection and the augmentation are consequences of the two separate sign choices. The theorem gives an algebraic scalar compression. It does not require a nonzero postselection probability. If some linear combination of the original errors is invertible, its product after the projection is a positive scalar on the code since the projection removes fewer than $k$ dimensions.

For clarity the parameters for $e=2,\ k=3$ are as follows.

| $n$ | $d$ | Minimum $r$ used | Possible prescription |
|---:|---:|---:|:---|
| 9 | 2 | 4 | All two by two matrices |
| 10 | 2 | 3 | Any complex hyperplane of two by two matrices |
| 11 | 1 | 2 | All two-entry rows |
| 12 | 1 | 1 | Any fixed line of rows |
| 13 and above | 0 | 0 | Exact scalar compression from the prior theorem |

For the line in dimension 12 choose $\mathcal U=\{a^*:a\in L\}$. In the first sign choice, for example, the error combinations with coefficients orthogonal to $L$ have zero projection on the removed output direction throughout the code.

## 3. Proof

We need the following prior theorem for arbitrary Hermitian matrices. Any $m=e^2$ Hermitian matrices in dimension at least $N$ have a simultaneous scalar compression of rank $k$. Indeed if $k>e$ take $\delta=e$ in Theorem B of [the fixed proof note](https://github.com/sultan11th/rankk-scalar-compressions/blob/v1.0/notes/rankk_proof.md), for which $m=\delta^2$ and $\delta<k$. If $k\le e$ use its Theorem C with $m\ge k^2$. The result is stated for lists of Hermitian matrices, so linear dependencies do not matter. A direct verification of this specialization of the prior argument is included in [input.md](input.md).

Choose a complex linear Hilbert–Schmidt isometry $J:\mathbb C^r\to\mathcal U$, and write $B_i:\mathbb C^r\to\mathbb C^d$ for the $i$th column of $J$. Then
$$
 \sum_i B_i^* B_i=I_r.
\tag{5}
$$
For $t>0$ apply the prior result in dimension $n+r$ to the block matrices
$$
 M_{ij}(t)= A_i^* A_j \oplus (-\epsilon t B_i^*B_j).
\tag{6}
$$
Use the $e$ diagonal matrices and the Hermitian real and imaginary parts of each matrix above the diagonal. This is exactly $e^2$ Hermitian matrices and recovers all the compressions of (6). For the negative block no realization as products of physical errors in the enlarged space is needed.

Let $[X_t^{\mathsf T},Y_t^{\mathsf T}]^{\mathsf T}$ denote the resulting frame split into its first $n$ and last $r$ rows. Thus
$$
 X_t^*X_t+Y_t^*Y_t=I_k,\qquad
 X_t^*A_i^*A_jX_t-\epsilon tY_t^*B_i^*B_jY_t
     = C_{ij}(t) I_k.
\tag{7}
$$
Set $Z_{i,t}=\sqrt t\,B_iY_t$. The key estimate uses $d<k$ separately for each error. A unit vector in the kernel of $Z_{i,t}$ gives
$$
 0\le C_{ii}(t)\le \|A_i\|^2,\qquad
 \|Z_{i,t}\|^2\le \|A_i\|^2
\tag{8}
$$
by the diagonal equation, since the difference of two matrices between $0$ and $\|A_i\|^2 I$ has norm at most $\|A_i\|^2$. In particular (5) gives
$$
 tY_t^*Y_t=\sum_i Z_{i,t}^*Z_{i,t}\le\Big(\sum_i\|A_i\|^2\Big)I_k .
\tag{9}
$$
The estimate still applies if $r\ge k$. The individual kernels need not intersect.

All the off-diagonal coefficients in (7) are bounded by (8). Take $t\to\infty$ along a subsequence on which the finitely many entries of $X_t,Z_{i,t},C(t)$ converge. We have $Y_t\to0$ and hence $X^*X=I_k$. The simultaneous limit $Z$ respects $\mathcal U$ since each row array is obtained by applying $J$ to $\sqrt t\,Y_t u$. This proves the equality (4). To verify $C\ge0$, contract (7) in the error index with an arbitrary $a\in\mathbb C^e$ and pass to the limit. The map $Z(a)=\sum a_i Z_i$ has rank at most $d<k$. On a unit vector in its kernel we obtain
$$
 a^*Ca=\big\|\big(\sum a_i A_i\big)X u\big\|^2\ge0.
$$
In fact the equality holds on a subspace of dimension at least $k-d$. On the entire code $a^*Ca$ is the smallest eigenvalue of the compressed product for $\epsilon=1$, or the largest for $\epsilon=-1$. If $d=1$, every error combination has its prescribed extreme eigenvalue repeated at least $k-1$ times simultaneously.

For the projection assertion put $W=W_X$ and suppose $\epsilon=1$. Then $Z^*Z\le W^*W$, so the map $T(Wv)=Zv$ is a well-defined contraction from $\operatorname{ran}W$ to $\mathbb C^d$. There is room to complete its adjoint to an isometry since
$$
 n-ek-d\ \ge\ ke(e-2)+(e+1)(k-d)-\min(k,e)\ \ge 1.
$$
Here we used $r\le de$, $d<k$ and $e\ge2$. Take any isometry $J_0:\mathbb C^d\to(\operatorname{ran}W)^\perp$ and set
$$
 Q=T^*+J_0(I_d-TT^*)^{1/2}.
$$
The summands have orthogonal images, so $Q^*Q=I_d$, and $Q^*W=Z$. Thus
$$
 W^*(I-QQ^*)W=C\otimes I_k.
$$
For $\epsilon=-1$ the appended rows add exactly $Z^*Z$ to $G_X$. This proves the theorem.

## 4. Implications for the unmodified errors

Here are three precise ways to relate the theorem to the original problem.

**A loss of at most $r$ input dimensions.** In (4), the map $u\mapsto [Z_1u\ \cdots\ Z_eu]$ has rank at most $r$. Its kernel is therefore an exact code of dimension at least $k-r$ after applying $X$. This observation alone is weaker in the two-error case than the prior qubit theorem. The simultaneous compression on all $k$ columns is the additional information.

**A direct comparison with the error distance to a code.** When $G_X=C\otimes I_k+Z^*Z$, the errors can be perturbed by the common output projection to achieve a code, with
$$
 \|(A_i-(I-QQ^*)A_i)X\|=\|Z_i\| .
$$
One may leave the errors on $(\operatorname{ran} X)^\perp$ unchanged, by replacing $A_i$ by $A_i-QQ^*A_i XX^*$. Conversely, if a common orthogonal projection removing $d$ dimensions produces a code on $X$, the original $G_X$ has exactly the plus form (4). The least Frobenius norm of $Z$ over such plus decompositions equals zero precisely when the unmodified code exists. The minimum is attained whenever the theorem applies, by (8) in the limit and compactness. The theorem controls rank and permits nonzero size. A similar compactness argument applies to the minus form.

**A restriction on every possible obstruction in dimension 12.** The prescribed direction statement has an extension beyond the error labels. For four arbitrary Hermitian matrices $H=(H_1,\ldots,H_4)$ in dimension 12 and any $\omega\in\mathbb R^4\setminus\{0\}$ there is an orthonormal triple on which all four compressions are diagonal with joint diagonal entries
$$
 a,\quad a,\quad a+\tau\omega,\qquad \tau\ge0 .
\tag{10}
$$
Indeed compress the four Hermitians $H_j\oplus(-t\omega_j)$ in dimension 13 and use the proof of (7)–(9). One nonzero coefficient $\omega_j$ suffices to bound $tY_t^*Y_t$ since the added block has rank one. Diagonalize its limit to get (10). In particular if a pair fails to have a three-dimensional code, every direction occurs with a strictly positive separation. That separation is uniformly bounded below over unit directions by compactness.

There is also a version with the center prescribed up to a ray. Write $\Lambda_j(H)$ for the joint rank-$j$ scalar compression values, and let
$$
 \Omega_3(H)=\{\lambda\in\mathbb R^4:
    c\cdot\lambda\le\lambda_3^\downarrow(c\cdot H)
       \text{ for every }c\in\mathbb R^4\},
$$
where the eigenvalues are in decreasing order. This convex set is nonempty. Indeed in dimension at least 11, any five defining half-spaces have a point in common by taking the joint expectation at a unit vector perpendicular to the two top eigenvectors for each of the five pencils. Apply Helly's theorem to finite families and then compactness, including the eight coordinate half-spaces to ensure boundedness.

For every $\lambda\in\Omega_3(H)$, every value $a\in\Lambda_3(H\oplus\lambda)$ belongs to $\Lambda_2(H)\cap\Omega_3(H)$. Such an $a$ exists by the same prior theorem in dimension 13. Intersect the compressing space with the original 12-space to obtain the two-plane. For each pencil the added eigenvalue $c\cdot\lambda$ cannot raise its third largest eigenvalue. This proves the inclusion by the min-max principle. If $\Lambda_3(H)$ is empty and $\lambda\notin\Lambda_2(H)$, a frame for the compression of $H\oplus\lambda$ has a third vector $(\sqrt{1-p}\,x,\sqrt p)$ after fixing two orthogonal native columns and a phase, with $0<p<1$. Thus in the native space one obtains a simultaneous diagonal compression with joint entries $a,a,b$, where
$$
 a=(1-p)b+p\lambda,\qquad b_j=x^*H_jx.
$$
This is an exact constraint on the compression values of any still possible counterexample. It does not yield a third column at $a$.

## 5. Dependencies and verification

* [input.md](input.md) checks the exact earlier scalar-compression input by restating its proof for this specialization.
* [prior.md](prior.md) gives the scope of the comparison with earlier results and the precise distinction between output projection and ordinary error correction.
* [check.py](check.py) provides independent algebraic checks of the bounds and both signs. The argument is analytical and the finite tests are optional.

