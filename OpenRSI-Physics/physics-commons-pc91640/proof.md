# Local additivity beyond quadratic growth for singular Rényi minima

Yohtaro Soga (Independent researcher)

## Result and scope

Fix $1<p=2\alpha<2$. Write $F(T)=\sum_j s_j(T)^p$ for the sum of the $p$th powers of the singular values, and use the Hilbert–Schmidt norm and inner product (linear in the second slot). On the unit sphere this gives the same minima as the Rényi objective in [PC-91640, proposal #15993](https://github.com/OpenRSI-Foundation/physics-commons/issues/15993). All matrix spaces are finite dimensional over the complex numbers.

Let $X_i$ be normalized local minima in complex linear subspaces $K_i$. A **right copy** at $X$ means a unit $B\in K$ satisfying
$$
XB^*=0,\qquad BB^*=XX^*.
$$
A **left copy** means that $B^*$ is a right copy at $X^*$ in $K^*$. In particular a copy keeps the entire singular spectrum constant along the normalized line $X+zB$.

**Theorem 1.** If the two minima do not both admit a right copy and do not both admit a left copy, their tensor product is a local minimum. In particular this holds if even one minimum is isolated on projective space. It also holds if one rank exceeds half of both its ambient matrix dimensions. Both factors may be singular with no quadratic growth. If both are projectively strict, so is the product.

Here isolation means strict local minimality modulo phase. The two copy tests are exact tests for absence of zero *mixed regular curvature* on directions with zero null–null block. Presence of a common copy alone gives no counterexample.

[Yang and Gour, arXiv:2612.06433](https://arxiv.org/abs/2612.06433), abbreviated YG, proved the invertible and quadratic-growth cases in Theorems 11 and 15. We use their scalar and tensor curvature comparisons. We replace the factor gradient estimate in their smooth proof by an exact contraction at a shifted product. This is useful when gradients cease to be Lipschitz. The last section gives a test family where both minima grow strictly more slowly than quadratically.

## 1. A moving lower bound at a singular point

In singular bases write $X$ as a positive diagonal support $S$ padded with zeros. Use blocks $11,12,21,22$ for the support and null row and column coordinates. Square padding with additional zeros is harmless. Put $q=F(X)$ and $V_X=K\cap X^\perp$. Let $\Delta_X H=H_{22}$ and $W_X=V_X\cap\ker\Delta_X$.

We recall the regular form of YG (36). For positive $s,t$ use continuous diagonal values in
$$
g(s,t)=\frac{s^p-t^p}{s^2-t^2},\qquad
e(s,t)=\frac{s t^{p-1}-t s^{p-1}}{s^2-t^2}.
$$
Set $g(s,0)=s^{p-2}$, $e(s,0)=0$ for $s>0$, and use symmetry. Omit pairs of zeros. For $\Delta_XH=0$ put
$$
A_X(H)=\sum_{ij}g(s_i,s_j)|H_{ij}|^2,\quad
C_X(H)=\sum_{ij}e(s_i,s_j)H_{ij}H_{ji},\quad
b_X=A_X-\mathrm{Re}\, C_X-q\|\cdot\|^2 .
$$
For $H\in W_X$ local minimality gives $b_X(H)\ge 0$ by YG (41). The null singular values along the line are $O(t^2)$ by the Schur complement, so their $p$th powers are $o(t^2)$.

**Lemma.** Suppose $S_n\to X$, $H_n\to H$ and $t_n>0$ tends to zero. Then
$$
\liminf_n
\frac{F(S_n+t_nH_n)-F(S_n)-t_n DF(S_n)[H_n]}{t_n^2}
\ \ge\ \frac p2\left(A_X(H)-\mathrm{Re}\,C_X(H)\right)
$$
when $\Delta_XH=0$. The left side is infinite otherwise.

**Proof.** Dilate a rectangular matrix $T$ to the Hermitian block matrix $D(T)$ with off-diagonal blocks $T,T^*$ and zero diagonal blocks. Then $F(T)=\tfrac12\mathrm{Tr}|D(T)|^p$. Take the even function $\phi_M$ vanishing with first derivative at zero and with continuous second derivative $\min(M,p(p-1)|s|^{p-2})$, valued $M$ at zero. The residual $|s|^p-\phi_M(s)$ is convex and differentiable. Its spectral trace is convex by scalar Jensen in the eigenbasis of a convex combination. Thus the displayed numerator bounds below the same numerator for $\tfrac12\mathrm{Tr}\,\phi_M(D(T))$.

For fixed $M$ Taylor's formula gives the limit for this smooth minorization as
$$
\frac14\sum_{a,b}\phi_M'{}^{[1]}(\lambda_a,\lambda_b)
|\langle v_a,D(H)v_b\rangle|^2 ,
$$
with an orthonormal eigensystem of $D(X)$ and first divided difference (derivative at repeated nodes). This is the spectral trace Hessian formula used in YG (12), also obtained by polynomial approximation of the second derivative on a compact interval followed by two integrations. All terms are nonnegative. Send $M$ to infinity after taking the lower limit. The zero eigenspace compression has squared norm $2\|\Delta_X H\|^2$ and coefficient $M/4$. Every other coefficient tends to the divided difference of the derivative of $|s|^p$, including pairs with just one zero. Substitution of the support eigenvectors $(u_i,\pm v_i)/\sqrt{2}$ in singular bases gives exactly the regular form above as in YG (36)–(38). This argument allows arbitrary relative rates of approach of both sequences.

## 2. The exact mixed obstruction

Take $X=X_1\otimes X_2$ with $q_i=F(X_i)$. Write $V_i=V_{X_i}$ and $W_i=W_{X_i}$. We prove
$$
b_X(Y)>0\quad\text{for }0\ne Y\in V_1\otimes V_2,\quad\Delta_XY=0
\tag{1}
$$
under the copy hypotheses. By YG Lemma 14, $Y\in W_1\otimes W_2$. Indeed projecting onto both null spaces of either individual factor leaves zero. On orthonormal bases of $W_i$ write $A_i=c^*G_i c$, $C_i=c^T Z_i c$ and $D_i=G_i-q_i I$. Testing $b_i$ at all phases gives
$$
D_i\ge0,\qquad |c^TZ_ic|\le c^*D_ic .
$$
YG Lemma 7 and (43) bound the product form for coefficient vector $y$ of $Y$ by
$$
b_X(Y)\ge y^*(D_1\otimes D_2+q_1 I\otimes D_2+q_2 D_1\otimes I)y
-\mathrm{Re}\,y^T(Z_1\otimes Z_2)y
\ge0 .
$$
Equality forces $y\in\ker D_1\otimes\ker D_2$, and the symmetric tensor contraction then vanishes. Each scalar gap in the first estimate must vanish as well.

On the product support the skew-Hermitian part is zero by the strict comparison YG (26), applied as in (29). The symmetric tensor contraction there is therefore a sum of squared absolute entries with positive coefficients $e(s_i,s_j)e(t_k,t_l)$. All terms outside the support have coefficient zero. Hence the entire support block is zero. On a support-to-null entry the gap is strict if only one column index is null, since $g(s,t)<s^{p-2}$ for every $s,t>0$ (including $s=t$). The adjoint argument treats a null-to-support entry. Thus only blocks of types $12\otimes12$ and $21\otimes21$ remain.

If the first type is nonzero, slice by a coordinate of the second $12$ block to get a nonzero pure $12$ matrix in $\ker D_1$, and interchange factors to get one in $\ker D_2$. A normalized such matrix $B$ satisfies $XB^*=0$ in the individual factor, and $A_X(B)=q$. In particular the range of $BB^*$ is contained in the range of $X$. The function
$$
s\longmapsto\mathrm{Tr}\big((1-s)XX^*+sBB^*\big)^{p/2}
$$
has derivative zero at zero and is at least $q$ for small $s\ge0$ by the normalized line with coefficients $\sqrt{1-s},\sqrt s$. Strict concavity on the support forces $BB^*=XX^*$. This is a right copy. The other type gives left copies by taking adjoints. Conversely two right copies give a product direction of zero curvature by the constant spectrum, and likewise for two left copies. This proves the criterion. Orthogonality of the right supports of $X,B$ requires at least twice the rank in column dimension. The left analogue gives the stated dimension test.

## 3. Contracting one factor removes the entire first variation

As in YG Theorem 11, after a phase choice write a nearby unit input in Schmidt coordinates for the Hilbert spaces $K_i$,
$$
Z=(U\otimes V+W)/\sqrt{1+\|W\|^2},
\qquad W\in(K_1\cap U^\perp)\otimes(K_2\cap V^\perp).
$$
Here $U,V$ are unit and tend to $X_1,X_2$, and $W\to0$. The leading Schmidt coefficient tends to one and is simple. Denote by $J(V)$ the matrix with the singular vectors of $V$ and singular values $s^{p-1}$, including zero. It is continuous, $DF(V)[D]=p\,\mathrm{Re}\langle J(V),D\rangle$ and $J$ respects tensor products.

Apply the linear functional $\ell_V(D)=\langle J(V),D\rangle/F(V)$ in just the second factor. Define
$$
H=(I\otimes\ell_V)W,\qquad
S=(U+H)\otimes V,\qquad R=W-H\otimes V .
$$
Then $H\perp U$ and $H=o(\|W\|)$ since stationarity and complex linearity give $\ell_{X_2}|_{K_2}=\langle X_2,\cdot\rangle$. Crucially $(I\otimes\ell_V)R=0$, so
$$
DF(S)[R]=0,\qquad F(S)\ge q_1q_2(1+\|H\|^2)^{p/2}.
$$
The inequality uses the two local minimum properties and homogeneity. Neither shifted factor is assumed stationary.

If the desired minimum fails, take a sequence of strict improvements tending to the product. Each has $t=\|W\|>0$ and along a subsequence $W/t\to Y$ of norm one in $V_1\otimes V_2$. Then $R/t\to Y$. By the lemma, the lower limit of $(F(S+R)-F(S))/t^2$ is infinite if $\Delta_XY\ne0$. Otherwise it is at least
$$
\frac p2(q_1q_2+b_X(Y))>\frac p2 q_1q_2
$$
by (1). Both conclusions contradict $F(S+R)<q_1q_2(1+t^2)^{p/2}$. The argument also excludes a sequence of equal values with $W\ne0$. When both minima are projectively strict, equality for $W=0$ requires both original rays. This proves Theorem 1.

## 4. Two genuinely singular flat factors

For any $a,b>0$ with $a^2+b^2=1$ take the complex span of
$$
X=\mathrm{diag}(a,b,0),\qquad
B=\frac{1}{\sqrt{2}}\begin{pmatrix}0&0&a\\0&0&b\\a&b&0\end{pmatrix}.
$$
These are orthonormal, $A_X(B)=a^p+b^p$ and $C_X(B)=0$. The regular quadratic term vanishes. The two positive singular values together contribute a smooth normalized power sum invariant under $z\mapsto-z$ by diagonal sign conjugation, so its change along $X+zB$ after normalization is $O(|z|^4)$ uniformly in phase. The determinant is $-ab(a+b)z^2/2$, hence the smallest normalized singular value is asymptotic to $(a+b)|z|^2/2$. Its positive contribution of order $|z|^{2p}$ dominates the regular change. Thus $X$ is projectively strict with zero quadratic growth in every tangent direction. A pair of these examples satisfies Theorem 1 for all $1<p<2$.

The argument leaves open the general case where both factors admit copies on a common side. It makes no claim at $p=1$.
