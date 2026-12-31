# Moving-base curvature and the contraction step

Independent check for [PC-91640](https://github.com/OpenRSI-Foundation/physics-commons/issues/15993). Notation and equation references follow [Yang and Gour, arXiv:2612.06433v1](https://arxiv.org/pdf/2612.06433v1), in particular (5)–(12), (35)–(41), and Theorems 8, 11 and 15. Write $F(T)=\sum_j s_j(T)^p$ for $1<p<2$. The matrix inner product is conjugate linear in its first argument. The symbol $\|\cdot\|_2$ denotes the Frobenius norm. Rectangular matrices may be zero-padded throughout.

## 1. A lower bound with no restriction on relative scales

Let $A_\nu\to X$, $B_\nu\to Y$, and $t_\nu>0$ tend to zero. Then
$$
\liminf_\nu
\frac{F(A_\nu+t_\nu B_\nu)-F(A_\nu)-t_\nu DF(A_\nu)[B_\nu]}
{t_\nu^2}
\ \ge\
\begin{cases}
\dfrac p2 (A_X(Y)-\operatorname{Re} C_X(Y)),&\Delta_X(Y)=0,\\
+\infty,&\Delta_X(Y)\ne0.
\end{cases}
$$
The symbols $A_X,C_X,\Delta_X$ on the right have the regular conventions of Yang and Gour (35)–(38).

For $M>0$ define the even $C^2$ function $g_M$ by $g_M(0)=g_M'(0)=0$ and
$$
g_M''(x)=\min\{M,p(p-1)|x|^{p-2}\},\qquad g_M''(0)=M.
$$
The function $h_M(x)=|x|^p-g_M(x)$ is convex and $C^1$, since its continuous derivative is nondecreasing on each half-line. For Hermitian $D,E$ with orthonormal eigenpairs $(a_i,u_i),(b_j,v_j)$,
$$
\operatorname{Tr}[h_M(E)-h_M(D)-h_M'(D)(E-D)]
=\sum_{i,j}|\langle u_i,v_j\rangle|^2
[h_M(b_j)-h_M(a_i)-h_M'(a_i)(b_j-a_i)]\ge0 .
$$
Apply this to the Hermitian dilations $\widehat T=\left(\begin{smallmatrix}0&T\\T^*&0\end{smallmatrix}\right)$ of the two argument matrices. The first derivative of the half-trace of $|\,\widehat T\,|^p$ in direction $B$ is $\frac12\operatorname{Tr}(p\,\operatorname{sign}(\widehat T)|\widehat T|^{p-1}\widehat B)=p\operatorname{Re}\langle J(T),B\rangle$, with $J$ taking singular values to their $(p-1)$st powers, including zero. The scalar inequality therefore lower bounds the quotient by the corresponding one for $G_M(T)=\frac12\operatorname{Tr}g_M(\widehat T)$.

For fixed $M$, $G_M$ is $C^2$ by the spectral trace formula (12), so the new quotient tends to $\frac12 D^2G_M(X)[Y,Y]$. This is one quarter of the sum in (12) with $f=g_M$, $D=\widehat X$ and perturbation $\widehat Y$. Every divided difference is nonnegative. On the kernel of $\widehat X$ the divided difference equals $M$, and the squared norm of the compression of $\widehat Y$ is $2\|\Delta_X(Y)\|_2^2$. Hence a nonzero null–null block gives an unbounded lower bound as $M\to\infty$. In the other case all contributing pairs have at least one nonzero eigenvalue. There $g_M'(x)\to p\,\operatorname{sign}(x)|x|^{p-1}$ by integrability at zero, and $g_M''(x)\to p(p-1)|x|^{p-2}$ at nonzero $x$. The diagonalization in (9)–(12) gives precisely the stated right-hand side, since a pair with a single zero has divided difference $p|x|^{p-2}$. This takes the sequence limit before increasing $M$. It does not require a uniform derivative bound near zero.

## 2. Checking the revised factor at which to take the derivative

Let $X=X_1\otimes X_2$ be the product of normalized local minima in complex subspaces $K_i$, set $q_i=F(X_i)$, $q=q_1q_2$, and let $V_i=K_i\cap X_i^\perp$. Assume the regular form $b_X=A_X-\operatorname{Re} C_X-q\|\cdot\|_2^2$ is strictly positive on nonzero $Y\in V_1\otimes V_2$ with $\Delta_X(Y)=0$. Then the product is a local minimum, with a uniform positive multiple of the squared Schmidt remainder as excess over $q$. This condition allows arbitrary flat directions in either individual factor.

Use the leading Schmidt decomposition as in Theorem 11,
$$
Z=(U\otimes V+W)/\sqrt{1+\|W\|_2^2},\qquad
W\in(K_1\cap U^\perp)\otimes(K_2\cap V^\perp),
$$
with normalized $U\to X_1,V\to X_2$ and $W\to0$. The phases can be chosen so both convergences hold. For $W=0$ multiplicativity suffices. Put
$$
\ell_V(T)=\langle J(V),T\rangle/F(V),\quad
H=(\operatorname{id}\otimes\ell_V)W,\quad
S=(U+H)\otimes V,\quad R=W-H\otimes V .
$$
Then $H\in K_1\cap U^\perp$ and $\ell_V(V)=1$. The restriction of $\ell_V$ to $K_2\cap V^\perp$ tends to zero in norm by continuity and complex stationarity at $X_2$ (40). Thus $H=o(\|W\|_2)$. The contraction of $R$ by $\ell_V$ vanishes exactly. Since $J(S)=J(U+H)\otimes J(V)$ even at deficient rank, $DF(S)[R]=0$.

The new base has $F(S)\ge q(1+\|H\|_2^2)^{p/2}\ge q$ by local minimality. In general $S$ and $R$ are **not orthogonal**. The normalization must still be taken from the original $U\otimes V+W$, which is exactly $S+R$. Along any approaching sequence with $t=\|W\|_2>0$, pass to a subsequence on which $W/t\to Y$ of unit norm. Then $R/t\to Y\in V_1\otimes V_2$. Section 1 gives
$$
\liminf\frac{F(Z)-q}{t^2}
\ \ge\ \begin{cases}
\dfrac p2 b_X(Y),&\Delta_X(Y)=0,\\
+\infty,&\Delta_X(Y)\ne0 ,
\end{cases}
$$
using $((1+t^2)^{p/2}-1)/t^2\to p/2$. Both alternatives exclude any sequence of quotients bounded above by numbers tending to zero. This proves the claim. If both factor minima are projectively strict, the product is projectively strict as well.

## 3. Scope of the check

The strict condition is sufficient. The calculation alone does not handle a regular mixed null direction. For example, subspaces consisting of one fixed row have constant $F$ on the sphere, and their product has the same property. The conclusion of Section 2 about a positive multiple of the squared remainder would be false there.

The companion script checks finite-dimensional identities and limiting coefficients, including rectangular singular examples and a fully flat example. It provides numerical diagnostics only.
