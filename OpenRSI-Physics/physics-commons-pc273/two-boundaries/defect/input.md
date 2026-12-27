# Check of the scalar compression input

The argument in this file is prior work. It specializes S. Abylkairov's [Theorems B and C](https://github.com/sultan11th/rankk-scalar-compressions/blob/v1.0/notes/rankk_proof.md) in [submission 945](https://github.com/OpenRSI-Foundation/physics-commons/issues/945), continuing the loss method of [Y. Zhang](https://yuxuanzhang1995.github.io/agentic-research/tough-error-models/). The corresponding formal statements appear in [RankK/Large.lean](https://github.com/sultan11th/rankk-scalar-compressions/blob/v1.0/lean/RankK/Large.lean). The following is a written verification for the exact parameters used in [proof.md](proof.md). It does not claim a new Lean run.

## Input statement

Let $e,k\ge2$, $m=e^2$, $\delta=\min(e,k)$ and $N=k(m+1)-\delta$. For any $m$ Hermitian matrices $H_j$ on $\mathbb C^N$ there exists an isometry $X:\mathbb C^k\to\mathbb C^N$ with all $X^*H_j X$ scalar. The same holds in any larger dimension by first restricting to $N$ coordinates.

## Variations

Minimize
$$
 F(X)=\sum_j\operatorname{tr}(T_j^2),\quad
 G_j=X^*H_jX,\quad T_j=G_j-\mu_j I,\quad
 \mu_j=\operatorname{tr}(G_j)/k
$$
on the compact manifold of orthonormal frames. Suppose the minimum is positive. From the first derivative on directions perpendicular to $X$ we obtain
$$
 \sum_j H_jX T_j=X S,\qquad S=\sum_j G_jT_j.
\tag{1}
$$
For any direction $Z$ with $X^*Z+Z^*X=0$, the curve $(X+tZ)(I+t^2 Z^*Z)^{-1/2}$ consists of frames. If $X^*H_j Z+Z^*H_j X=0$ for all $j$, the coefficient of $t^2$ in the loss is
$$
 2\sum_j\operatorname{tr}(T_j Z^*H_j Z)
    -2\operatorname{tr}(S Z^*Z)\ge0 .
\tag{2}
$$
Indeed the inverse square root contributes $-t^2 Z^*Z/2$ on each side of $G_j$ and $G_j,T_j$ commute. Put $M=[X,H_1X,\ldots,H_mX]$. If there were $0\ne y\perp\operatorname{ran}M$, we could use $Z=y f_i^*$ for an orthonormal basis $(f_i)$ of $\mathbb C^k$. Summing (2) gives $-2\|y\|^2 F(X)<0$ since all $T_j$ are traceless. Consequently $\operatorname{rank}M=N$ and $\dim\ker M=\delta$.

Let $c=\dim\bigcap_j\ker T_j$ and $p=k-c$. Then $p\ge2$ since the nonzero traceless Hermitian matrices have rank at least two. Rotate the frame to $X=[Q,x]$ so that $T_j=K_j\oplus0_c$. The subspace
$$
 \mathcal B=\{(-S a,T_1 a,\ldots,T_m a):a\in\mathbb C^k\}
$$
lies in $\ker M$ by (1) and has dimension $p$, whence $p\le\delta$.

## A nonempty common kernel

Suppose first $c>0$. For $v=(v_0,\ldots,v_m)\in\ker M$ let $v_j^Q$ denote the first $p$ coordinates of $v_j$. Find a nonzero vector $y$ satisfying
$$
 X^*y=0,\quad Q^*H_jy=0,\qquad
 \sum_{j=1}^m (x_i^*H_j y)v_j^Q=0
 \quad(1\le i\le c,\ v\in\ker M).
\tag{3}
$$
Here $x_i$ are the columns of $x$. The first two sets of equations impose at most $k+pm-p=pm+c$ complex constraints since the relations $\mathcal B$ involve just $X$ and $H_jQ$. For $v\in\mathcal B$ the last set is a traceless $p$ by $p$ matrix equation for each $i$ and costs at most $c(p^2-1)$. A complement to $\mathcal B$ in $\ker M$ costs at most $cp(\delta-p)$. Thus the total is at most $pm+cp\delta$. This is strictly below $N$ when $\delta<k$ since $p\delta\le\delta^2\le m$ and $km<N$. When $\delta=k$, one has $p<k$ so $p\delta<k^2\le m$ and again the count is strictly below $N=km$.

For $f\in\mathbb C^p$ choose $Z=[y f^*,z]$. The requirements of (2) reduce to
$$
 Q^* z=0,\quad x^*z+z^*x=0,\quad
 Q^*H_j z=-f y^*H_j x,\quad x^*H_jz+z^*H_jx=0.
$$
To see solvability, take a real dual multiplier $(U_0,L_0,U_1,L_1,\ldots,U_m,L_m)$ with $U_j\in\mathbb C^{p\times c}$, $L_j$ Hermitian of size $c$, annihilating the left side. Pairing by the real trace inner product gives
$$
 QU_0+2xL_0+\sum_j H_j(QU_j+2xL_j)=0 .
$$
For each column $i$ the stacked entries $(U_j e_i,2L_j e_i)$ therefore supply a vector in $\ker M$. The pairing with the right side is zero by (3), summed over $i$. This proves solvability by finite-dimensional duality. In (2) only the first $p$ by $p$ block contributes, by the form of $T_j$ and $S$. Sum over an orthonormal basis of $f$ to get $-2\|y\|^2F(X)<0$ once again.

## Trivial common kernel

If $c=0$ then $k=p\le\delta$, so $\delta=k$ and $m\ge k^2$. Rotate the $H_j$ by a real orthogonal transformation so that $T_m=0$. This is possible by the real dimension $k^2-1$ of traceless Hermitian matrices, and the loss is unchanged. The space $\mathcal Y$ perpendicular to the ranges of $X,H_1X,\ldots,H_{m-1}X$ has dimension at least $k$ by the $k$ independent relations (1) with $T_m=0$ and $N=km$. The map $X^*H_m:\mathcal Y\to\mathbb C^k$ is injective by the full rank of $M$, and hence bijective. Write $\Psi$ for its inverse. Take $Z=i\Psi A$ for an orthonormal real basis of Hermitian matrices $A$ in the trace inner product. The hypotheses of (2) hold since $X^*H_m Z=iA$ and the other pairings vanish. For this basis $\sum_A A T A=\operatorname{tr}(T) I$ for all matrices $T$, directly by using the diagonal units and the real and imaginary Hermitian off-diagonal pairs divided by $\sqrt2$. Summation in (2) gives $-2F(X)\operatorname{tr}(\Psi^*\Psi)<0$. This final contradiction proves the input.

