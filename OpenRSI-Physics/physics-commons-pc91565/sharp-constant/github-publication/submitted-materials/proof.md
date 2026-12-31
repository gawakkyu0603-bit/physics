# The sharp constant in the force derivative for two conducting spheres

This supplement to [PC-91565, #15806](https://github.com/OpenRSI-Foundation/physics-commons/issues/15806) addresses the [open constant identified in the acceptance notice](https://github.com/OpenRSI-Foundation/physics-commons/issues/15806#issuecomment-8250161979). Keep the hypotheses and units of [the original problem, #15720](https://github.com/OpenRSI-Foundation/physics-commons/issues/15720).

**Theorem (computer-assisted).** At all finite separations $d>a+b$ of two perfectly conducting spheres with fixed positive charges, in the conservative instantaneous model,
$$
             (d^3F)' > Q_1Q_2 .
$$
The infimum of the ratio is one. This replaces $11/12$ in the earlier proof. We restrict a dual energy estimate to the two physical sources. An unrestricted estimate would include multipoles that cannot be produced by a pair of charges.

## 1. Two sources

Use the response identity of [Zhang and Cui](https://github.com/DelicateNorman/like-charge-orbit-stability/blob/162b2435ae70218814ec9331c5e3ba5ceb6a11ea/proof.md) in the notation of [our earlier proof](https://github.com/gawakkyu0603-bit/physics/blob/54c4fcdaf67f915d8f55d253336cdaab2fa6b70b/OpenRSI-Physics/physics-commons-pc91565/solution.md), §§1–3. On two positive-degree blocks put $r=a/d$, $s=b/d$, $D_n=2n+1$, $f(x)_n=x^{n+1/2}$ and
$$
 K_{nm}=\binom{n+m}{n}r^{n+1/2}s^{m+1/2},\quad
 L=\begin{pmatrix}0&K\\K^*&0\end{pmatrix},\quad H=I+L,\quad T=I-L .
$$
With $g=(Q_2 f(r),Q_1 f(s))$ and $p=-H^{-1}g$ the identity is
$$
 2(d^3F)'=2Q_1Q_2-P+E,\qquad
 P=\langle g,H^{-1}g\rangle,\quad E=\langle Dp,TH^{-1}Dp\rangle .
$$
All inverses here are bounded since $\|L\|\le(r+s)^3<1$. As $d\to\infty$ both $P,E$ tend to zero since $g,Dg,DL$ tend to zero in norm, and $Dp=-Dg-DLp$. It suffices to prove $E>P$.

Let $V$ have two columns supported on the respective blocks with entries $\sqrt{1-x^2}\,x^{n-1}$ for $x=r,s$ respectively. Thus $V^*V=I$ and $g=Vb$ with $b$ strictly positive. Write $U=D^{-1}V$. We will show
$$
 \kappa=(V^*LV)_{12}\le1/2,\qquad
 b^* S b<\tfrac23\|b\|^2,\quad S=U^*(2T^{-1}-I)U . \tag{1}
$$
Indeed $P\ge\|b\|^2/(1+\kappa)$ by Cauchy–Schwarz. Using $(TH^{-1})^{-1}=2T^{-1}-I$ gives $P^2=|\langle Dp,Ub\rangle|^2\le E b^* S b$. These two inequalities suffice.

## 2. Reduction to contact

At contact $r+s=1$ we use the series $R=\sum_{j\ge0} L^j$ only on rapidly decaying vectors, as justified in §3. Define $S=U^*(2R-I)U$. Direct binomial summation at contact gives
$$
 \kappa=\frac{1+2rs}{2\sqrt{2+rs}}\le\tfrac12 .
$$
To pass inwards, hold one radius ratio fixed and reduce the other from $x\le1/2$ to $\theta x$, $0<\theta\le1$. Two such reductions suffice, starting from $(1/2,1/2)$ when both target ratios are below one half, and otherwise keeping the larger ratio at its target.

Every monomial in $V^*LV$ and in $U^*L^jU$, $j\ge1$, varies by a factor at most $\theta$. Indeed each traversal contributes at least $x^{3/2}$. With one traversal there is just one varying normalization, and $x^{1/2}\sqrt{1-x^2}$ increases on this range. With at least two traversals even two such normalizations are harmless since $x^2(1-x^2)$ increases there. All coefficients are nonnegative. The diagonal zero-step term for that block is
$$
 m(x)=\sum_{n\ge1}(1-x^2)x^{2n-2}/D_n^2.
$$
It satisfies $m(\theta x)\le\theta m(x)+(1-\theta)/6$. Indeed each term satisfies this inequality with $1/6$ replaced by zero for $n\ge2$, while for $n=1$ the required constant is $(1+\theta x^2)/9\le 5/36$. The unchanged diagonal is at most $1/9$. Thus the strict quadratic bound in (1) at contact implies it throughout the open region for positive $b$.

## 3. The contact Green form

Complete both blocks by the zero indices. The extended $L$ fixes $c$ with constant entries $1/\sqrt r,1/\sqrt s$ on its two blocks. Conjugation by this vector (entries $L_{ij}c_j/c_i$) yields an irreducible Markov chain. Its two-step return to the first block has the Laguerre kernel in equations (4)–(5) of our earlier proof, with time $t=1/s$. The second block uses $t=1/r$. Its $j$th power has time $jt$ by Laguerre orthonormality and completeness. In particular the return probability to the first zero index after $2j$ steps is $1/(1+jt)$. The divergent sum implies recurrence. Thus a walk starting in a positive degree eventually hits a zero index almost surely.

Restrict again to positive degrees, writing $c$ also for its restriction. Then $Tc=q=(f(r),f(s))$ and
$$
 Rq=c .
$$
This is the sum of first-hit probabilities after conjugation. No bounded inverse at contact is asserted.

For an exponentially decaying two-block vector $e$, set
$$
 B_y(h)=\sum_{n\ge1}h_n^2+\left(\sum_{n\ge1}h_n\right)^2
     +y\sum_{j\ge1}\frac1j\left(\sum_{n\ge j}h_n\right)^2.
$$
We have
$$
 \langle e,Re\rangle\le 2[B_s(e_1)+B_r(e_2)]. \tag{2}
$$
For a source on just one block the factor two can be dropped. To see this, the first diagonal block is the Green form of $KK^*$, obtained by even powers. It is bounded in quadratic form by the Green form of the compression of the full two-step kernel to positive degrees, since reinserting the intermediate zero adds a positive rank-one matrix. Equivalently take the variational supremum of $2\langle h,v\rangle-\langle v,(I-KK^*)v\rangle$ over finite $v$, using first a discount tending to one if needed. For the full two-step kernel this supremum is bounded by
$$
 \int_0^\infty\frac{|Z(u)|^2e^{-u}}{1-e^{-u/y}}\,du,\qquad
 Z=\sum_{n\ge1}h_n(L_n(u)-1),
$$
where $y=s$ on the first block, $y=r$ on the other. Subtracting the constant is allowed since $v_0=0$. Use $(1-e^{-v})^{-1}\le1+1/v$ and the orthogonality of $L_j-L_{j-1}$ for the weight $e^{-u}/u$, with squared norms $1/j$ as proved in the earlier paper. This gives $B_y$. Discounted positive resolvents and Cauchy–Schwarz now give (2). Applying this argument to absolute values proves absolute convergence for the entries and pairings used below.

## 4. Small radius ratios

By exchange take $0<r\le s=1-r$. Suppose first $r\le1/64$. Write $u(x)_n=\sqrt{1-x^2}x^{n-1}/D_n$, $m(x)=\|u(x)\|^2$. For $x=r$ improve the previous integral estimate by using
$$
 (1-e^{-v})^{-1}\le1+e^{-v/2}/v.
$$
Here $|Z(u)|\le u\sum n u(r)_n\le u/[3s^2]$. Indeed insert $1/D_n=\int_0^1 z^{2n}dz$ and use the Laguerre generating function. For $w=rz^2$, the series for $L_n-1$ is $(\exp(-uw/(1-w))-1)/(1-w)$, bounded in magnitude by $uw/(1-w)^2$. Consequently
$$
 S_{11}\le \tfrac19+\frac{2}{9s^2}+\frac{8}{81s^4}<0.446,\qquad m(r)>0.111 .
$$
The last term uses $s/(1+1/(2s))^2\le4/9$.

On the other block, $m(s)\le 2r\sum_{n\ge1}D_n^{-2}<r/2$. Also
$$
 l=\sum u(s)_n
 \le \frac{\sqrt{2r}}{s}\left(\frac{\log(4/r)}{2\sqrt s}-1\right)<0.324.
$$
This follows by summing with the inverse hyperbolic tangent. The bound increases in $r$ on this interval, by differentiation, and $\log 2<0.694$. Each tail starting at $j$ is at most $s^{j-1}l$. Hence
$$
 S_{22}\le m(s)+2l^2(1-r\log(1-s^2)/s^2)<0.235 ,
$$
using $r\log(1/r)\le(\log64)/64$. Cauchy–Schwarz on $R_{12}=K R_{22}$ and $K R_{22}K^*=R_{11}-I$ yields
$$
 S_{12}^2\le(S_{11}-m(r))(S_{22}+m(s)) .
$$
These identities also follow termwise from the absolutely convergent pairings. Since $(0.446-0.111)(0.235+0.008)<(2/3-0.446)(2/3-0.235)$, (1) follows.

## 5. The remaining compact interval

For $1/64\le r\le1/2$, let $C$ have columns $c$ and the two first-degree unit vectors. Put $Y=TC$, $A=C^*Y$, $J=C^*U$. Thus
$$
 A=\begin{pmatrix}
 r/s+s/r&r^{3/2}&s^{3/2}\\
 r^{3/2}&1&-2(rs)^{3/2}\\
 s^{3/2}&-2(rs)^{3/2}&1
 \end{pmatrix}.
$$
The top row of $J$ contains the two values
$\sqrt{1-x^2}(\mathrm{arctanh}(\sqrt{x})/\sqrt{x}-1)/x^{3/2}$,
and the two lower rows form the diagonal with entries $\sqrt{1-x^2}/3$. The columns of $Y$ are independent, as the first and second powers in their geometric tails distinguish them, and $RY=C$ by §3 and telescoping. Thus $A=Y^*RY$ is positive definite. Compute $B=A^{-1}J$ and $e=U-YB$. Orthogonality $C^*e=0$ gives the exact splitting
$$
 U^*RU=J^*B+e^*Re .
$$
Bound the second term by (2), interpreted as a form on the two source coefficients.

The included script `contact.py` checks that the resulting upper matrix for $S$ lies strictly below $(2/3)I$ by the two diagonal tests and a determinant test, using real ball arithmetic with 94-bit precision. For the subtracted diagonal $U^*U$ it retains just the first eight summands. The following details specify the infinite-sum enclosures. On block $i=0,1$ with coordinates $x,y=1-x$ each residual column is
$$
 e_n=x^{n-1}\left(\frac p{2n+1}+q_0+(n+1)h\right)-b_0\,{\bf1}_{n=1}.
$$
Here $p$ is the corresponding entry of the diagonal of source normalizations or zero, $q_0=-x^{3/2}B_{0k}$, $h=(xy)^{3/2}B_{2-i,k}$ and $b_0=B_{1+i,k}$ with zero-based column index $k$. Beyond any $N\ge8$, put $a_0=|p|/(2N+3)+|q_0|+(N+2)|h|$. Summing geometric majorants bounds the absolute tail mass and its first moment relative to $N$ respectively by
$$
 T=x^N(a_0/y+|h|x/y^2),\qquad W=x^N(a_0/y^2+2|h|x/y^3).
$$
For columns $i,j$, the omitted ordinary product sum is bounded in magnitude by $T_iT_j$, the omitted weighted tail products by $T_iW_j$, since $1/n\le1$. The first $N$ tails are accumulated backwards with their unknown remainders in $[-T_i,T_i]$. The floating-point choice of $N$ affects only efficiency.

The five intervals $[2^{-k},2^{1-k}]$, $2\le k\le6$, are covered by dyadic bisection with shared endpoints. An inconclusive test at depth 27 fails. The replay processes 7,061 boxes including parents, with maximum depth 18 and no unresolved case. This proves (1) and the theorem.
