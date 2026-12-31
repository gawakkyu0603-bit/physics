# A logarithmic penalty for every perfect quantum mirror on a path

**Answer to [PC-91611](https://github.com/OpenRSI-Foundation/physics-commons/issues/15814).** Yes. There is an absolute constant $c>0$ such that all exact mirrors of sufficiently large length satisfy
$$
 W(H,T)\ge c n\log n .
$$
In conjunction with the square-root construction this gives $W_n=\Theta(n\log n)$. The coefficient is not optimized.

**Credit and strategy.** Xinglang Zhang and Zhiqing Cui's [fixed analysis](https://github.com/DelicateNorman/quantum-mirror-static-detunings/blob/301a5cce6608af0b3127a33e230c4c9e04bfb9f4/proof.md), denoted ZC, proves the formulas for the coefficient, a universal speed penalty, the logarithmic bound under a spatial variation condition and the square-root upper estimate. I use their speed penalty and their method of comparing returns by spectral bins and finite propagation. The new step for arbitrary couplings is to produce enough spectral mass near the **local** upper edge at many scales. A global eigenvector selected using an earlier block necessarily passes through each cut of the current block with at least polynomially small mass. Across a hierarchy of intervals, its mass therefore cannot drop by a large factor too many times. Cutting off that very eigenvector supplies the local edge estimates.

## 1. Inputs

Let $H$ be the zero-diagonal path matrix in the question with $0<J_i\le1$. By exact reflection at $T$, $H$ commutes with reversal, and its eigenvalues lie on a translate of $(\pi/T)\mathbb Z$. The spectrum is simple by the recurrence and lies in $[-2,2]$. Every normalized eigenvector has symmetric squared entries. In particular $T\ge (n-1)\pi/4$.

Put $F(t)=\sum_i |(e^{-itH})_{ii}|^2$. We use the identities and inequality of ZC §§1–2, in their notation,
$$
 TS=\int_0^T F(t)\,dt,\qquad
 W\ge\frac{T^2}{n}(S-1),\qquad W\ge c_0 T,                    \tag{1}
$$
where $S$ is the sum of the fourth powers of all entries of the real normalized eigenbasis and $c_0>0$ is absolute for $n\ge16$. In particular $W\ge c_1 T^2 S/n$ when $S\ge2$.

If $T>n^2$ we are done by (1). Suppose henceforth $T\le n^2$. We will prove
$$
 \int_0^T F(t)\,dt\ge c_2 n\log n .                           \tag{2}
$$
If $T\ge(c_2/2)n\log n$, use the last bound in (1). Otherwise (2) gives $S\ge2$ and hence $W\ge c_1 c_2 T\log n$, as required.

## 2. Selecting a mode that crosses a whole block

Define integer powers of four
$$
 m=\lfloor\log_4(\sqrt n)\rfloor,\qquad
 r=4^m,\qquad L=4^{\lfloor m/2\rfloor},\qquad \epsilon=1/L.
$$
Partition the first $\lfloor n/2\rfloor$ sites from the left into full blocks of $r$ sites, discarding any remainder. For each block $B$ let $E_B$ be the top eigenvalue of the principal submatrix $H_B$. Discard the first block, and also any block whose $E_B$ exceeds the previous running maximum by more than $\epsilon$. At most $1+4L$ blocks are discarded, since every $E_B$ lies in $[-2,2]$. Because $r\asymp\sqrt n$ and $L\asymp n^{1/4}$, the retained blocks cover at least $n/3$ sites for large $n$.

For each retained $B$, let $M$ be the earlier maximum. Extend by zero a normalized top eigenvector $w$ of a preceding block attaining $M$. Its Rayleigh quotient for $H$ is $M$. Hence global eigenvalues $\lambda\ge M-\epsilon$ carry at least $\epsilon/(4+\epsilon)$ of its spectral mass, by bounding the quotient above using 2 on this set and $M-\epsilon$ on its complement. Choose one such eigenvalue with real normalized eigenvector $v$ satisfying
$$
 \lambda\ge E_B-2/L,\qquad
 |\langle w,v\rangle|^2\ge(5nL)^{-1}.                         \tag{3}
$$
The vector $v$ can depend on $B$.

For every cut between sites $j,j+1$ within $B$, let $P_j$ project onto the first $j$ sites, and put $p=\|P_jv\|^2$. The support of $w$ gives $p\ge(5nL)^{-1}$, while reflection gives $p\le1/2$. Applying the spectral gap to $P_jv-pv$ yields
$$
 J_j^2(v_j^2+v_{j+1}^2)
 =\|[H,P_j]v\|^2
 \ge (\pi/T)^2 p(1-p).
$$
Since $J_j\le1$, $T\le n^2$ and $L\le n$, for all large $n$
$$
 \mu(I):=\sum_{i\in I}v_i^2\ge n^{-7}                           \tag{4}
$$
on every interval $I\subset B$ of at least two sites. This bound permits very uneven mass.

## 3. From mass ratios to many edge eigenvalues

Subdivide $B$ successively into four equal children, down to intervals of four sites. Write $d=\lfloor m/4\rfloor$. Use parent lengths
$$
 l=4^a,\qquad 2\le a\le d ,
$$
so $l^2\le L$. In each such parent $I$ take its second child $I'$. Call the parent good if $\mu(I')\ge e^{-D}\mu(I)$, for a sufficiently large **fixed** $D$.

Indeed, choose a site uniformly in $B$. Along its nested intervals all log ratios of parent mass to chosen child mass are nonnegative and telescope to at most $7\log n$ by (4). At each length $l$, the contribution to their expectation from bad parents and the second child alone is at least $D b_l/4$ with $b_l$ the fraction of bad parents. Therefore
$$
 \sum_l b_l\le28(\log n)/D .
$$
As $d-1\sim(\log n)/(8\log 4)$, choosing for instance $D=4096$ gives at least $c_3\log n$ lengths with $b_l\le1/2$ for all large $n$.

For a good parent take a real cutoff $\eta$ supported there, zero at the first and last sites and one on its second child, with adjacent changes at most $8/l$. Linear ramps suffice. The eigenvector equation gives the exact identity
$$
 \lambda\|\eta v\|^2-\langle\eta v,H_B\eta v\rangle
 =\sum_{j=1}^{n-1}J_jv_jv_{j+1}(\eta_{j+1}-\eta_j)^2 .
$$
The right side is at most $64\mu(I)/l^2$ by bounding absolute products by the average of squares. The denominator is at least $e^{-D}\mu(I)$. Thus the quotient is at least $E_B-C/l^2$ with $C=2+64e^D$. At the same length these tests are nonzero, orthogonal and have no interaction in the form, because the interval endpoints vanish. By the min-max principle, the normalized eigenvalue counting measure $\nu_B$ of $H_B$ satisfies
$$
 \nu_B([E_B-C/l^2,E_B])\ge 1/(2l)                               \tag{5}
$$
for at least $c_3\log n$ lengths. No periodicity or regularity has been assumed.

## 4. Summing the scales and returning to the path

Divide the half-line below $E_B$ into bins of width $1/L$, including each upper endpoint and excluding each lower endpoint. Let $z_j$ be the $\nu_B$ masses starting at $j=1$. Put
$$
 m_l=\lfloor CL/l^2\rfloor+1,\qquad
 g_l(j)=m_l^{-1/2}{\bf1}_{1\le j\le m_l}.
$$
By (5), $\langle g_l,z\rangle\ge 1/(2\sqrt{(C+1)L})$ at the selected lengths. These normalized steps have a uniformly bounded Gram matrix in operator norm. Indeed for $l\le l'$ their inner product is $\sqrt{m_{l'}/m_l}\le\sqrt2\,l/l'$, so the row sums are bounded by a geometric series. Equivalently, the squared norm of the sum of the selected steps is at most an absolute constant times their number. Cauchy–Schwarz against this sum gives
$$
 L\sum_j z_j^2\ge c_4\log n .
$$
The constant can be small but is independent of the block and chain.

As in ZC §3, use the triangular time weight. For $f_B(t)=r^{-1}\operatorname{tr}\exp(-itH_B)$ one has
$$
\begin{aligned}
 2\int_0^L |f_B(t)|^2dt
 &\ge L\iint \operatorname{sinc}^2((x-y)L/2)\,d\nu_B(x)d\nu_B(y)\\
 &\ge c_5 L\sum_j z_j^2 ,
\end{aligned}
$$
since $\operatorname{sinc}(s)=\sin(s)/s$ is bounded away from zero for $|s|\le1/2$. By Jensen the sum of the squared diagonal moduli in this block therefore integrates to at least $c_6 r\log n$.

Omit sites within $20L$ steps of either end of $B$. The integrated cost is $O(L^2)=O(r)$ by unitarity. On the remaining sites the diagonal entries of the full and restricted evolution agree through Taylor degree $20L$, by path distance. The error for $0\le t\le L$ is bounded by $2\sum_{k>20L}(2L)^k/k!=O(e^{-L})$ by the ratio test and $k!\ge(k/e)^k$. Squared moduli differ by at most twice the amplitude error. Thus the full return trace integrated over $[0,L]$ on each retained block is at least $c_7r\log n$ for sufficiently large $n$. Summing over those blocks, using $L\le T$ and nonnegativity, proves (2).

This proof does not require a common energy window across the path, nor the same set of successful scales in different blocks. The small-noise limit used in (1) is taken at each fixed length, as in the question.
