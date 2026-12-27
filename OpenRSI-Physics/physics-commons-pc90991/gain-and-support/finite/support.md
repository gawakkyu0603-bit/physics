# Optimal radial laws at every finite null order

This note concerns the fixed-degree maximization defining $F_n$ in [PC-90991](https://github.com/OpenRSI-Foundation/physics-commons/issues/8909). It uses [Zhang and Cui, §§2 and 6–7](https://github.com/DelicateNorman/high-order-nulling/blob/7eb93db690cdccfc18567b6d0f8081e5b79f5346/proof.tex). Their finite-order trials in §9 use precisely the endpoint pattern below. We prove that every maximizing radial law has that pattern and that the law is unique. The question of uniqueness for unrestricted angular distributions is separate.

**Theorem.** For $n\ge1$ the optimal law of squared radii among rotation-invariant designs is unique. It has exactly $\lfloor n/2\rfloor+1$ atoms. The largest is $1$, and $0$ is an atom exactly for even $n$. Consequently the radial marginal of any optimal design is this law, by rotation averaging.

## 1. Support upper bound and uniqueness

Write $d=\lfloor n/2\rfloor$ and $b_k=(2-\mathbf1_{2k=n})\binom nk^2$. By the radial reduction,
$$
 F_n=\max_{\mu}\sum_{k=0}^d b_k \min_{p_k}
 \int_0^1 s^{n-2k}p_k(s)^2\,d\mu(s), \tag{1}
$$
with monic real $p_k$ of degree $k$ and probability laws $\mu$. The functional is concave and upper semicontinuous, and a maximum exists. We have $F_n\le4$ by taking the Chebyshev trial $2T_n(e_\theta\cdot X)$ as a residual of the required leading term. For $n=1$ the claim is immediate. For $n\ge2$ we have $F_n>2$ from the small-mass family of §§6–7 of the proposal. Indeed its derivative at zero is
$$
 \frac1n\left(\frac{\binom{2n}{n}}{\binom{n-1}{\lfloor(n-1)/2\rfloor}^2}-2\right)>0.
$$
The numerator binomial is $\sum_{k=0}^n\binom nk^2$. Each of two distinct adjacent central coefficients in row $n$ is at least the maximum in row $n-1$, and a further term is positive.

Every optimum reaches $s=1$ since dilation of all squared radii by $r$ scales the objective by $r^n$. If a law has at least $K$ distinct positive support points, $K\le d$, the Gram matrices for the lower-degree adjustments through mode $K$ are positive definite. Put
$$
 R_K(s)=\sum_{k=0}^K b_k s^{n-2k}p_k(s)^2
$$
using the minimizing polynomials for this law. If the law maximizes the truncated objective through $K$ at value $F_n$, then
$$
 R_K(s)\le F_n\quad(0\le s\le1),\qquad
 R_K=F_n\ \text{on the support}. \tag{2}
$$
Indeed the right derivative of the truncated objective toward a point mass at $s$ is $R_K(s)-F_n$, by differentiating the invertible normal equations and using orthogonality. Equality follows by integration.

If an optimal law has more than $d+1$ support points, (2) applies to $K=d$. The nonzero polynomial $F_n-R_d$ of degree $n$ would have too many zeros since each interior support point counts at least twice. This proves the upper bound. At $d+1$ points the same argument forces both endpoints for even $n$. For odd $n$ a mass at zero contributes nothing and would waste mass. For even $n$ and at most $d$ points including zero, the term $k=d$ vanishes by placing roots at all the points. Again a mass at zero is wasted, since the other terms ignore it. So any smaller optimal support consists of positive points only.

Uniqueness already follows. Average any two optimal laws, giving another optimal law. Let the union of their supports have $k+1\le d+1$ points $x_i$. Any minimizing polynomial for the mixture minimizes for both laws, since the minimum of an average is at least the average of the minima and equality holds. Apply this in mode $k$. The vector of entries $w_i x_i^{n-2k}p_k(x_i)$, with $w_i$ the masses, lies in the nullspace of the Vandermonde matrix with rows of degrees $0,\ldots,k-1$. The powers $x_i^{n-2k}$ are positive, including the convention $0^0=1$, by the preceding endpoint result. For the mixture the vector is nonzero since $p_k$ has degree $k$. This nullspace is one-dimensional and a nonzero member has no zero entry. Thus $p_k$ does not vanish at any $x_i$. The same equations and normalization determine both original weight vectors uniquely.

## 2. A necessary condition for too few positive nodes

Suppose there are $M\le d$ positive nodes $0<x_1<\cdots<x_M=1$ and no other mass. The case $M=1$ gives value 2, so take $M\ge2$. Modes $k\ge M$ have zero residual cost. Therefore this law also maximizes the truncated functional through $K=M$ at the full value, since every truncated functional is bounded by the full one. Apply (2), with $p_M(s)=\prod_i(s-x_i)$. Put
$$
 \ell=n-2M,\qquad C=\sum_{k=0}^{M-1}b_k,\qquad A=\frac{F_n}{\prod_i x_i^2},
 \qquad D(s)=\frac1{(1-s)\prod_{i<M}(1-s/x_i)^2}=\sum_{j\ge0}d_js^j .
$$
The polynomial
$$
 Q(s)=\frac{F_n-R_M(s)}{(1-s)\prod_{i<M}(s-x_i)^2}
$$
is nonnegative on $[0,1]$ and has degree $\ell+1$ with leading coefficient $C+b_M$. Comparing Taylor coefficients through degree $\ell+1$, using that $R_{M-1}$ starts in degree $\ell+2$, gives
$$
 Q(s)=A\sum_{j=0}^{\ell+1}d_js^j-b_M s^\ell(1-s),
 \qquad A d_{\ell+1}=C. \tag{3}
$$
If $\ell=0$, then $Q(0)\ge0$ requires $b_M/C\le1/d_1\le1/(2M-1)$. But $C/b_M\le2M(M/(M+1))^2<2M-1$. This rules out $\ell=0$.

The sequence $d_j$ is log-concave. Indeed each factor of $D$ has a positive geometric series, and convolution with such a series preserves log-concavity. To see the latter, put $B_j=\sum_{k=0}^j a_{j-k}v^k$ with $v>0$ and $a_j$ positive log-concave. Then $B_j^2-B_{j-1}B_{j+1}=a_jB_j-a_{j+1}B_{j-1}\ge0$ by termwise comparison. Hence
$$
 0<r=d_\ell/d_{\ell+1}\le u=d_{\ell+1}/d_{\ell+2}<1.
$$
In particular $d_j/d_{\ell+1}\le r^{\ell+1-j}$ for $j\le\ell+1$. Substitute $s=2r/(1+r)$ into (3) and extend the geometric sum to infinity. This gives
$$
 \frac{b_M}{C}<\frac{s}{1-s}\frac1{1-r/s}=\frac{4r}{(1-r)^2}. \tag{4}
$$

In the next two coefficients of the divided expression only $p_{M-1}$ enters besides $D$. Write
$$
 p_{M-1}(s)=\sum_i \rho_i\prod_{j\ne i}(s-x_j),\qquad
 \rho_i>0,\quad \sum_i\rho_i=1 .
$$
Indeed, the Vandermonde null vector in the orthogonality equations is proportional to $(1/p_M'(x_i))_i$ by interpolation. Thus $\rho_i=p_{M-1}(x_i)/p_M'(x_i)$ all have the same sign and their sum is one by monicity. Set $A_j=\sum_i\rho_i x_i^{-j}$. After division,
$$
 \frac{R_{M-1}(s)}{(1-s)\prod_{i<M}(s-x_i)^2}
 = b_{M-1}s^{\ell+2}(1-s)\left(\sum_i\frac{\rho_i}{x_i-s}\right)^2+O(s^{\ell+4}).
$$
Comparing degrees $\ell+2,\ell+3$ with $A D$ therefore gives
$$
 \frac{C}{u}=A d_{\ell+2}=b_{M-1}A_1^2,\qquad
 \frac1u\ge\frac{d_{\ell+3}}{d_{\ell+2}}
 =2A_2/A_1-1\ge 2A_1-1.
$$
Thus $b_{M-1}/C\ge4u/(1+u)^2\ge4r/(1+r)^2$. Combining with (4) and using $\ell>0$ implies
$$
 \frac{n-M+1}{M}=\sqrt{b_M/b_{M-1}}<\frac{1+r}{1-r},
 \quad r>\frac{\ell+1}{n+1}. \tag{5}
$$

Let $y_i$ list the $2M-1$ reciprocal parameters of $D$, with multiplicities, and let $\bar y$ be their average. For every $j$,
$$
 (j+1)d_{j+1}
 =\sum_{|\alpha|=j} y^\alpha \sum_i(\alpha_i+1)y_i
 \ge (j+2M-1)\bar y\,d_j . \tag{6}
$$
For the inequality, under probabilities proportional to $y^\alpha$, the means of $\alpha_i$ are ordered in the same way as $y_i$. This follows by pairing terms interchanging two indices. Apply the elementary sum inequality for two similarly ordered lists. Combining (5)–(6) at $j=\ell$ gives
$$
 L=\sum_{i=1}^M(x_i^{-1}-1)<\frac{2M-1}{n-1}=L_0. \tag{7}
$$

## 3. Five or more nodes

For $M\ge5$ evaluate mode $M$ at
$$
 D_0=2M+3,\qquad \delta=\frac{D_0}{n+3},\qquad s=1-\delta=\frac{\ell}{n+3}.
$$
Since $\prod x_i\ge e^{-L}$ and $Ls/\delta<1$, each $x_i$ exceeds $s$. The elementary product bound gives
$$
 \begin{aligned}
 |p_M(s)|
 &\ge e^{-L}\delta^M(1-Ls/\delta)\\
 &\ge e^{-L_0}\delta^M\frac{4+(2M-1)L_0}{D_0}
 \ge \frac4{D_0}\delta^M .
 \end{aligned}
$$
The last step uses $0<L_0<1$ and $e^{L_0}\le1+2L_0$.

For $t=1/(n+3)$, the inequality
$$
 \prod_{j=0}^{M-1}(1-(j+3)t)\,(1-D_0t)^{\ell/2}\ge e^{-D_0/2}
$$
follows by taking logarithms. Adding $D_0/2$ to the logarithm on the left gives
$$
 \sum_{r=1}^{\infty}\frac{t^r}{r}
 \left(\frac{D_0^{r+1}}{2(r+1)}-\sum_{j=0}^{M-1}(j+3)^r\right).
$$
The bracket for $r=1$ is positive by expansion. For $r\ge2$ use $(M+2)/D_0\le7/13$, $2M<D_0$ and $(r+1)(7/13)^r<1$.

Consequently
$$
 \binom nM s^{\ell/2}|p_M(s)|
 \ge \frac{4D_0^{M-1}}{M!}e^{-D_0/2}>\sqrt2.
$$
The last expression before the strict inequality increases with $M\ge5$, since its next-to-current ratio exceeds $2(1+2(M-1)/D_0)/e>1$. At five the check uses $e<2.72$, immediate from its series. As $b_M=2\binom nM^2$ here, mode $M$ alone gives $R_M(s)>4$. This contradicts (2).

## 4. Two through four nodes

The remaining elementary comparisons are in `support.py`, using integers and rational arithmetic only. For $M=2,3,4$ use the respective cutoffs $N=5,19,43$. Put
$$
 q_0=1,\qquad q_k(x)=\sum_{j=1}^k\binom{k-1}{j-1}\frac{(-x)^j}{j!}.
$$
The finite tests prove
$$
 \sum_{k=0}^{M-1}q_k(x)^2\le (1+x/N)^N,\qquad x\ge0.
$$
In detail let $a_j$ be the coefficients of the difference (right minus left) divided by $x$, of degree $D=N-1$. Substitute $x=z/(1-z)$ and multiply by $(1-z)^D$. The Bernstein coefficients are $a_j/\binom Dj$. Bisect at midpoints until all coefficients on each subinterval are positive. The two subinterval coefficient lists are the left and reversed right edges of the triangular array obtained by repeated neighboring averages, by the binomial theorem. The maximal depths for the three tests are $2,3,5$ with $3,4,6$ leaves.

For $n\ge N$, take $x=n(1-s)/s$ and in the modes $k<M$ use the trial polynomials
$$
 p_k^{\rm trial}(s)=s^k q_k(x)/q_k(-n).
$$
These are monic by the leading coefficient at infinity and $q_k(-n)\ge n^k/k!\ge\binom nk$. Hence the truncated trial sum is at most $2s^n(1+x/n)^n=2$, using monotonicity in $n$ of $(1+x/n)^n$ for fixed $x$. Extend by continuity to $s=0$. All modes $k\ge M$ can vanish on the proposed support. This contradicts $F_n>2$.

Finally let $2M<n<N$. Equation (6) with $\bar y\ge1$ gives
$$
 \frac{d_j}{d_{\ell+1}}\le
 \frac{\binom{j+2M-2}j}{\binom{n-1}{\ell+1}}\qquad(0\le j\le\ell+1).
$$
The necessary nonnegativity in (3) would imply for all $s\in(0,1)$
$$
 C\sum_{j=0}^{\ell+1}\binom{j+2M-2}{j}s^j
 \ge b_M \binom{n-1}{\ell+1}s^\ell(1-s).
$$
For each of the 46 remaining pairs the checker finds a strict violation at some $s=j/100$, $1\le j<100$. This completes the exclusion of smaller supports.

## Consequence for exact finite computation

The maximizing laws can in principle be computed by finite real algebra. With the proved support size, all modal Gram matrices for the lower adjustments are invertible. The normal equations, the equalities and inequality in (2) at $K=d$, and ordered positive masses summing to one give a real semialgebraic specification with a unique solution for the nodes and masses. Sufficiency follows because the same minimizing polynomials upper bound every competing law by their common support value. Quantifier elimination therefore gives algebraic numbers for each order. For larger orders the companion numerical calculation uses certified bounds without solving that algebraic system exactly.
