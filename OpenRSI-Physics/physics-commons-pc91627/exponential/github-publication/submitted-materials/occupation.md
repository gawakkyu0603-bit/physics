# Time cumulants and a superpolynomial upper bound

This section uses the model of [PC-91627, proposal 15868](https://github.com/OpenRSI-Foundation/physics-commons/issues/15868). Write $p=(\sqrt5-1)/2$, $a=p^2$ and $\zeta=4a$. Write $X_k(t)$ for the stationary root indicator at physical time $t/\zeta^k$, extended to all real times. In particular, each $X_k(t)$ has mean $p$.

**Claim.** For each integer $m\ge1$ there is a finite $C_m$, independent of the depth, such that for $T\ge1$
$$
 E\left(\int_0^T(X_k(t)-p)\,dt\right)^{2m}\le C_m T^m,\qquad
 q_k(T)\le C_m(1-p)^{-2m}T^{-m}.
$$
This gives a tail upper bound for the limiting probability at every polynomial order. Constants in this statement may depend arbitrarily on the order.

## 1. Pair decorrelation and small mixed cumulants

Let $c_k(t)$ be the correlation coefficient of $X_k(0),X_k(t)$ for $t\ge0$. One Boolean diamond transforms four independent input pairs of correlation $s$ to a pair of correlation
$$
 H(s)=\sum_{j=1}^4 b_j s^j,\qquad b_j\ge0,\quad
 \sum b_j=1,\quad b_1=4a^2,\quad H'(1)=\zeta .
$$
Indeed, take the orthonormal product basis of centered standardized input bits. The squared coefficients of the standardized output grouped by degree give the $b_j$, by independence across inputs. A child is pivotal precisely when its partner conducts and the other branch does not, of probability $p(1-p^2)=a$. This gives each linear coefficient. Summing the conditional variances in individual bits, normalized by $p(1-p)$, counts each squared coefficient with its degree and also equals the sum of pivotal probabilities. Thus $c_k(t)=H^{\circ k}(\exp(-t/\zeta^k))$. This is the two-time recursion related to [Alves et al., Theorem 4.1](https://arxiv.org/abs/2606.11503v1).

In particular $\sup_k c_k(t)\to0$. To see uniformity, take the branching process $N_j$ started at one with offspring probabilities $b_i$. Then $c_k(t)=E\exp(-t N_k/\zeta^k)$. The normalized process is a mean-one martingale with summable second moments of its increments, since the variance of increment $j+1$ is $\mathrm{Var}(N_1)\zeta^{-j-2}$. Its limit has mean one. The probability that it vanishes is a fixed point of $H$, hence zero. Almost surely $\inf_j N_j/\zeta^j>0$, which proves the assertion by dominated convergence.

All time samples are associated. At ordered times a refreshed bit has a transition probability for state one increasing in its previous state. Successive independent uniforms thus construct all samples by increasing functions of independent variables. Distinct bonds are independent and the root is increasing. For two disjoint lists of binary samples $U,V$, association gives
$$
 0\le \mathrm{Cov}(\prod U,\prod V)\le
 \sum_{u\in U,v\in V}\mathrm{Cov}(u,v).
$$
Apply association twice using that $\sum U-\prod U$ is increasing, and likewise for $V$. Products here and below allow repeated times. Consequently any fixed-order joint cumulant of products of finitely many samples tends uniformly to zero when the time groups are mutually far apart. Indeed each joint moment differs from the product of the individual group moments by a telescoping sum of these covariance bounds. The cumulant is polynomial in those moments and vanishes for independent groups.

## 2. Uniform integrability of higher cumulants

Fix an integer $M$. Group at most $M$ observation times into $r\ge2$ nonempty lists. Each list has form $t_i+D_i$ with $0\in D_i\subset[0,W]$. Set $Y_i=\prod_{s\in D_i}X_k(t_i+s)$. We prove by induction on $r$, for every fixed finite $W$, a bound on the absolute joint cumulant integrated in any proper subset of the $r$ anchors $t_i$ over the whole real line, uniformly in depth, offsets and the remaining fixed anchors. Denote the supremum at depth $k$ by $B_k(r,W)$, keeping $M$ fixed.

At each fixed depth these norms are finite. Across the largest consecutive gap in the sorted anchors all leaf clocks can be coupled to a fresh stationary copy, with failure probability at most $4^k\exp[-(\mathrm{gap}-W)_+/\zeta^k]$. This bounds the failure of factorization of all moments across that split and thus the cumulant, up to an order-dependent constant. The gap is at least the largest distance to one fixed anchor divided by $r-1$.

**Nearby anchors.** Fix a finite cutoff $D>W$. Where two anchors differ by at most $D$, merge their groups. The cumulant with those variables multiplied equals the original cumulant plus products of two cumulants, one for each part of a bipartition separating those two indices. This follows by expanding moments in partitions and retaining the partitions connected by the merge. The same connected-partition rule used below follows by the same expansion, since every partition decomposes uniquely over the partition it induces on the groups.

For $r=2$ use boundedness directly on this region. Otherwise the merged term has order $r-1$ and width at most $W+D$. Integrate with one of the two anchors and their difference if both are free, splitting by order, or keep the fixed anchor and integrate the difference if only one is free. The earlier of the two is the merged anchor. Its shift for fixed difference has unit Jacobian. If either anchor is fixed, the merged anchor is fixed for each such difference. If both are free, at least one other anchor is fixed. The induction hypothesis applies.

If both parts of a bipartition contain fixed anchors, integrate them separately by induction after dropping the proximity restriction. Otherwise use the part containing a fixed anchor for the outer integral. In the inner integral hold the other part's endpoint of the near pair fixed, integrate its remaining variables by induction, then integrate this endpoint over a range of length at most $2D$ about its partner in the outer integral. The resulting bound is uniform in the outer variables. Apply induction to the outer integral. Singleton factors are bounded by one. Thus the entire nearby contribution is bounded independently of $k$.

**Separated anchors.** Expand the top $h$ levels at once, for $k\ge h$. Each group variable is a multilinear polynomial in the observed bits of the $4^h$ independent subtrees, at times divided by $\zeta^h$. Use ordinary Boolean monomials. For each monomial and each subtree it uses, the corresponding variable is a product of a sublist of the group. In expanding the joint cumulant, retain only partitions of those variables connected on the $r$ groups, with each block contained in one subtree by independence. Each block then uses distinct group indices. For fixed $h,M$ there are finitely many terms with bounded coefficients. The sublist can be anchored at its earliest retained time. This translates the divided anchor by a fixed offset, leaves the width at most $W$, and preserves all fixed/free choices.

If all blocks have size below $r$, their product is integrable with a uniform bound. Starting at any fixed vertex, select successively intersecting blocks reaching at least one new vertex until all are reached. This is possible by connectedness. Bound unused factors by constants. In reverse order integrate just the newly reached free vertices in each block, holding at least one earlier vertex fixed, using the lower-order bound. All time rescaling costs at most $\zeta^{h(r-1)}$.

Suppose a block uses all $r$ groups. If another nonsingleton block occurs, bound that other cumulant by a quantity tending to zero as $D\to\infty$ for fixed $h,M,W$, by Section 1. Integrate the full block using $B_{k-h}(r,W)$ and bound all remaining factors by constants. The total coefficient of $B_{k-h}(r,W)$ from these terms can be made arbitrarily small after choosing $h$.

It remains to handle one full block with only singleton companions. For a fixed distinguished subtree, summing the singleton factors is exactly the conditional expectation polynomial of each group given that subtree's bits at the group's times. Only its nonconstant coefficients are used in the full block. Changing the entire supplied bit list changes this conditional expectation by at most $M a^h$: a difference requires that the distinguished subtree be pivotal at one of these times. At a single time the $h$ tests for pivotality use independent siblings, hence have probability $a^h$. Multilinear inclusion-exclusion on at most $M$ bits bounds the sum of absolute nonconstant coefficients by $C(M)a^h$, for example $C(M)=M3^M$. The bound holds on the full bit cube by defining the polynomial by substitution, even for repeated times.

Consequently these terms contribute at most
$$
 C(M)^r \left(4 a^r \zeta^{r-1}\right)^h B_{k-h}(r,W).
$$
For $r=2$ the base is $\zeta^3/4<1$, and each additional order multiplies it by $a\zeta<1$. First choose $h$ large enough for this coefficient to be below $1/4$. Then choose $D$ so that the other full-block coefficient is below $1/4$. The resulting recursion
$$
 B_k(r,W)\le C(M,r,W,h,D)+\tfrac12 B_{k-h}(r,W)
$$
proves the induction, using the finitely many smaller depths. The proof of the two-group case uses only the nearby bound and the full-block estimates.

## 3. From cumulants to persistence

Take singleton lists, $M=2m$ and $W=0$. The cumulant of each order from two to $2m$ of the time integral is $O_m(T)$ by fixing one anchor, integrating all the others by Section 2, then integrating the fixed anchor over $[0,T]$. Centering removes the first cumulant. The moment expansion now has at most $m$ blocks in any contributing term. This proves the moment bound. Continuous conduction forces the centered integral to equal $(1-p)T$, giving the stated tail.

The same argument yields a central limit theorem along arbitrary sequences $k,T\to\infty$. The covariance is uniformly integrable: its integral tail is uniformly small by a geometric contraction for $\zeta H(s)/s$ at sufficiently small $s$, since $\zeta H'(0)=\zeta^3/4<1$. Explicitly, beyond a fixed $R$, $c_k(\zeta u)=H(c_{k-1}(u))\le b c_{k-1}(u)$ for $k\ge1$, $u\ge R$, with $b<1/\zeta$. For $k=0$ enlarge $R$ to enforce the same estimate with $c_0$ on both sides. Iteration gives an integrable envelope. By the branching representation $c_k$ tends pointwise to $c$. Thus the variance after division by $\sqrt T$ converges to $2p(1-p)\int_0^\infty c(t)\,dt$, finite and positive. Higher normalized cumulants vanish and the Gaussian distribution is determined by its moments.
