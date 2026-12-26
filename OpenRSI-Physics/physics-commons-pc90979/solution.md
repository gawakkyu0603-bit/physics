# A power law for random magnetic flux on graphs with many cyclic blocks

**Yohtaro Soga** (Independent researcher)

**Partial result for [Physics Commons PC-90979](https://openrsi.foundation/openrsi-physics/commons/p/PC-090979/).**

At every positive disorder width, the requested bound holds if each biconnected block has bounded cycle rank, even after the addition of a bounded number of vertices per component. There is no bound on the number of original blocks, their sizes, the branching of their incidence tree subject to the given vertex degree bound, or the total cycle rank per connected component. In particular, this treats all cactus graphs and also closed rings of arbitrarily many triangles. A separate estimate for unrestricted graphs gives exponent $1.55$ for $W\ge16.244$.

## 1. Statements and scope

Take a finite simple undirected graph with $N$ vertices of degree at most eight. Use independent Haar unit phases on edges with conjugate reverse entries, and independent diagonal entries $V_i$ uniform on the centered complex square of side $W>0$, independent of the phases. Write $M=H-zI$, $G=M^{-1}$ and $F_z(u)=N^{-1}\mathbb E\#\{j:s_j(M)\le u\}$. Principal submatrices are almost surely invertible by the top diagonal monomial. Include bridges as two-vertex blocks.

**Theorem A.** For each $W>0$ and finite $h$, if every block $B$ satisfies

$$
 |E(B)|-|V(B)|+1\le h,
$$

then there exist $0<q\le 1$ and $A<\infty$, depending only on $W,h$, such that

$$
 \mathbb E|\det G_{I,J}|^q\le A^k
 \qquad (|I|=|J|=k,\quad |z|\le 9+W).
 \tag{1}
$$

Consequently $F_z(u)\le C_{W,h}u^{q/2}$ for every $0<u<1$ and every complex $z$. Outside the indicated disk $s_{\min}>1$ by the operator norm bound.

**Corollary.** The same conclusions hold when deletion of at most $d$ vertices per connected component suffices to meet the block hypothesis. The constant may also depend on $d$, and the same exponent works. For example take a cycle of length $l\ge3$ and give each of its edges a separate third vertex completing a triangle. This graph has a single block of rank $l+1$. Deleting one original vertex leaves a chain of triangles with pendant edges.

**Theorem B.** For every graph in the question and $1\le p<2$, let

$$
 d_p=\frac{8\,2^{p-2}}{2-p}\int_0^{\pi/4}(\cos t)^{p-2}\,dt,
 \qquad b_p=d_p W^{-p}.
$$

If $7b_p<1$, then

$$
 \frac1N\mathbb E\sum_j s_j(M)^{-p}
 \le b_p+\frac{8b_p^2}{1-7b_p},
 \qquad F_z(u)\le \left(b_p+\frac{8b_p^2}{1-7b_p}\right)u^p .
 \tag{2}
$$

For $p=31/20$ the exact sufficient condition is $W>(7d_p)^{1/p}$, with right side about $16.2437003841$. A rounded sufficient condition is $W\ge16.244$.

Zhang and Cui [1, Sections 3–10] proved a logarithmic bound in general, a power for bounded cycle rank per component, a linear estimate for gauge-real hopping, and a linear estimate at $W>14\sqrt{\pi}$ even with fixed phases. Their target for a power estimate was (1). To reach it on graphs with extensive cycle rank, we combine their one-block estimates with a planar version of a Kunz–Souillard transfer argument [2]. A long string of blocks could accumulate magnetic asymmetry. We show that averaging at its articulation vertices suppresses transmission faster than the cost of this asymmetry at small fractional exponents. Branching then costs only a constant per marked vertex. Theorem B uses the independent phases explicitly. **The case of unrestricted block rank at general widths remains open here.**

## 2. Input on one block

We record the estimates from [1] with the conditioning needed below. In any subgraph of a block let the diagonal be $V_i+a_i$, with arbitrary fixed complex shifts. Write $R$ for its inverse. There is a constant $C=C(W,h)$ with

$$
 \mathbb E|\det R_{P,Q}|^{\theta}\le C^{|P|},
 \qquad |P|=|Q|,\qquad \theta=1/16 .
 \tag{3}
$$

Here and below constants may increase from line to line. The following details justify uniformity in the shifts. Repeated principal deletion and the scalar bound $\sup_a\mathbb E|V_i+a|^{-1}\le 2\sqrt\pi/W$ bound the first moment of any principal inverse minor of size $l$ by $(2\sqrt\pi/W)^l$. Indeed the complementary determinant ratio telescopes and each pivot is a fresh diagonal variable plus a shift independent of it.

For $S=P\cup Q$, $r=|S|>0$, the deterministic inequality of [1, Section 4] gives

$$
 |\det R_{P,Q}\det R_{Q,P}|
 \le 2^{r-1}\sum_{K\subseteq S}|\det R_{K,K}|^2.
$$

It follows by applying the degree-two capacity estimate of Gurvits [3, Theorem 2.4] to $\det(X+D^*XD)$ with $D=R_{S,S}$ and positive diagonal variables $X$. This homogeneous polynomial is stable by positivity of the Hermitian part for variables in the right half-plane. Cauchy–Binet gives the principal sum as its square-free coefficient and the two opposite terms after division by $\det X$ bound the capacity below by twice the product when $P\ne Q$. The case $P=Q$ is direct. Thus the expected geometric mean of the two minor magnitudes is at most $C^r$.

For the log ratio $D_0$ of the two magnitudes, conditional on all diagonals, [1, Sections 5–6] gives

$$
 \mathbb E_{\rm phases}e^{sD_0}\le \exp(1536h s^2),\qquad |s|\le 1/16 .
 \tag{4}
$$

Indeed gauge fixing leaves at most $h$ independent phases. The common denominator cancels by Jacobi's identity. Each remaining determinant has Laurent degrees between $-1$ and $1$ in each phase. Transposition by phase conjugation exchanges the two numerators, so their log difference is centered. If both vanish identically set the difference to zero.

Here is the one-phase resampling argument of [1] for completeness. For a Haar phase $\zeta$ and root $a$ let $L_a=\log(2\max(1,|a|)/|\zeta-a|)$. Then $\mathbb E e^{L_a/2}\le6$. For $|a|\ge2$ this is immediate, and otherwise a disk of radius $d<1$ captures at most a fraction $2d$ of the circle. Hence $\mathbb P(L_a>t)\le\min(1,8e^{-t})$ in the latter case. Multiplying by $\zeta$ before factorization yields at most two roots per determinant. Log integrability follows by induction on the variables, using the leading coefficient for the lower bound and compactness for the upper bound. Resampling one phase changes $D_0$ by at most the sum of four absolute differences of corresponding $L_a$ values. Each difference has exponential moment at $1/2$ at most 12, so the absolute change has exponential moment at $1/8$ at most 12 by Hölder. A Doob martingale increment $Y$ for successive phase revelation is a conditional average of that change with sign. Jensen gives the same absolute exponential bound given the past. Conditional centering and Taylor expansion bound its conditional moment at $s$ by $1+12\sum_{j\ge2}(8|s|)^j\le e^{1536s^2}$. This proves (4) by iteration. Cauchy–Schwarz applied to the geometric mean to power $\theta$ times $e^{\theta D_0/2}$ proves (3), absorbing the fixed phase cost into $C^{|P|}$ for $|P|\ge1$.

**Eliminating a block.** Select $m\ge1$ vertices of a block as ports. At every other vertex allow an arbitrary shift as above. At the ports omit the diagonal, to be added separately. Eliminate all nonports $D$ to get the contribution

$$
 B=H^{\rm hop}_{P,P}-H_{P,D}R H_{D,P},
 \qquad R=M_{D,D}^{-1}
$$

with the specified diagonal shifts on $D$. Every square minor of $B$ has $\theta$-moment at most $C^m$. To see this, expand the minor of the sum by row and column subsets, then use Cauchy–Binet twice. There are at most $8m$ distinct interior neighbors of ports, so at most $2^{2m+16m}$ choices of subsets. Each hopping minor of order $l$ is bounded by $8^l$ by the norm bound. Use subadditivity at exponent $\theta$ and (3). This also covers one-port contributions from entire branches. Removing the first block of such a branch leaves disjoint subbranches attached at individual vertices. Conditional on these subbranches, their elimination only shifts the remaining interior diagonals, independently of the first block's variables.

For a two-port block denote its forward and reverse off-diagonal contributions by $b,c$. Then

$$
 D_B=\log|b|-\log|c| \quad\text{satisfies (4)}.
 \tag{5}
$$

In fact the two numerators after multiplication by the interior determinant are opposite bordered minors of the original block matrix. Gauge changes preserve their magnitudes. Their denominator cancels, and the same conditional argument applies. Almost surely $bc\ne0$: a simple path between the ports gives a nonzero term in the bordered determinant, distinguished by its oriented phases and the diagonal monomial on vertices off the path. This polynomial argument can be made before gauge fixing and after conditioning on the decorations. It uses the fresh interior site variables.

## 3. A planar transmission estimate

Fix complex nonzero $\lambda_1,\ldots,\lambda_{n-1}$ and arbitrary complex $a_i$. On $n$ fresh independent sites put

$$
 X_1=V_1+a_1,\qquad X_{j+1}=V_{j+1}+a_{j+1}-\lambda_j/X_j,\qquad
 Z=\frac{\prod_{j=1}^{n-1}|\lambda_j|^{1/2}}{\prod_{j=1}^n|X_j|}.
$$

**Lemma.** For each $0<L<\infty$ there are $C_W<\infty$ and $0<\rho=\rho(W,L)<1$ such that

$$
 \mathbb E Z\le C_W \rho^{g/2},
 \qquad g=\#\{j: j\ {\rm even},\ 2\le j\le n-2,\ |\lambda_j|\le L\}.
 \tag{6}
$$

The estimate is uniform in all shifts and imposes no lower bound on any $|\lambda_j|$.

**Proof.** Work in $L^2(\mathbb C,d^2x)$. Write $C_a$ for convolution with the uniform density of the square translated by $a$. For $T_\lambda(x)=-\lambda/x$, put

$$
 (U_\lambda f)(y)=\frac{|\lambda|}{|y|^2} f(-\lambda/y).
$$

This is unitary, since the area Jacobian of $T_\lambda$ is $|\lambda|^2/|x|^4$ and $T_\lambda$ is an involution. We claim that

$$
 \sup_{a,b,\ 0<|\lambda|\le L}\|C_b U_\lambda C_a\|_{2\to2}\le\rho<1 .
 \tag{7}
$$

Indeed any sequence $f_l$ of norms at most one with $\|C_{a_l}f_l\|_2\to1$ has Fourier mass concentrating at the origin. For each $\delta>0$, the square's sinc factors bound the multiplier magnitude by $1-\epsilon_\delta<1$ on $|\xi|\ge\delta$, independently of translation. Plancherel gives the concentration. Both $f_l$ and $C_{a_l}f_l$ consequently have $L^2$ mass tending to zero on every fixed disk. The low frequency piece has supremum norm $O(\delta)$ by Cauchy–Schwarz, and the rest tends to zero in $L^2$ for fixed $\delta$.

If (7) failed, a sequence approaching norm one would have this escape property both for $C_{a_l}f_l$ and for the inputs $U_{\lambda_l}C_{a_l}f_l$ of the final convolution. But the latter have asymptotically all their squared norm in $|y|\le L$, since $|x|\ge1$ maps there. This is a contradiction.

Now let $f_j$ be the density of the law of $X_j$ weighted by $\prod_{i<j}(|\lambda_i|/|X_i|^2)$. These positive measures need only be locally finite. By change of variables and Tonelli,

$$
 f_1(x)=W^{-2}{\bf1}_{a_1+[-W/2,W/2]^2}(x),\qquad
 f_{j+1}=C_{a_{j+1}} U_{\lambda_j} f_j .
$$

The extra factor in the weighted law is the square root of the inversion Jacobian at the input, giving exactly $U_{\lambda_j}$. For $n\ge2$, use (7) on the disjoint pairs $C_{a_{j+1}}U_{\lambda_j}C_{a_j}$ counted by $g$ in the product through $f_{n-1}$. All remaining maps have norm at most one. Thus $\|f_{n-1}\|_2\le W^{-1}\rho^g$. The last convolution gives $\|f_n\|_2\le W^{-1}\rho^g$ and $\|f_n\|_\infty\le W^{-2}\rho^g$. These last two bounds also hold for $n=1$.

The weight $|x|^{-3/2}$ is integrable on the unit disk and square integrable outside it. Therefore

$$
 \mathbb E Z\le
 \left(\int_{\mathbb C}|x|^{-3/2} f_n(x)\,d^2x\right)^{1/2}
 \left(\mathbb E|X_n|^{-1/2}\right)^{1/2}
 \le C_W \rho^{g/2}.
$$

The first inequality is Cauchy–Schwarz, and the second factor is bounded by averaging the final fresh site. This proves (6).

## 4. Long chains of blocks

Consider a path of blocks joining retained sites $0,n+1$ through $n$ intermediate articulation sites. Each block $j$ between $j$ and $j+1$, $0\le j\le n$, contributes a two-port matrix as in Section 2, with entries $b_j,c_j$ in the forward and reverse directions. Include arbitrary dangling branches at interior vertices. Their effects on the intermediate articulation sites enter the diagonal shifts. The two external site diagonals are omitted.

The contributions of different blocks are independent because their edge sets and eliminated interiors are disjoint, and they share no included site variable. Branches at the intermediate articulation sites also use disjoint variables. Conditional on all these contributions, the intermediate diagonal entries have the form $V_i+a_i$ with the $V_i$ fresh. For $n\ge1$ their tridiagonal matrix $K$ has determinant $\prod X_i$ with $\lambda_j=b_jc_j$ in Section 3. Eliminating them gives forward entry

$$
 S_{0,n+1}=(-1)^n\frac{\prod_{j=0}^n b_j}{\prod_{i=1}^n X_i},\qquad
 |S_{0,n+1}|=|b_0b_n| Z
 \exp\left(\tfrac12\sum_{j=1}^{n-1}D_j\right)
 \tag{8}
$$

where $D_j=\log|b_j|-\log|c_j|$. The corner cofactor formula gives the first equality. The reverse expression interchanges $b,c$ and negates the sum.

Choose $L$ so that $\mathbb P(|b_j c_j|\le L)\ge1/2$ uniformly. This follows from (3) and the two-port estimate by bounding each entry separately. Use (6) with this $L$. For $0<s\le\theta$, conditional Jensen on $Z^s$, independence of the two end blocks from the interior blocks and Cauchy–Schwarz give

$$
 \begin{aligned}
 \mathbb E |S_{0,n+1}|^s
 &\le C\left(\mathbb E e^{s\sum_{j=1}^{n-1}D_j}\right)^{1/2}
            \left(\mathbb E \rho^{s g}\right)^{1/2}\\
 &\le C e^{768h(n-1)s^2}
 \left(\frac{1+\rho^s}{2}\right)^{m/2},
 \qquad m=\max(0,\lfloor(n-2)/2\rfloor).
 \end{aligned}
 \tag{9}
$$

In the second line (5) applies to each block and the $m$ candidate events counted in $g$ are independent. There is no independence assumption between a block's log ratio and its effective hopping size. Since $m=n/2+O(1)$, the exponential rate on the right is

$$
 768h s^2+\tfrac14\log((1+\rho^s)/2).
$$

Its derivative at zero is $\log(\rho)/8<0$. Fix $0<s\le\theta/2$ small enough that this rate is negative. This gives a uniform $s$-moment, even exponential decay in $n$, in both directions.

Each diagonal of the resulting two-port contribution also has bounded $s$-moment. At the left it is the original left block contribution minus $b_0 c_0(K^{-1})_{11}$. Conditional averaging over $V_1$ bounds the $s$-moment of the inverse diagonal by a constant, regardless of all block contributions. Cauchy–Schwarz bounds the product moment since $2s\le\theta$. The other end uses $V_n$. The case $n=0$ is a single block already covered in Section 2. By the two-term determinant formula and Cauchy–Schwarz, **every minor of the chain contribution has a uniformly bounded moment at exponent $r=s/2$**.

## 5. Reduction to finitely many retained sites per marked site

It suffices to work in a connected graph. Put $T=I\cup J$ with $1\le |T|\le2k$. The bipartite incidence graph of sites and blocks, with one edge per membership, is a tree. Indeed the usual block-cut tree acquires the non-articulation sites as leaves. A singleton graph is immediate. Take the minimal subtree containing the marked sites $T$. For one mark use just that site.

Retain all marked sites and all site nodes of degree at least three in the subtree. For every block node of degree at least three in the subtree, also retain **all its neighboring sites in the subtree**. Denote the retained set by $P$. All leaves are marked. Hence the sum of $\deg-2$ over nodes of degree at least three is at most $|T|$ and their degree sum is at most $3|T|$. In particular $m=|P|\le5|T|$. The remaining portions between retained sites consist of individual branching blocks and chains whose block nodes all have subtree degree two. This follows by following each unused incidence edge from a retained site until the next retained site, except for the branching blocks already singled out.

Eliminate every site outside $P$. The Schur complement $A$ is the sum of the retained diagonal $\operatorname{diag}(V_i-z)$ and the following contributions, each supported at its ports.

* A branching block uses its retained neighbors as ports. All vertices of that block outside the subtree carry only dangling branches, which shift their diagonals.
* A chain uses its two retained endpoints. All subtrees off its interior are included in that chain.
* Each remaining branch incident at a retained site contributes a one-port term.

These terms use disjoint independent random variables, since every edge belongs to one block and no port's site variable is included in a term. This decomposition also follows directly from the diagonal block structure on eliminated regions after separating the retained sites. Each site is a port of at most eight terms by the degree bound. For a term with $d$ ports the $r$-moment of every minor is at most $C^d$ by Sections 2 and 4.

For clarity, write $A=\operatorname{diag}(V_i-z)+B$ with $B$ the sum of these terms. Every minor of $B$ has $r$-moment at most $C^m$. In the determinant expansion, assign each chosen row and column to an incident term. The number of assignments is at most $8^{2m}$. Only assignments giving equal row and column counts in each term contribute, and their signed products of determinants follow by grouping permutations within terms. Independence gives a moment bound $C^{\sum d}\le C^{8m}$ per assignment. Use subadditivity. This argument avoids any factorial loss at a block with many ports.

For $|z|\le9+W$ the diagonal magnitudes are bounded by $9+2W$. Expanding the complementary minor $\det A_{P\setminus J,P\setminus I}$ along the diagonal therefore gives an upper bound $Y(B)$ for its magnitude, independent of the retained site variables, with $\mathbb E Y(B)^r\le C^m$. Explicitly sum the absolute complementary minors of $B$ after deleting a common subset of the row and column indices, weighted by $(9+2W)$ to the size of that subset. There are at most $2^m$ choices.

The denominator satisfies $\mathbb E[|\det A|^{-r}\mid B]\le C^m$ by sequential diagonal averaging as in Section 2, or by integrating each affine determinant with coefficient the next principal minor. All these minors are almost surely nonzero by their top monomials. Since $G_{P,P}=A^{-1}$, Jacobi gives

$$
 \mathbb E|\det G_{I,J}|^r
 \le\mathbb E\!\left[Y(B)^r\,\mathbb E(|\det A|^{-r}\mid B)\right]
 \le C^m\le A_0^k .
$$

For disconnected graphs the determinant vanishes unless each component has equal numbers of selected rows and columns. Otherwise it factors in absolute value, and independence finishes (1) with $q=r$.

As in [1, Section 7], Cauchy–Binet and subadditivity now give

$$
 \mathbb E\det(I+u^2G^*G)^{q/2}
 \le\sum_{k=0}^N {N\choose k}^2(A_0u^q)^k
 \le (1+\sqrt{A_0}\,u^{q/2})^{2N}.
$$

Every singular value at most $u$ contributes at least $\log 2$ to the log determinant before taking the power. Jensen's inequality thus yields $F_z(u)\le4\sqrt{A_0}u^{q/2}/(q\log 2)$. This proves Theorem A. The proof uses a fixed finite $h$ at (3), (5) and (9), so increasing the block ranks without a bound would lose control of the exponent.

**Proof of the corollary.** Work component by component. Retain $P=I\cup J\cup D$, where $D$ is a deletion set of size at most $d$. For $k\ge1$, $m=|P|\le(2+d)k$. The induced graph outside $P$ still satisfies the original block hypothesis, because each surviving cycle-containing block lies inside an original block of the graph with $D$ deleted, and cycle rank cannot increase upon restriction. The inverse of this exterior principal matrix therefore satisfies (1), including for disconnected exteriors. Apply the port calculation of Section 2 to the entire graph with ports $P$, using (1) in place of (3). There are at most $8m$ exterior neighbors, so all minors of the resulting contribution $B$ have $q$-moment bounded by $C^m$. The diagonal expansion and denominator estimate of Section 5 now give (1) on the enlarged class, with a changed constant. This argument costs no loss in $q$.

## 6. Unrestricted graphs at stronger disorder

For $1\le p<2$, $\sup_a\mathbb E|V_i-a|^{-p}=b_p$. Indeed the integral over the square is maximized at its center by centering one coordinate interval at a time for an even decreasing integrand in that coordinate. Polar integration over eight congruent sectors gives $d_p$.

Use $G^{(i)}$ for the inverse after deleting site $i$, and let $R_i$ denote the Euclidean norm of row $i$ of $G$. The Schur row identity gives

$$
 R_i^p=|G_{ii}|^p\left(1+
 \left\|\sum_{k\sim i} U_{ik}G^{(i)}_{k,:}\right\|_2^2\right)^{p/2}.
$$

First integrate $V_i$ at fixed incident phases, replacing $|G_{ii}|^p$ by the upper bound $b_p$. The reduced inverse is independent of those phases. Now use concavity at $p/2$, cancellation of all cross terms under independent phases, and subadditivity to get

$$
 \mathbb E R_i^p
 \le b_p\,\mathbb E\left(1+\sum_{k\sim i}\|G^{(i)}_{k,:}\|_2^2\right)^{p/2}
 \le b_p\left(1+\sum_{k\sim i}\mathbb E\|G^{(i)}_{k,:}\|_2^p\right).
$$

Iteration counts only self-avoiding paths. At most $8\cdot7^{l-1}$ paths have length $l\ge1$ from a given site, yielding the constant in (2). Finally

$$
 \sum_j s_j(M)^{-p}=\operatorname{Tr}\left[(GG^*)^{p/2}\right]
 \le\sum_i ((GG^*)_{ii})^{p/2}=\sum_i R_i^p
$$

by scalar Jensen in the spectral decomposition. Markov's inequality proves (2). The numerical width is a sufficient threshold from this argument and has no asserted interpretation as a transition.

## References and checks

1. X. Zhang and Z. Cui, [Small singular values with random magnetic flux, pinned text](https://github.com/DelicateNorman/flux-singular/blob/cc4150ca1c835bd38377df63eda2d7716cd5dbe5/proof.md), Sections 3–10 and 12–14, associated with [proposal #8774](https://github.com/OpenRSI-Foundation/physics-commons/issues/8774).
2. V. Bucaj, [The Kunz–Souillard approach to localization for Jacobi operators](https://files.ele-math.com/articles/oam-12-67.pdf), *Operators and Matrices* **12** (2018), 1099–1127, Section 4, especially Corollary 4.8. The two-step contraction there concerns a real Jacobi setting. Section 3 above proves the planar estimate used here directly.
3. L. Gurvits, [Van der Waerden/Schrijver-Valiant like conjectures and stable homogeneous polynomials](https://arxiv.org/abs/0711.3496v2), Theorem 2.4.

Run the accompanying Python script with NumPy and SciPy to check finite Schur and minor identities, the planar inversion Jacobian, the row-norm inequalities and the numerical threshold. The analytic estimates establish the uniform claims. The finite checks alone do not do so.
