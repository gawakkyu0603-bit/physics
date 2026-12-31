# A separate obstruction for optical tests with many two-photon completions

This gives a sufficient condition for the desired lower bound on general, possibly nonflat, mixtures. It also identifies a matrix-rank consequence that any counterexample would have to satisfy.

Use the notation of [the proposers' sections 1–3](https://github.com/DelicateNorman/one-sided-photon-symmetry/blob/de01a73a243ed8b0b9c080d7245b10c290588418/proof.md). Put $m=N(N-1)$ and let $T_1,T_2$ denote the traces of minimal acceptance on the nonsymmetric parts of the one-tag and two-different-tag spaces. Their dimensions are $N-1$ and $m-1$. For any randomized test with worst-case error $\delta$,

$$
 \mathbb E T_1\le(N-1)\delta,\qquad \mathbb E T_2\le(m-1)\delta.
$$

Indeed one-sidedness forces acceptance whenever the all-equal amplitude is nonzero, almost surely over the network. Restricting to these outcomes minimizes the effect in operator order. Both traces omit the one-dimensional symmetric line.

Write $p_{ri}=|U_{ri}|^2$ and $d_i=\|p_{\cdot i}-\mathbf1/N\|_2$. Then $D=\sum_i d_i^2\le T_1$. To recall why, for a fixed output row $r$ let $X_i(s)$ be the one-tag amplitude for input $i$ exiting at $r$ and total occupation $s$. These are orthogonal as vectors indexed by $s$ by unitarity on the remaining missing-input states, and $\|X_i\|^2=p_{ri}$. Their sum $v(s)=\sqrt{s_r}c_s$ has norm one by row normalization, with $c_s$ the all-equal amplitude. Thus on the accepted set the inner product of $X_i-v/N$ with $v$ is $p_{ri}-1/N$. Summing Cauchy–Schwarz over $i,r$ gives $D\le T_1$.

For an occupation $b$ of $N-2$ photons, let $R_b$ be the symmetric matrix with zero diagonal and entries $c_{ij}(b)$ for $i\ne j$. This is the amplitude for the all-equal input with inputs $i,j$ omitted. Put $B_b=UR_b U^{\mathsf T}$. Annihilating two output photons gives

$$
 (B_b)_{rt}=\sqrt{(b_r+1)(b_t+1+\mathbf1_{r=t})}\ c_{b+e_r+e_t}.
$$

In particular its nonzero entries identify the allowed ordered completions. For two orthogonal tags output in rows $r,t$ the probability at $b$ is $p_{ri}p_{tj}|c_{ij}(b)|^2$, with no extra multiplicity even at equal rows because the tags are different. Hence

$$
 1+T_2=\sum_{b,i\ne j}|c_{ij}(b)|^2
             \sum_{(r,t):(B_b)_{rt}\ne0}p_{ri}p_{tj}.
 \tag{1}
$$

For each $b$ choose a matching of size $L_b$ in the bipartite support of $B_b$. One can always take $L_b\ge\mathrm{rank}\,R_b$, since some minor of that order has a nonzero permutation term. Define

$$
 \rho(U)=\frac1{Nm}\sum_b L_b\|R_b\|_F^2\ \in[0,1].
$$

**Theorem 2.** Every test satisfies

$$
 \mathbb E\rho(U)
 \le\frac{1+(m-1)\delta}{N-1}+2\sqrt{(N-1)\delta}.
 \tag{2}
$$

In particular a sequence with $\delta=o(1/N)$ must have vanishing mean normalized matching size, and hence vanishing mean normalized rank, with the indicated weights. If all matrices have full matchings whenever $R_b\ne0$, the stronger exact bound is

$$
 \delta\ge\frac{N-2}{m-1+(N-1)^2}.
 \tag{3}
$$

For flat networks with this matching property the denominator improves to $m-1$.

**Proof.** Write $a_i=\|p_{\cdot i}-\mathbf1/N\|_1$. A single matching contributes at least $L_b/N^2-(a_i+a_j)/N$ to the inner sum of (1). Indeed truncate each factor from above at $1/N$, expand the product and drop the nonnegative product of deficits. No row or column occurs twice. By normalization $\sum_b|c_{ij}(b)|^2=1$. Since $\sum_i a_i\le N\sqrt D$, summing gives $1+T_2\ge(N-1)(\rho-2\sqrt D)$. Take expectations and use Jensen's inequality.

For a complete matching, sum instead over a permutation of the rows. The two first-order deviations from uniform cancel exactly, so the contribution is at least $1/N-d_i d_j$. Summing gives $1+T_2\ge N-1-(N-1)D$ since $\sum_{i\ne j}d_i d_j\le(N-1)D$. This proves both remaining assertions.

## 1. An arithmetic full-rank criterion

Suppose $N=p$ is an odd prime. Assume that after rescaling individual rows and columns by nonzero complex constants the network entries belong to a subring of $\mathbb C$ with a homomorphism to a field of characteristic $p$ under which all these entries map to one. Then $\mathrm{rank}\,R_b=N$ for **every** $b$.

Indeed multiply $R_b$ by $\sqrt{\prod_r b_r!}$ to obtain off-diagonal permanents of the matrix of output rows repeated with multiplicities $b_r$, with columns $i,j$ deleted. Under the rescaling the row factors give a common nonzero multiplier. The column factors give another common nonzero multiplier and an invertible diagonal congruence. Thus we can compute rank using the rescaled permanents. Reducing them to the field gives $(p-2)!(\mathbf1\mathbf1^{\mathsf T}-I)$, invertible there since $(\mathbf1\mathbf1^{\mathsf T})^2=0$ in characteristic $p$ and $(p-2)!\ne0$. Consequently the original determinant was nonzero. This proves (3) for every mixture satisfying the criterion almost surely.

For example, after rescaling, entries may be arbitrary $p^a$-th roots of unity. The ring $\mathbb Z[\zeta_{p^a}]$ maps to $\mathbb F_p$ by $\zeta_{p^a}\mapsto1$ since the cyclotomic polynomial takes value $p$ at one. These networks are flat before a common normalization if no unequal rescaling is used. The criterion also allows nonflat networks. For instance start with a normalized prime Fourier matrix and premultiply by a rotation on two rows with entries $(1-p^2)/(1+p^2)$ and $\pm2p/(1+p^2)$ on the appropriate diagonal and off-diagonal positions. After common rescaling the reduction is still all ones because $1+p^2$ maps to one. Thus the argument does not need exact rejection of one-tag superpositions.

The arithmetic hypothesis is sufficient only. No assertion that it is automatic or that the conclusion extends from a dense family by continuity is used. Exact optical suppression can change discontinuously.

## 2. A small exception in the abelian-projector class

For $N=6$ the optimal error for mixtures of abelian invariant projectors, including dominating effects as in [Theorem 1](proof.md), is exactly $1/5$. This statement concerns only the restricted class.

To see the lower bound, enlarge any abelian permutation group to the product of its regular quotients acting independently on its point orbits. This is a supergroup, so the enlarged group's invariant projector is smaller in positive semidefinite order. For $h\ge3$ point orbits the standard-sector fraction is $(h-1)/5\ge2/5$. For $h=1$ the only abelian group of order six is cyclic. For $h=2$ the orbit sizes are $5+1$, $3+3$, or $4+2$, with the four-point regular quotient cyclic or Klein. For these possibilities the two sector fractions are

| Product | $(5,1)$ | $(2,2,2)$ |
|---|---:|---:|
| $C_6$ | $0$ | $2/5$ |
| $C_5\times C_1$ | $1/5$ | $1/5$ |
| $C_3\times C_3$ | $1/5$ | $1/5$ |
| $C_4\times C_2$ | $1/5$ | $1/5$ |
| $(C_2\times C_2)\times C_2$ on $4+2$ points | $1/5$ | $2/5$ |

For reproduction, a permutation with cycle lengths $l_i$ contributes the word-count polynomial $\prod_i(x_1^{l_i}+x_2^{l_i}+x_3^{l_i})$. Average over the cyclic powers on each block and multiply across blocks. For the regular Klein action on four points the average is $[(x_1+x_2+x_3)^4+3(x_1^2+x_2^2+x_3^2)^2]/4$. Apply (1) of the main proof and divide by (2). The routine six in [check.py](check.py) performs this calculation exactly.

In every case the two sector fractions sum to at least $2/5$, also after mixing. This forces worst-case acceptance at least $1/5$. Conversely the two three-port Fourier blocks with uniform input relabeling have fractions $1/5,0,1/5,1/5,1/9,1/5$ for shapes $(2,2,2),(3,2,1),(3,3),(4,1,1),(4,2),(5,1)$ respectively, giving equality. The general parity mixture of Theorem 1 would give $7/30$ at six, so this separate choice is needed.
