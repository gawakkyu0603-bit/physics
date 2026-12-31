# A sharp dimension and parameter bound for the filtered Werner cone

## Scope and notation

This is a partial result for [PC-91613, proposal #15866](https://github.com/OpenRSI-Foundation/physics-commons/issues/15866). It answers the first auxiliary question in [Jung, Open Questions (1)](https://zenodo.org/records/25730577/files/Jung_2026_johnston-lovitz-abs-undistill.pdf) about [Johnston and Lovitz (JL), Appendix A](https://arxiv.org/pdf/2612.34897). It limits a sufficient method for absolute undistillability. A state outside a preparation cone need not be distillable. No assumption on undistillability of any Werner state is needed for the cone estimates.

Let the output be $\mathbb C^d\otimes\mathbb C^n$ with $3\le d\le n$. Write $\Gamma$ for transposition on the second factor. Interchanging the convention for $\Gamma$ in JL amounts to a full transpose. Denote the flip on two copies of $\mathbb C^D$ by $F_D$ and suppress the positive normalizing scalar on $I-tF_D$. For a positive input $Z$ take all local filters
$$
            (A\otimes B)Z(A\otimes B)^* .
$$
Let $K_{d,t}$ be their closed convex cone for $Z=I-tF_d$. This is the cone used in JL's Lemma 10. For general resource dimensions and collections see the second part of this paper. For a cone $K$ define
$$
 h(K)=\sup\{\|W\|_1:W=W^*,\quad {\rm Tr}\,W=1,\quad
                   {\rm Tr}(WX)\ge0\text{ for all } X\in K\}.
$$
Here $\|\cdot\|_1$ is the trace norm. Write $K_{k,t}^{+}$ for the larger closed convex cone allowing all of the following generators.

* Arbitrary positive operators with positive partial transpose (PPT).
* Filtered products of at most $k$ inputs $I-t_i F_{D_i}$ with arbitrary local dimensions and $0\le t_i\le t$. The two filters may act jointly on all the respective local inputs.

This enlargement is used solely to strengthen the obstruction. No assertion of undistillability of arbitrary mixtures in the enlargement is made.

## Result

For $0\le t\le 1/2$, put $L(d,t)=d/\sqrt{\max(1,dt)}$. Then
$$
     c L(d,t)\le h(K_{1,t}^{+})\le h(K_{d,t})\le 2 L(d,t) .       \tag{1}
$$
Here and below the constants are independent of $n$. The same orders hold with $K_{k,t}^{+}$ for any fixed $k\ge1$, with a lower constant depending only on $k$. More precisely set
$$
 \tau=\frac12\left[\left(\frac{1+t}{1-t}\right)^k-1\right],
 \qquad r=\min(d,\max(1,\lceil d\tau\rceil)).
$$
Then
$$
 h(K_{k,t}^{+})\ \ge\ \frac{d\sqrt r}{160(2r+128d\tau)}.           \tag{2}
$$
In particular for a single Werner input even the conjectural choice $t=1/2$ cannot yield a dimension-independent neighborhood via this method. In Jung's parametrization $t=(dp+1)/(d+p)$ the order for $1/d\ll p\le (d-2)/(2d-1)$ is $\sqrt{d/p}$, larger than the order $1/p$ of the invariant witness. For fixed positive $p$ in this range the witnesses below necessarily break the symmetry in large dimension.

For orientation, a fixed-parameter obstruction for single inputs can also be approached through Schmidt number. Each Werner input above has Schmidt number at most two, since it is a positive combination of the identity and the antisymmetric projector, which is a sum of projectors on vectors of Schmidt rank two. In particular the Gaussian mean-width estimates in [Szarek, Werner and Życzkowski, §4](https://arxiv.org/abs/1010.1485) and the argument in [Huber, Lami, Lancien and Müller-Hermes, §IV](https://arxiv.org/abs/1802.04975) already imply a lower order of at least $\sqrt d$ for this restricted cone without the PPT summands. Indeed, on square outputs a traceless Gaussian Hermitian matrix $G$ can simultaneously have Hilbert-Schmidt norm at least a constant times $d^2$, operator norm at most a constant times $d$, and maximum $M$ on normalized vectors of Schmidt rank at most two of order at most $\sqrt d$. The witness $(MI-G)/(d^2 M)$ then has trace norm at least a constant times $\sqrt d$ minus one by the Hilbert-Schmidt and operator bounds. We do not claim this fixed-parameter consequence as new. This observation loses the dependence on $t$. The construction here controls that dependence and survives addition of the full PPT cone.

## 1. The upper bound and the exact meaning of the ceiling

Every cone considered contains all product projectors. A nonzero dual element therefore has positive trace, by averaging on product vectors and using that their projectors span. For $W$ in the defining supremum of $h(K_{d,t})$, JL's Lemma 11 and the filter calculation in their Appendix A, (A5), give
$$
 h^2+(d+1)((h-d+1)_+^2-1)\le d/t,\qquad h=\|W\|_1
$$
when $t>0$. That calculation uses only cone membership. Hence $h\le\sqrt{d/t+d+1}$. Also $h\le d$ for every block positive trace-one matrix, by the block estimate in JL's proof of Lemma 11 (diagonal blocks contribute one, off-diagonal blocks at most $d-1$). This proves the upper bound including $t=0$.

For each of these cones the largest $\varepsilon$ for which all positive definite matrices with eigenvalue ratio at most $1+\varepsilon$ belong to the cone is exactly
$$
                    2/(h(K)-1),
$$
with value infinity at $h(K)=1$. Indeed a matrix with smallest eigenvalue one is $I+\varepsilon E$ with $0\le E\le I$ under this bound. For fixed $W$ the smallest pairing is $1-\varepsilon(\|W\|_1-1)/2$, attained on choosing $E$ the negative spectral projection of $W$. Apply closed cone duality. The sufficient direction is precisely JL Lemma 10's separation calculation. Thus the order of the radius for (1) in large dimension is $\sqrt{\max(1,dt)}/d$. Normalizing a separating matrix to trace one does not change the ratio.

## 2. A low-rank positive matrix with large transposed trace norm

For $1\le r\le d$ there is a matrix $P\ge0$ on the square $d$ by $d$ system of rank at most $r$ such that, writing $R=P^\Gamma$,
$$
 \tfrac12 rd^2\le {\rm Tr}\,P\le 2rd^2,\qquad
 \sup_{\|a\|=\|b\|=1}\langle a\otimes b,P(a\otimes b)\rangle\le128d,
$$
$$
                         \|R\|_1\ge d^3\sqrt r/80 .                \tag{3}
$$

Take $P=GG^*$ for a $d^2$ by $r$ matrix of independent standard circular complex Gaussian entries with mean square one. Its trace is the sum of $N=rd^2$ independent mean-one exponentials. The probabilities of failure at the two ends are at most $(\sqrt{\mathrm e}/2)^N$ and $(2/\mathrm e)^N$ by the exponential moment bound at parameters $-1$ and $1/2$.

The square root of the product supremum is the supremum of $| \langle a\otimes b,Gz\rangle |$ over three complex unit spheres. Take $1/8$-nets of respective sizes at most $17^{2d},17^{2d},17^{2r}$ by disjoint ball packing. Replacing each argument in turn costs at most $3/8$ of the supremum in all. A fixed triple has squared modulus distributed as a mean-one exponential. Hence exceeding $128d$ has probability at most $17^{6d}\exp(-50d)$.

For clarity we derive the needed Gaussian moment. For $\gamma=(1234)$ and $c(\pi)$ the cycle count,
$$
 {\mathbb E}\,{\rm Tr}\,R^4
    =\sum_{\pi\in S_4} r^{c(\pi)}
      d^{c(\gamma\pi)+c(\gamma^{-1}\pi)}
    \le 24 r^2 d^6.                                             \tag{4}
$$
In the cyclic product, factor $j$ contributes
$G_{a_j b_{\gamma(j)},s_j}\overline{G_{a_{\gamma(j)} b_j,s_j}}$.
Pairing each unbarred variable with barred factor $\pi(j)$ produces the three free index counts in (4), by the complex Gaussian moment formula. For the identity permutation the two exponents of $d$ sum to two, for a transposition to four. Otherwise the sum is at most six by the triangle inequality in transposition length, since $\gamma^2$ has length two. This gives (4). The moment method is classical, see [Aubrun](https://arxiv.org/abs/1011.0275) and [Fukuda and Śniady, Lemma 2.2 and its proof](https://arxiv.org/abs/1211.1525).

By Markov's inequality we can require ${\rm Tr}\,R^4\le96r^2d^6$ with failure probability at most $1/4$. The four failure bounds sum to less than one for $N\ge9,d\ge3$. The same realization therefore meets all requirements. Partial transposition preserves the Hilbert-Schmidt norm. Thus ${\rm Tr}\,R^2={\rm Tr}\,P^2\ge({\rm Tr}\,P)^2/r\ge rd^4/4$. Hölder gives
$$
       \|R\|_1\ge ({\rm Tr}\,R^2)^{3/2}/({\rm Tr}\,R^4)^{1/2}
               \ge d^3\sqrt r/80 .
$$

## 3. Simultaneous filters and products

Work first on square outputs. We claim
$$
                       W=R+128d\tau I
$$
is in the dual of the enlarged cone. Its partial transpose is positive, so the PPT generators pose no restriction.

Fix local filters $A,B$ and write $D_0={\rm Tr}(A^*A){\rm Tr}(B^*B)$. For a subset $S$ of the input positions, let $X_S$ be the filtered output with flips on $S$ and identities elsewhere. After partial transpose each flip becomes an unnormalized maximally entangled projector. Writing the columns of the filters using index $j$ on $S$ and residual indices $a,b$ on its complement, we have
$$
 X_S^\Gamma=\sum_{a,b}|\psi_{ab}\rangle\langle\psi_{ab}|,
 \qquad \psi_{ab}=\sum_j A_{j,a}\otimes\overline{B_{j,b}} .
$$
For any such vector the triangle inequality after applying $P^{1/2}$ and (3) show that its squared image norm is bounded by
$128d(\sum_j\|A_{j,a}\|\|B_{j,b}\|)^2$.
Cauchy-Schwarz and summation give
$$
            0\le {\rm Tr}(RX_S)={\rm Tr}(PX_S^\Gamma)\le128dD_0.
$$
This uses the product bound even when the filters entangle the different local inputs.

Expand the filtered Werner product $X$ in these terms. Only odd subsets can hurt. Their unsigned coefficient sum is $(\prod_i(1+t_i)-\prod_i(1-t_i))/2$, at most $\tau\prod_i(1-t_i)$. On the other hand ${\rm Tr}\,X\ge D_0\prod_i(1-t_i)$ by the least eigenvalues. Hence ${\rm Tr}(WX)\ge0$. The conclusion passes to closed conic combinations. For $n>d$ extend $W$ by zero outside a fixed $d$ by $d$ output subspace. Compression on the second side preserves PPT and is absorbed into the filters.

Finally, put $b=128d\tau$. The trace norm of $W$ is at least both ${\rm Tr}\,W$ and $\|R\|_1-bd^2$. Since ${\rm Tr}\,W\ge bd^2$, it is at least $\|R\|_1/2$. Dividing by ${\rm Tr}\,W\le(2r+b)d^2$ proves (2). For $k=1$, $t\le\tau\le2t\le1$, so $r\ge\max(1,dt)$ and $r\le3\max(1,dt)$. In particular $c=1/42000$ works in (1). For fixed $k$, $t\le\tau\le(3^k-1)t$ by convexity and the chord from zero to $1/2$, giving the same order. Even for growing $k$ at $t=1/2$, (2) forces divergence if $3^k=o(\sqrt d)$.

On the square, a flip-invariant family in the sense of invariance under all $U\otimes U$ consists of combinations of $I$ and $F_d$. For a trace-one dual member the flip expectation is at most $1/t$ by testing the unfiltered resource and at least $-1$ by testing $I+F_d$ (a positive multiple of the average projector onto $a\otimes a$). The two eigenspaces give trace norm equal to the maximum of one and the absolute flip expectation. Hence the divergent order for fixed $t>0$ cannot be attained by that invariant family. This explains the role of non-covariant witnesses in Jung's question.
