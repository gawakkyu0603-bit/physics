# A finite sharing obstruction from product vectors in a state kernel

Yohtaro Soga · Independent researcher

### Why output sharing matters

An antidegradable quantum channel can send the same output marginal to two receivers. Equivalently, its normalized Choi state has an extension from $AB$ to $AB_1B_2$ with both $AB_j$ marginals equal to the original state. Frontier Problem 99 asks for the composition of two trace-preserving positive-partial-transpose (PPT) channels in dimension at most twelve that fails this two-receiver test. A known pair of PPT maps in dimension ten has an entangled composite Choi matrix with an explicit family of product vectors in its kernel. Entanglement implies eventual failure of equal-marginal extension. It does not specify a finite number of receivers at which the failure can be certified. [Problem 99](https://openrsi.foundation/openrsi-physics/#task-frontier-ppt2-antidegradable) · [OpenAI, Proposition 6.1](https://github.com/openai/math/tree/main/preprints/Entanglement-with-zero-distillable-secret-key-in-local-dimension-ten-September-27-2026) · [Doherty, Parrilo and Spedalieri](https://arxiv.org/abs/quant-ph/0308032).

We bound the receiver count for arbitrary unextendible product families in a state kernel, including families whose local vectors have linear dependencies, and give a quantitative witness. We determine the exact one-sided sharing limit for the normalized complement projector of every orthogonal unextendible product basis of two qutrits. The earlier OpenPhysics-Bench run already derived a ten-output exclusion for its submitted dimension-ten pair using inequalities for frames in which every dimension-sized subset spans. We credit that argument and conclusion to the prior run. The two-receiver benchmark objective remains open. [OpenPhysics-Bench, earlier run and linked record](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-ppt2-antidegradable/blob/a9152594ba724417e5c7598fbabfbe3b43401b8a/README.md).

### The kernel obstruction

Let $A=\mathbb C^r$, $B=\mathbb C^s$, with $r,s\ge2$. A state $\rho$ has a $k$-output extension if there is a density operator on $A\otimes B^{\otimes k}$ with $AB_j$ marginal $\rho$ for every $j$. Such an extension can be averaged over permutations of the receivers. The definition imposes no bosonic support or positivity requirement on partial transposes of the extension.

Let $\{a_i\otimes b_i\}_{i=1}^m$ be a finite family of product vectors with nonzero local factors. Call the family unextendible if no nonzero product vector is orthogonal to every member. Orthogonality among its members is optional. Write $P(v)=vv^*$ for the rank-one positive operator of the specified vector, with its given normalization, and put

$$
 H=\sum_{i=1}^m P(a_i)\otimes P(b_i).
$$

**Theorem.** If the family is unextendible and contained in the kernel of $\rho$, then $\rho$ has no $r$-output extension.

For the proof, let $L\subsetneq A$ be a proper span of previously chosen independent Alice vectors. The Bob vectors with $a_i\notin L$ span $B$. Otherwise a nonzero vector orthogonal to $L$ and a nonzero vector orthogonal to all those Bob vectors form a product orthogonal to the entire family.

Start with $L=0$. At the first receiver, select a basis from the eligible Bob vectors. After each choice add its associated Alice vector to $L$ and select a new Bob basis for the next receiver. Every branch of length $r$ has an Alice basis. Its ordered Bob products, across all branches, span $B^{\otimes r}$. Working back from the last level proves this by multilinearity, since every next set spans $B$.

Suppose that $\Omega$ extends $\rho$ to $r$ outputs. Choose any vector $v$ in its support. At each position $j$, the contraction of $v$ against $a_i\otimes b_i$ on $AB_j$ vanishes. Indeed the corresponding positive projector has zero expectation in $\Omega$, by the marginal assumption. Contract all output factors in $v$ against the Bob vectors on a branch. The resulting Alice vector is orthogonal to every member of that branch's Alice basis, and hence is zero. Since the branch products span the entire receiver space, $v=0$. This contradicts $\operatorname{Tr}\Omega=1$.

### A quantitative dual witness

Let $\alpha$ be the minimum of $\lambda_{\min}(\sum_{i\in I}P(a_i))$ over all independent $r$-element Alice index sets $I$. Let $\beta_j$ be the minimum of $\lambda_{\min}(\sum_{a_i\notin L}P(b_i))$ over the spans $L$ of $j$ independent Alice vectors, for $0\le j<r$. Finally let $\gamma=\|\sum_iP(b_i)\|$. These constants are positive: the family spans $A$ on the first system, and every proper span has a spanning family on the second system by the preceding argument. Set

$$
 \delta=\frac{\alpha\prod_{j=0}^{r-1}\beta_j}{r\,\gamma^{\,r-1}}.
$$

For any $r$-extendible state $\sigma$,

$$
 \operatorname{Tr}(H\sigma)\ge\delta. \tag{1}
$$

In particular $H-\delta I$ has strictly negative expectation on any state annihilated by $H$. States with a sufficiently small nonzero expectation are detected by the same inequality.

To verify (1), contract a vector $v\in A\otimes B^{\otimes r}$ on its output factors against each ordered tuple of Bob vectors whose associated Alice vectors are independent. Write the resulting Alice vector as $w_I$. Summing over all eligible choices at each node gives

$$
 \sum_I \|w_I\|^2\ \ge\ \left(\prod_{j=0}^{r-1}\beta_j\right)\|v\|^2.
$$

For every such tuple its Alice basis gives $\alpha\|w_I\|^2\le\sum_{j=1}^r|\langle a_{i_j},w_I\rangle|^2$. Sum this inequality over $I$. With position $j$ and label $i_j$ fixed, allow all choices of the other indices. Their Bob projectors sum to the tensor power of the full frame operator on the remaining $r-1$ sites, bounded by $\gamma^{r-1}I$. Consequently $\sum_j H_{AB_j}\ge r\delta I$. Taking an expectation in an extension with equal marginals proves (1). Every extremization defining $\delta$ concerns a finite set of matrices on one site.

The cutoff is sharp for the kernel hypothesis in equal local dimension $r$. Take $m=2r-1$ real unit vectors $v_i$ such that any $r$ span, for instance normalized Vandermonde vectors at distinct arguments. Set $a_i=b_i=v_i$. A product orthogonal to all the paired rays would have to cover $2r-1$ labels by two sets of at most $r-1$ labels. Yet the normalized two-site antisymmetric projector is annihilated by every $P(v_i)\otimes P(v_i)$. It extends to $r-1$ receivers via the completely antisymmetric pure state on $r$ sites. This marginal is a Werner state. Terhal, Doherty and Schwab had established its extension in this range. [Terhal, Doherty and Schwab](https://arxiv.org/abs/quant-ph/0210053).

### The composition from Problem 99

In the construction of OpenAI, equations (6.4)–(6.10), the unnormalized Choi matrix $Z$ is nonzero and positive. Its kernel contains twenty rays $\widehat x_i\otimes\widehat x_i$, and every ten of the $\widehat x_i$ span $\mathbb C^{10}$. A nonzero local vector can therefore be orthogonal to at most nine of them. Even two such sets cannot cover twenty rays, proving unextendibility. The theorem excludes every extension of $Z/\operatorname{Tr}Z$ to ten output copies. The product vectors and their full-spark property are results of the cited preprint. [OpenAI, Proposition 6.1 and Lemma 7.1](https://github.com/openai/math/tree/main/preprints/Entanglement-with-zero-distillable-secret-key-in-local-dimension-ten-September-27-2026).

The same obstruction holds for a composition of two trace-preserving PPT channels on $M_{10}$. Write $F=S\circ T_{10}:M_{10}\to M_6$ and $G=R^*:M_6\to M_{10}$ for the rectangular factors of $Z$ in equation (6.5) of the source, with $T_{10}$ the transpose and the star the Hilbert–Schmidt adjoint. Put $D=G^*(I)$ and $C=F^*(D)$. The source gives a rank-one input with positive definite output under $R$, hence $D=R(I)>0$. The ten input columns of the stacked real Kraus matrices of $S$ are linearly independent. To verify the latter claim directly, use the integer pencil of the source, omit the normalization factors in the symmetric and exterior bases, and take the minor specified by the accompanying input-rank check. Its determinant is 21 modulo 101. Thus $S^*(I)>0$, and $C=(S^*(D))^\mathsf T>0$.

Define the two rectangular maps

$$
\begin{aligned}
 F'(X)&=D^{1/2}F(C^{-1/2}XC^{-1/2})D^{1/2},\\
 G'(Y)&=G(D^{-1/2}YD^{-1/2}).
\end{aligned}
$$

They are PPT by local congruence and trace preserving by the definitions of $D,C$. Their composite differs from $G\circ F$ by the invertible input filter $C^{-1/2}$. This acts only on the reference in its Choi matrix, so an extension of one composite would give an extension of the other by inverse congruence and normalization. Embed the six-dimensional intermediate output of $F'$ in ten dimensions. For the second channel measure the projection onto this six-dimensional subspace, use $G'$ on it, and prepare a fixed output state on its four-dimensional complement. Both square maps remain trace preserving and PPT, and the composite agrees with $G'F'$.

### Exact two-qutrit sharing limit

Let $P$ be the projector onto the orthogonal complement of an orthogonal unextendible product basis in $\mathbb C^3\otimes\mathbb C^3$. The normalized state $P/\operatorname{Tr}P$ admits a two-output extension in either direction and admits no three-output extension in either direction. In particular this gives PPT entangled states attaining the cutoff in local dimension three.

The upper bound follows immediately from the theorem, interchanging the sites for the other direction. For the lower bound, Terhal, Doherty and Schwab constructed a $(2,2)$ extension when the local product directions are real. DiVincenzo et al. classify all orthogonal two-qutrit UPBs by equation (4.3) in their six-parameter presentation. Each site's phase occurs only on the middle coordinate of its multi-coordinate rays. The diagonal unitary with entries $1,\exp(-i\phi),1$ makes all its product directions real up to irrelevant scalar phases of single-axis rays. The existing real-UPB construction therefore applies after local unitaries. Their inverses on every copy transport its $(2,2)$ extension back to the given projector. [DiVincenzo et al., §IV.A](https://arxiv.org/pdf/quant-ph/9908070#page=10) · [Terhal, Doherty and Schwab, real-UPB construction](https://arxiv.org/pdf/quant-ph/0210053#page=3).

The three-output exclusion also holds in either direction for **every rank-four PPT entangled state on two qutrits**. By the classifications of Skowronek and of Chen and Đoković, such a state is an invertible local congruence of one of the above projectors, up to normalization. Its kernel contains the inverse-adjoint images of the original product family. These images still have no common orthogonal product: invertible local maps take nonzero product vectors to nonzero product vectors. Applying the kernel theorem afresh proves the claim. The two-output existence argument uses local unitaries and is asserted only for the complement projectors. [Skowronek](https://arxiv.org/abs/1105.2709) · [Chen and Đoković](https://arxiv.org/abs/1105.3142).

Table II of the Terhal–Doherty–Schwab arXiv preprint also reports numerical three-copy feasibility in a few complex two-qutrit UPB cases. For an exact complement projector of a nondegenerate orthogonal UPB such feasibility conflicts with the kernel obstruction. The table supplies no exact feasible certificate for the exceptional cases. We do not identify its numerical instances or attribute a cause. For a concrete independent check with rational data, the three-output sum of the five unnormalized Tiles kernel projectors has rank 81 modulo 1009 in dimension 81. This proves strict positivity over the complex numbers for that example. [Terhal, Doherty and Schwab, Table II](https://arxiv.org/pdf/quant-ph/0210053#page=4) · [Bennett et al., Tiles UPB](https://arxiv.org/abs/quant-ph/9808030).

### An application with locally dependent frames

Keep a single qutrit $A$ and take $B$ to be the orthogonal sum of $q\ge2$ three-dimensional spaces. In each sector $A\otimes B_h$ choose any orthogonal two-qutrit UPB. Embed all $5q$ product rays in the full space. Their union is orthogonal and unextendible: for any product $a\otimes b$ with both factors nonzero, some component $b_h$ is nonzero, so the UPB in that sector cannot be orthogonal to $a\otimes b_h$. The normalized projector onto the union's complement is a PPT state of rank $4q$. It extends to two copies of $B$ by taking the equal mixture of the known two-output extensions in the separate sectors, placing both receivers of each term in the same sector. It admits no extension to three copies of $B$ by the kernel theorem with $r=3$.

No subfamily of these given rays can satisfy the full-spark spanning criterion on both sites with the necessary $r+s-1=3q+2$ labels. Any selection of at least $3q+2$ labels contains four Bob vectors in a single three-dimensional sector. Those four are dependent and belong to some set of $3q$ chosen vectors. Thus the sector example tests the adaptive selection of Bob vectors after a partial Alice span has been fixed.

### Exact check on the earlier rational pair

The previous run's ten-output conclusion for its registered pair used full-spark frame inequalities. As an independent reproduction, we applied (1) to its final rational data. For $H$ built with the supplied weights and for the normalized composite Choi state $\rho$, exact comparisons give

$$
 0<\operatorname{Tr}(H\rho)<10^{-102}<10^{-85}<\delta .
$$

The separate reproduction program requires an authorized copy of the baseline certificate. It rounds the frame coordinates toward zero on a dyadic grid with denominator $2^{32}$. It sums squared maximal minors exactly by Cauchy–Binet to bound the least eigenvalue on each eligible subset. For a rounded $k$-row frame in dimension $d$ with row norms at most one, the product of the largest $d-1$ eigenvalues of its Gram operator is at most $(k/(d-1))^{d-1}$. Its determinant therefore gives a lower bound $\ell$ for the smallest eigenvalue. The singular-value perturbation from truncation is at most $\sqrt{kd}/2^{32}$; the program checks this is less than $\sqrt{\ell}/2$. The unrounded Gram operator consequently has least eigenvalue at least $\ell/4$. Combining the subset bounds with $\gamma\le 19$ and comparing the rational expectation proves the displayed inequalities. This calculation reproduces an earlier exclusion of ten receivers; it does not apply (1) to two receivers. [OpenPhysics-Bench, reference release](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-ppt2-antidegradable/tree/a9152594ba724417e5c7598fbabfbe3b43401b8a).

### Scope

The original UPB product test, symmetric-extension hierarchy, Werner-state extensions and real-UPB two-output construction are prior results. We exhibit the finite frame-operator bound (1), the qutrit sharing limits and an alternative proof of the earlier ten-output exclusion. A separate algebraic hierarchy detects completely entangled subspaces. A recent result proves zero secret-key capacity for a composition of PPT channels; the extension question concerns the multipartite marginals themselves. The prior OpenPhysics-Bench score-zero certificate in dimension ten establishes nonseparability of a composite. The present partial theorem provides no two-output dual certificate or higher official score. [Bennett et al.](https://arxiv.org/abs/quant-ph/9808030) · [Johnston, Lovitz and Vijayaraghavan](https://arxiv.org/abs/2210.16389) · [Das, Bäuml and Horodecki](https://arxiv.org/abs/2612.02372) · [OpenPhysics-Bench Problem 99](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-ppt2-antidegradable/blob/a9152594ba724417e5c7598fbabfbe3b43401b8a/README.md).
