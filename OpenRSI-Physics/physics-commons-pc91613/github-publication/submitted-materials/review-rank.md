# Adversarial review of the average Schmidt-rank argument

Reviewed rank.md, SHA-256 10A16282AD4F61B656C33F9E6778B5AEB01C820E569C0952779940405214A5A6, with the main Werner proof 2DB66701A69830106E26F0B295F4887B461C2A95F4A17DB83B6AED4BFA299797 and general.md C700E8D5F4E5760147079580D612C64EAF0FED502FC4FA32A8F216529239D44A. The revised argument is valid. The scope is an obstruction to certification by preparation cones. The all-copy distillability question in [PC-91613](https://github.com/OpenRSI-Foundation/physics-commons/issues/15866) remains separate.

## Simultaneous control

The enlarged range $r\le d^2$ is essential. For the two exponents $a,b$ of $r,d$ in each Wick term, the bound needed is $b+2\max(0,a-2)\le6$. All 24 permutations satisfy it, including equality for the identity and the transpositions at the largest $r$. The operator in the concentration step is centered at $rI$, and the eigenvalues of the partial transpose of a fixed pure projector have absolute value at most one and sum of squares one. The exponential moment bound therefore applies to either tail even when individual eigenvalues are negative.

The net uses two different matrix norms. With the second net centered in the isometries the products are unit vectors. Perturbing one factor at a time leaves errors of rank at most $j$, avoiding any appeal to an uncontrolled rank-$2j$ estimate. Polarization is performed only for fixed net pairs, where the scalar concentration inequality applies without a rank restriction. The loss is $2/(1-4/16)=8/3$. The union bound over all $j$ is at most $8/(e^{24}-1)$. Together with the two trace tails and the fourth-moment failure bound the total is at most $(5/6)^9+(3/4)^9+1/4+1/8<1$. This produces one matrix for the entire family of vectors and filters.

## Cost, shift and rectangular outputs

For product vectors the expectation of $R$ equals a positive quadratic form for $P$ with the second factor conjugated. This exact nonnegativity is needed when $L$ is small. Restricting to the other vectors gives total weighted rank at most $2L$. Cauchy–Schwarz gives the stated square-root term. With $C=2^{14}$ one has $48\sqrt{2/C}+864/C<1$. If the ceiling in $r$ exceeds $d^2$, then $L>d/C$ and the claimed lower bound is less than one. Otherwise $r\le(C+1)\max(1,dL)$, and $640^2(C+1)<100000^2$.

An arbitrary compression can increase the average cost by removing low-rank terms. The revised rectangular construction avoids this by summing the estimates for each vector over all complete blocks with its original weight. The sum of its squared component norms is at most one. The shift covers the remainder as well, and the partial transpose of the whole witness is positive. For $m=\lfloor n/d\rfloor$ the trace is at most $4mrd^2$, while the unshifted trace norm is $m\|R\|_1$. The two triangle bounds thus give the claimed normalized lower bound with denominator $640\sqrt r$, uniformly in the larger dimension.

## Filters and the growth in the number of resources

Writing $u=(st-1)_+/(s-1)$, the separable summand is $(1-u)(I-\min(t,1/s)F_s)$. On each factor the weighted operator obtained by doubling the antisymmetric summand is bounded above by the original operator times
$$
                1+2u/(1+t)=(1+3p)/(1+p).
$$
The symmetric eigenspace has zero increment, and the antisymmetric eigenspace has increment $2u$ over eigenvalue $1+t$. Tensoring these positive inequalities is valid. After arbitrary local filter congruence, the trace on the left counts every filtered branch with weight $2^\ell$ times its **post-filter trace** when it uses $\ell$ antisymmetric summands. This point prevents a spurious presumption of independent branch probabilities after entangling the inputs on each local side. Vanishing branches cause no problem. Subtracting the ordinary trace proves the cost bound. Adding PPT summands uses the separate partial-transpose positivity of the witness.

Since each factor is bounded by $5/3$, the result forces divergence of $h$ when $(5/3)^k=o(d)$. The number $k$ here counts resources available before the filter. This does not give a divergence result for arbitrary unbounded products, and failure of cone membership does not certify distillability.

## Upper bounds and endpoint checks

The two-block compressions are positive because every vector in them has Schmidt rank at most $q$. On singular diagonal blocks the off-diagonal forms vanish on the corresponding kernels by Cauchy–Schwarz, so the contraction factorization on supports is legitimate. Summing $\|K_{ij}D_j^{1/2}\|_2^2\le\operatorname{Tr}D_j$ over $i,j$ gives the claimed $\sqrt m$ bound without a dependence on $n$. For $q=d$ all positive operators are included and $h=1$ exactly. For $q=1$ the normalized flip, extended by zero on the rectangular complement, remains nonnegative on PPT operators. Together with the block-positive estimate this gives $h=d$.

For the average cost cone at $0<L<1$, filtering the Werner operator with $t=L/2$ stays within the cost bound by (6). The upper estimate of [Johnston and Lovitz, Appendix A, Lemma 11 and (A5)](https://arxiv.org/pdf/2612.34897) therefore applies. For $1\le L\le d-1$ the maximum-rank cone at $q=\lfloor1+L\rfloor$ gives the matching upper order. The endpoint $L\ge d-1$ is the full positive cone. The comparison with the ordinary Schmidt-number obstruction follows the mean-width results of [Szarek, Werner and Życzkowski, §4](https://arxiv.org/pdf/1010.1485) and [Huber et al., §IV](https://arxiv.org/pdf/1802.04975). The positive partial transpose of the present witness and the average-cost estimate require the additional argument.

## Reproduction

Run `python -I -B check-rank.py` in this directory. The reference output is check-rank-output.txt. The independent rational checks cover all 24 Wick exponents through $r=d^2$, the simultaneous probability and witness constants, 4,998 single-factor parameter choices, and 182 trace-weighted branches of 42 jointly filtered products. The inputs include dimension two, the separable boundary, $t=1/2$, unequal local output dimensions, and filters of deficient rank. The finite tests check identities and inequalities. Uniformity in dimensions follows from the proof.
