# Three quantitative permanental-dominance margins beyond the squarefree certificate bound

Yohtaro Soga · Independent researcher · 3 December 2026

Let five real planar unit vectors have Gram matrix $A$. For a subgroup $H$ of $S_5$ write $d^H_\chi(A)=\sum_{\sigma\in H}\chi(\sigma)\prod_i A_{i,\sigma(i)}$. Use the degree-one characters and label order of [OpenPhysics-Bench Problem 20](https://openrsi.foundation/openrsi-physics/#task-lieb-permanental-dominance). Index the vectors by the field of five elements. In $C_5$ take all translations with the trivial character. In $D_5^+$ take the translations and reflections $j\mapsto\pm j+b$ with the trivial character. In $F20_2$ take all invertible affine maps $j\mapsto a j+b$, with character $+1$ on $a=1,4$ and $-1$ on $a=2,3$. Define $c_*$ as the minimum of $\operatorname{per}(A)-d^H_\chi(A)$ over the five unit vectors. Compactness gives an attained minimum. By homogeneity the same lower margin multiplies $\prod_i A_{ii}$ for arbitrary positive-semidefinite real Gram matrices of rank at most two.

**Theorem.** Each interval below encloses $c_*$. The lower bounds are exact decimals. The upper endpoints in the table are decimals rounded upward from exact rational test values.

| Case | Proved lower bound | Proved upper bound | Public squarefree best at the checked revision, approximate |
| --- | ---: | ---: | ---: |
| $C_5$ | 6.54832276 | 6.548322786366 | 6.435790369109 |
| $D_5^+$ | 5.57252943 | 5.572529457881 | 5.360139386801 |
| $F20_2$ | 4.83566567 | 4.835665691036 | 4.439078797744 |

Every interval has width less than $2.8\times10^{-8}$. The matrix entries giving each lower bound and the slopes giving each upper bound are rational. They can be checked with integer arithmetic. The exact intervals and input digests are in [the independent verification record](certificates/lift-audit.json).

**Separate upper bounds for the allowed squarefree SOS certificates.** The corresponding largest margin expressible in the benchmark's prescribed Gram basis is at most, respectively,
$$
 \frac{6435824435}{1000001601},\qquad
 \frac{5360171226}{1000001599},\qquad
 \frac{22195565}{5000008}.
$$
Each ceiling is strictly below its new physical lower bound. These ceilings constrain a proof format. They do not constrain $c_*$ from above.

## Certificates after multiplication by a positive polynomial

If any vector is zero, all permutation products and the diagonal product vanish. Otherwise rotate the distinguished vector of index zero to the horizontal axis. Use representatives $v_0=(1,0)$, $v_i=(1,x_i)$ for the other four nonvertical vectors. Define $P_0(x)=\operatorname{per}(A(x))-d^H_\chi(A(x))$, $N(x)=\prod_{i=1}^4(1+x_i^2)$ and $P_c=P_0-cN$. Independent rescalings contribute the same product of squared scaling factors to all three expressions. Continuity extends $P_c\ge0$ to configurations containing vertical vectors, including singular matrices.

Use the strictly positive polynomial $M(x)=(1+x_1^2)(1+x_2^2)(1+x_3^2)$. Let $z(x)$ list all $x^\beta$ with $0\le\beta_i\le d_i$ in lexicographic order, where $d=(2,2,2,1)$. There are $3^3\cdot2=54$ entries. For the three stated lower margins, the supplied rational symmetric matrices $Q$ satisfy
$$
                  M(x)P_c(x)=z(x)^\mathsf{T}Qz(x),\qquad Q\succ0.
$$
For each exponent $\gamma$ the coefficient on the right is $\sum_{\alpha+\beta=\gamma} Q_{\alpha\beta}$. Independently expanding the permutation products on the left gives the same result at all $5^3\cdot3=375$ possible exponents. Exact elimination gives 54 positive pivots in each case. Consequently the quotient yields the claimed lower bounds. In homogeneous angular coordinates the completely sine-free vector need not be present at every chart boundary, but the full vector of homogeneous degree-$d_i$ monomials at nonzero spins cannot vanish. Continuity alone suffices for the inclusive lower bounds.

## Limits of a certificate without the multiplier

In the squarefree basis $s(x)=(x^\alpha)_{\alpha\in\{0,1\}^4}$, a table of 81 rational moments $y_\gamma$ defines a linear functional $L(x^\gamma)=y_\gamma$. Its matrix $H_{\alpha\beta}=y_{\alpha+\beta}$ has 16 positive exact pivots for each supplied table. Then $L(s^\mathsf{T}Gs)=\mathrm{tr}(GH)\ge0$ for every real positive-semidefinite Gram matrix $G$. Also $L(N)=\mathrm{tr}(H)>0$, since $N=\sum_\alpha (x^\alpha)^2$. Evaluating the original permutation polynomial in this table gives the displayed ceilings $L(P_0)/L(N)$. A squarefree certificate requires $L(P_0)-cL(N)\ge0$.

This also excludes any unmultiplied polynomial sum of squares for the new $P_c$ in the four slope variables. Its degree in each variable is at most two. If some summand in a real polynomial sum of squares has maximal degree $k>1$ in one variable, the coefficient of degree $2k$ is the sum of the squares of the nonzero leading coefficient polynomials. It cannot vanish identically. Thus each summand would be squarefree in the four variables and would contradict its dual ceiling.

## Rational test configurations

The [upper witnesses](certificates/upper-examples.json) give a zero slope and four rational slopes per case. Forming their Gram matrix and summing the 120 permutations gives an upper bound on the minimum after division by the diagonal product. The three exact ratios, in table order, are
$$
\frac{8601505265236519601388307}{1313543260748543842332050},
\quad\frac{92543129902605417123544585}{16607023902175674387380473},
\quad\frac{10940341706924848103194977}{2262427224281767710589682}.
$$
Compare these rational numbers directly with the stated rational lower endpoints to obtain the widths. Searching over angles suggested the test configurations. The evaluations and the proof of each enclosure use only the published rational data. The exact values of the three minima remain open.

## Numerical discovery and exact reconstruction

For fixed per-variable degrees, each entry of the Gram matrix contributes to exactly one coefficient equation indexed by $\alpha+\beta$. Reserve one entry for each such equation. A parity split follows from simultaneous sign reversal of all slopes. A semidefinite optimization maximized the margin subject to these coefficient constraints. We moved the trial margin into the feasible region, rounded free entries to rational numbers and recovered the reserved entries from the equations. For the dual bound, equal exponent sums were assigned common moments. A small positive multiple of the identity, itself the squarefree moment matrix of four independent random signs, made the rational projection strictly feasible. Numerical optimization supplied candidates. The independent checker recomputes the coefficients, pivots and bounds from their rational data. Public benchmark verdicts served as scalar comparisons. The construction used no external proof matrices, solution code or trajectories.
