# Independent real symmetric verification of the final PC-273 lower bound

27 December 2026 UTC. The supplied verification and the independent computation both support $d_4>0.2740396030$. The endpoint failure concerns this fixed certificate. Existence of a three-plane out to this distance is outside the claim.

I checked these files with SHA-256 identifiers.

| File | SHA-256 |
|---|---|
| proof.md | B5D234C5A9CBE303C45FCCDA7D9C45002E55A1CBA3E520398E6F9F2BA54DAC62 |
| check.py | 55F34854DFCEA035D279F9A6E440AADCE209F001ABA474A8A0DC6BFB62D59D5F |
| branches.json | 1F8E71EE4B575A76E7028ACE71ADB9699ADBA43354F757A2DEF9FC7E4470857D |

The normalization and the row argument agree with [Soga, §6](https://github.com/gawakkyu0603-bit/physics/blob/23bf92ab38243bfcd3414e054794942464011c52/OpenRSI-Physics/physics-commons-pc273/lifted-radius/expanded/lifted.pdf). The input is the pair of eleven-dimensional diagonal matrices in Table 1, as listed in check.py. The distance is measured by the maximum of the two operator norms. The perturbations are general complex matrices, and the scalar conditions are for products of the two errors alone. I ran the final check.py with Python assertions enabled and verified both reported statements.

## Outer simplex

For a putative four-plane use the four real scalars in the order
$$
 C^*C,\quad D^*D,\quad (C^*D+D^*C)/2,\quad(C^*D-D^*C)/(2i).
$$
In particular $C^*D$ compresses to $(\lambda_3+i\lambda_4)I$. With $H_{12}=(c-id)/2$, its two-output scalar quadratic form has cross term $c\operatorname{Re}(\bar u v)+d\operatorname{Im}(\bar u v)$. This fixes both signs in the simplex calculation.

Let $W=\operatorname{diag}(s,t)$ and $H_{11}=a,H_{22}=b$. Each score is the maximum over the complex two-vector $y$ of
$$
 y^*H y-(y-z)^*W(y-z),\qquad z=(A_{jj},B_{jj})^T,
$$
because $W-H$ is positive definite. The maximum is $z^*(W(W-H)^{-1}W-W)z$. With $z=(x+iy_0,u+iv)^T$, twice the realification of $W-H$ in interleaved coordinates has the matrix
$$
 L=\begin{pmatrix}
 2(s-a)&0&-c&-d\\
 0&2(s-a)&d&-c\\
 -c&d&2(t-b)&0\\
 -d&-c&0&2(t-b)
 \end{pmatrix}.
$$
The score obtained from $2h^TL^{-1}h-h^T(x,y_0,u,v)^T$, $h=(sx,sy_0,tu,tv)^T$, has the positive cross contribution proportional to $c(xu+y_0v)+d(xv-y_0u)$ used by the checker.

For each normal independently, a code vector supported on the eight lowest sites exists by $4+8>11$. Here lowest refers to scores for that normal. Apply the maximum bound at each site with the input $z$ scaled by the coordinate of the unit code vector. The total perturbation cost is bounded by $(s+t)r^2$ even if the outputs have components on other sites. This proves each halfspace. I recomputed all scores by real Cramer's rule. The eighth scores in order were attained at sites $11,9,9,11,6$ with one-based indexing.

Deleting rows $1,\ldots,5$ in turn gives signed determinants $+d,-d,+d,-d,+d$ of the remaining normals, with $d=10131718827286848541879$. The row sum is zero and the sum of right sides is positive, about $391154.46491$ at $r=0.2740396030$. Consequently the slack map is an affine bijection to the hyperplane of that fixed sum. The feasible outer set corresponds exactly to the positive orthant intersected with the hyperplane, including its faces. I recomputed its five vertices by Cramer's rule in deletion order $5,4,3,2,1$, matching the lexicographic order of active quadruples.

## Coverage of the branched certificate

In the current vertex coordinates, replace vertex $i$ or $j$ by $w=(1-t)v_i+tv_j$ with $0<t<1$. For barycentric weights $\beta$, the simplex replacing $i$ covers $\beta_j\ge t\beta_i/(1-t)$, by assigning $\beta_i/(1-t)$ to $w$. The simplex replacing $j$ covers the complementary weak inequality. Their overlap is the common face. This includes all points with both weights zero. The outer loop checks the first piece via its tree, retains the second piece for the next record, and checks the full remainder at the final null split. The recursive tree applies the same rule with $t=1/2$. Lists are copied before replacement and the vertex tuples are immutable.

I also propagated exact barycentric coordinates in the original simplex, checking the determinant ratios $1-t,t$ for every pair of children. There are 10 outer cuts and 36 midpoint cuts in the eleven trees. All 47 leaf determinants in barycentric coordinates were positive. Their sum was exactly one, and their range was $[13/327680,1/4]$.

## Row transpose and block signs

Let $X$ have four columns in the code, possibly dependent. Use the **ordinary transposes** of rows of $X,CX,DX$ as the columns $p_j,u_j,v_j$ of length four. For every complex matrix $K$ of size four,
$$
 \sum_j p_j^* K p_j=\operatorname{tr}(K^T X^* X),\qquad
 \sum_j u_j^* K v_j=(\lambda_3+i\lambda_4)\operatorname{tr}(K^T X^* X).
$$
These follow entry by entry, without conjugating the row parameters. For Hermitian $K$ the first trace is real. With the upper cross block $(K_3-iK_4)/2$, the real cross contribution after summation is therefore exactly the combination with coefficients $+\lambda_3,+\lambda_4$. The two diagonal blocks supply $+\lambda_1,+\lambda_2$. Thus the output Gram terms cancel $K(\lambda)$ in the sum of the tested forms.

For positive $S,T$, transposition preserves positivity. The operator inequalities for the errors give
$$
 \sum_j (u_j-A_{jj}p_j)^*S(u_j-A_{jj}p_j)
 =\operatorname{tr}\big(S^T X^*(C-A)^*(C-A)X\big)
 \le r^2\operatorname{tr}(S^T X^*X)
$$
and likewise for the second error. Hence the sum of the forms in §6 is nonpositive.

At a site set $\alpha=A_{jj}$, $\beta=B_{jj}$ and write $D_j$ for the basis matrix, with $p=D_j y$. Twice the restricted Hermitian form in $(y,u,v)$ is
$$
 \begin{pmatrix}
 2D_j^*W_jD_j & -2\bar\alpha D_j^* S & -2\bar\beta D_j^* T\\
 -2\alpha S D_j & 2(S-K_1) & -K_3+iK_4\\
 -2\beta T D_j & -K_3-iK_4 & 2(T-K_2)
 \end{pmatrix},
 \qquad
 W_j=K(\lambda)+(|\alpha|^2-r^2)S+(|\beta|^2-r^2)T .
$$
The upper blocks in the checker agree. The positive imaginary sign in the upper output block comes from subtracting the output Gram term. The basis routine computes left multiplication by $D_j^*$, so nesting it around an adjoint gives exactly $D_j^* W_j D_j$ by Hermitian symmetry. All blocks have the same strictly positive denominator clearing factor. Sixteen integers per matrix encode the real upper triangle and imaginary lower triangle, with the opposite sign in the upper imaginary entries.

For a fixed leaf, strict positivity at its vertices gives strict positivity throughout by affinity. Positivity also forces injectivity of every $D_j$, since its null vector with $u=v=0$ would contradict the test. The space of possible $X$ has complex dimension sixteen. Restricting its eleven rows imposes at most $44-\sum_j\dim L_j<16$ conditions. Thus a nonzero $X$ exists after choosing the leaf containing the given $\lambda$. Its nonzero row yields a strictly positive contribution and every other contribution is nonnegative, contradicting the summed estimate.

## Independent positivity test

I checked the Gaussian elimination in the supplied verifier. At a pivot $z$, the update of an upper entry subtracts $\overline{m_{ki}}m_{kj}$ from $z m_{ij}$ before division by the previous pivot. Both signs of the imaginary part agree. Only upper entries are subsequently read. The fraction-free Schur complement pivots are the leading Hermitian principal determinants and every division is checked for zero remainder.

For a separate test I used Python fractions and python-flint integer matrices, without importing the checker. Each complex entry $x+iy$ is represented by the real block $\left(\begin{smallmatrix}x&-y\\y&x\end{smallmatrix}\right)$. For the real input vector of length $2\dim L_j+16$ let $P,U,V$ be the extraction maps to $D_j y,u,v$ in real coordinates. Suppress realification marks and denote multiplication by $i$ by $J$. I formed
$$
 \begin{aligned}
 E&=U-\alpha P,\qquad W=V-\beta P,\qquad C_0=U^T(K_3-JK_4)V,\\
 L_0&=2(E^T S E+W^T T W-U^T K_1 U-V^T K_2 V)-C_0-C_0^T,\\
 L_1&=dL_0+2P^T\bigg(\sum_{i=1}^4 d\lambda_i K_i-dr^2(S+T)\bigg)P ,
 \end{aligned}
$$
where $d$ clears the rational denominators. This builds the weighted residual maps directly. I checked the real column ranks of the bases separately, then tested symmetry and positive definiteness of every real matrix at $0.2740396030$. I used a floating inverse Cholesky guess after diagonal scaling solely to select a convenient integer test matrix. More precisely, with $N$ the symmetric integer matrix under test and $D$ the diagonal matrix of square roots of its diagonal, form a floating lower Cholesky factor $Y$ of $D^{-1}ND^{-1}$. Round $2^{36}(\max_j D_{jj})Y^{-1}D^{-1}$ entrywise to an integer matrix $B$. For $B N B^T$, verify in exact integer arithmetic that every diagonal exceeds the sum of absolute off-diagonal entries in its row. This implies positive definiteness, and in particular $B$ must have full rank. Thus errors in the floating guess cannot produce a false acceptance.

The 517 row bases comprised 188 of dimension two and 329 of dimension three. Each real rank was twice the complex dimension. The dimensions summed to 29 on each leaf. The independent exact congruence tests passed for all 2,585 real restricted forms and all 94 real weights. The compact code-frame space and boundedness of a minimizing sequence of perturbations in finite dimensions ensure distance attainment. This gives strict exclusion of four dimensions as claimed. Any larger correcting subspace would contain such a four-plane.

## Testing the other endpoint

I read outer entry 9 with zero-based indexing and descended right, left, left, right, right. This agrees with leaf 38 in a traversal visiting left children first, numbering from zero. For the first vertex and site eleven the complex form has dimension 11. I formed the corresponding real symmetric matrix $L_1$ of size 22 independently for both radii. Let $\Delta_j$ denote its leading principal minor of order $j$.

* At $0.2740396030$, all 22 leading minors are strictly positive.
* At $0.2740396031$, the first 20 are positive, $\Delta_{21}<0$, and $\Delta_{22}>0$.

The determinant of the realification alone would lose the sign of the complex determinant. Here the leading block of size 20 consists of ten complete complex coordinates, so the remaining two-dimensional Schur complement is a real scalar times the identity. After undoing the positive multiplier $2d$, that scalar is $\Delta_{21}/(2d\Delta_{20})$, approximately $1298.6646$ at the first radius and $-2948.5480$ at the second. The signs are from exact integer determinants. This confirms the negative last complex pivot of the supplied checker.

Before denominator clearing, the matrix is affine in $r^2$ along this fixed vertex path. Indeed the ordering of the scores for each plane is independent of $r$, the vertex solves use constant normals, and the interpolation fractions are fixed. A vector with negative form at the second radius had positive form at the first, hence its affine form stays negative for larger radii. This is an obstruction to repeating the same positivity certificate, and supplies no upper bound on $d_4$.
