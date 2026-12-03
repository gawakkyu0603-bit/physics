# Independent audit of the three lifted Planar-Gram margins

The seven final certificate/data files pass a second coefficient reconstruction, exact rational positivity tests and three direct physical evaluations. Each lower bound applies to arbitrary real positive-semidefinite matrices of order five and rank at most two. Each upper example evaluates the normalized gap on an actual rank-two matrix. The three resulting intervals have positive widths below $2.8\times10^{-8}$. Their exact optimal values remain open.

| Subgroup/character | Certified physical lower | Physical upper, approximate | Width (rounded) | Upper bound on unmultiplied SOS, exact |
|---|---:|---:|---:|---:|
| $C_5$, trivial | $163708069/25000000$ | $6.548322786365$ | $2.637\times10^{-8}$ | $6435824435/1000001601$ |
| $D_5$, trivial | $557252943/100000000$ | $5.572529457881$ | $2.789\times10^{-8}$ | $5360171226/1000001599$ |
| $F_{20}$, quadratic | $483566567/100000000$ | $4.835665691036$ | $2.104\times10^{-8}$ | $22195565/5000008$ |

Use the exact fractions in the [companion machine-readable report](certificates/lift-audit.json) for inequalities or rounding. Its seven SHA-256 digests identify the files reviewed. A separate OpenAI Codex subagent performed this review. It independently implemented the polynomial expansion, rational elimination and physical witness sums. The main research agent generated the matrices and the numerical examples. This is an internal computational and mathematical review. The testing program uses Python's standard library and arbitrary-precision rational arithmetic. It imports neither the generation script, a numerical solver, nor the official checker.

## Reconstructing the matrix identity

Index five real planar vectors by $0,\ldots,4$. Set the zeroth to $(1,0)$. For the other vectors write $(c_i,s_i)$. Every term $\prod_j\langle v_j,v_{\pi(j)}\rangle$ is homogeneous of degree two in each vector. For each of the 120 permutations I expanded each directed permutation edge into the cosine or sine coordinate. Edges incident to site zero must use cosine. A self-loop contributes two powers at its site. This gives the coefficients of the permanent minus the character-weighted subgroup sum, independent of any polynomial expansion in the generator. Translations have coefficient $+1$ in the generalized matrix function for all three characters. For $D_5$ the slope $-1$ also has coefficient $+1$; for the quadratic $F_{20}$ character the slopes $\pm1$ have coefficient $+1$ and the slopes $\pm2$ have coefficient $-1$. Off-subgroup permutations have coefficient zero in the generalized matrix function.

I compared this expansion times $\prod_{i=1}^3(c_i^2+s_i^2)$, with the corresponding margin times the lifted norm product subtracted, against the full double sum $\sum_{a,b} Q_{ab}v_av_b$. The basis is $v_a=\prod_i c_i^{d_i-a_i}s_i^{a_i}$, where $d=(2,2,2,1)$ and $0\le a_i\le d_i$. All 375 coefficient slots agree exactly in every case. Fractional elimination tests symmetry first, checks every pivot in each connected matrix block, and requires every residual entry in a zero-pivot column to vanish. Each $54\times54$ Gram matrix has rank 54 and all pivots strictly positive.

On unit vectors the three multiplier factors equal one, also at $c_i=0$, where slope coordinates become singular. For general nonzero vectors, normalize each independently. Permanent, character sum and diagonal product all acquire the same scale $\prod_i\|v_i\|^2$. If a vector is zero, both sides of the inequality vanish. This includes ranks zero and one. Positive definiteness even gives a strict normalized inequality at the reported lower endpoint because the homogeneous basis does not vanish simultaneously on the product of unit circles.

## Independent obstruction to unmultiplied sums of squares

From each list of 81 supplied moments I reconstructed $H_{ab}=y_{a+b}$ on the 16 squarefree basis elements. Exact elimination gave rank 16 with positive pivots in every case. Let $P$ denote the unnormalized chart polynomial for the matrix-function gap and $D=\prod_i(1+x_i^2)$ the normalizing polynomial. The associated linear functional $L$ satisfies $L(D)>0$. Applying it to the independently reconstructed $P$ gives exactly the three quotients $L(P)/L(D)$ in the last column. If $P-cD=z^\top Qz$ with $Q\succeq0$, then $L(P)-cL(D)=\mathrm{tr}(QH)\ge0$. In each case the physical lower bound exceeds this upper bound on unmultiplied SOS margins. The separations exceed $0.1125,0.2123,0.3965$, respectively.

The obstruction holds for every real polynomial SOS in these coordinates. Each variable occurs to degree at most two in $P-cD$. If a putative square summand $f_j$ has maximal degree $k$ in one variable, the coefficient of degree $2k$ in $\sum_j f_j^2$ is the sum of squares of the leading coefficients at degree $k$. This polynomial is nonzero. Therefore all summands have degree at most one in each variable and all belong to the official squarefree span. In particular each displayed margin supplies a concrete strictly positive polynomial that fails to be a polynomial SOS before multiplication. The larger certificate proves the matrix inequality independently of the scoring protocol. The published checker requires a $16\times16$ Gram without a multiplier, and a benchmark V-score or acceptance cannot be inferred for the lifted margins.

## Physical upper bounds and deliberate corruptions

For each rational example I rebuilt $A_{ij}=1+x_ix_j$, summed the 120 rational permutation products for the permanent, and evaluated the signed subgroup sum explicitly. Dividing by $\prod A_{ii}>0$ exactly reproduces the supplied upper fraction. Each set has at least two distinct slopes, giving rank exactly two. These examples bound the physical optimum from above. The exact rational moment functionals bound the achievable unmultiplied-SOS margin from above.

Six deliberately altered data inputs were rejected individually. They change the claimed lower margin, replace a Gram pivot by $-1$, alter one Gram entry asymmetrically, change the dual quotient, replace a moment-matrix diagonal by $-1$, or alter one physical-example slope. Those checks operate on in-memory copies.

From the materials root run the following commands, with ordinary Python assertions enabled.

~~~text
python -B certificates/audit_lifts.py certificates --output audit-local.json
python -B certificates/audit_negative_controls.py certificates
~~~

For a redistributed copy, the primary audit accepts a directory containing the seven JSON inputs as a positional argument and an optional output file via --output. The public-run comparison and literature search are separate from this calculation. The independently regenerated data establish separation from all original polynomial SOS certificates and do not constitute a literature-wide priority search or an organizer decision.
