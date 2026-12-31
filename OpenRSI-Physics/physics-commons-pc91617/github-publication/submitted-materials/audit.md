# Independent review of the IFJK inequalities

| File | SHA-256 |
| --- | --- |
| [Proof](proof.md) | 37A3111E7EBB7FED9BC1C16F983AC75718DD9EA180C6B4F13EB82DE0F129706C |
| [Checker](check.py) | 362805F37ABF22DE0415290065ED9735DE509896FC1EFA83635A79891838ADC2 |

**Scope and verdict.** I found no gap in the inequalities or the complete Shannon equality classification. The four-bit result asked for in [the original issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/15871) and the common closed-edge vertex witness are already in [Appendix C of the pinned prior manuscript](https://github.com/huangliangmengdie/seven-bits-mubs/blob/156ee2bb6664441c9cda2acfefb94ffc65d6c08e/Manuscript/angles.tex#L65-L140). Its Appendix D concerns a different quadruple. The additional claims reviewed here are the ordered quadratic bound, the IFJK equality locus with all its rays, strictness off that locus, and the purity gap. The comparison is limited to the cited work.

## Inequalities

- Multiplying the original adjoint matrices by the vertex basis confirms the pair table including the phase conjugation in $W_a$. I kept the pair order fixed. Swaps inside a pair leave $Q_2$ unchanged. Empty conditional bits are harmless since $4st/(s+t)\le s+t$ for nonnegative probabilities, and each correlation squared divided by the pair weight is at most a quarter of that weight.
- The two squared label biases for each pair of matchings sum to twice the sum of the two squared row differences. Combining the two frames uses $(P-R)^2+4\Re(A\bar C)^2=p^2-4\Im(A\bar C)^2$ and the second-row counterpart. This gives (1). The real correlation matrix transforms by left and right orthogonal factors, so $M$ is unchanged. The unweighted subtraction of $RS$ in §3 is valid by bounding $r(C,D)^2$ **after** collecting the coefficient $1/(R+S)-1\ge0$.
- Division by $PQ$ gives coefficients $uk,v/k$ for the two remaining squared cosines and $2u,2v$ for the two squared sines. The maximizing matrices have trace $\lambda-2$ and determinant $-2\lambda z$. For $k\ge1$, $Y$ lies in $[0,1]$ and the derivative of $t(t+2-k)$ at $Y+k-1$ is $2Y+k>0$. Hence the root comparison also works when $z=0$ and $k\ge2$, where choosing the smaller root could invalidate the bound. Substitution leaves the stated nonnegative square and $Y(1-Y)/(2k)$. Passing to zero amplitudes in the original continuous inequalities avoids division by zero.
- For §5, unbiasedness makes the traceless diagonal subspaces of $I,F$ mutually orthogonal and orthogonal to the vertex diagonal. Each off-diagonal entry belongs to at most one of the two matching blocks. Thus the diagonal and off-diagonal squared norms are each charged at most twice. For orthogonal equal mixtures this gives total collision probability at most $3/2$. The Jensen estimate exceeds four bits by $4\log_2(4/3)$, multiplied in the spectral mixture by $\sum_{i\ne j}\lambda_i\lambda_j=1-\operatorname{tr}\rho^2$.

## Equality

The binary minorants and every subsequent slack must vanish separately. A partially occupied $T$ pair must have zero correlation and a deterministic conditional bit. A fully occupied fair one must have equal, relatively real inputs. I checked the following potential exceptions.

1. With one deterministic matching label and a two-point support, the other matching fixes equal masses. A deterministic conditional bit on the occupied edge would force imaginary relative phase. The other matching and the three fair $W_1$ bits already bring the sum to at least $9/2$ after counting the two fair $I,F$ labels. A fair occupied edge instead gives exactly the real signed edge midpoints with the stated conditions.
2. With two fair matching labels and an absent row, all phases on edges must be real. The two other labels must be deterministic, forcing a signed row midpoint. With both rows present, regard each complex number as a real two-vector. The two nonzero row spans are perpendicular, hence both lines. Equal moduli within each row leave exactly one occupied position per rotated row. Separation forces equal row masses. Coupling forces the deterministic $W_a$ outcome and all five phases imaginary.
3. Single vertices require precisely the two incident real phases. Distinct equality rays cannot have identical data. The deterministic labels identify vertices and edges, edge signs have disjoint $I$ supports, row midpoints are separated by $J$ support and $F$ labels, and deterministic $F$ identifies the last family. Strict concavity therefore excludes mixed equality independently of §5.

## Cross-checks

I reran the supplied exact checker with isolated Python and bytecode disabled. The counts matched [the recorded output](check_output.txt), including the 3,000 orthogonal-mixture tests.

For an independent floating-point check, I used the original four matrices, without the matching decomposition. In vertex coordinates I took all nonempty supports with nonzero entries eighth roots of unity, fixing the first occupied entry to one and normalizing. This gives 820 rays. The five phases independently ranged over $1,i,(5+12i)/13,(12+5i)/13$. For each tuple let $j,k$ be the numbers of real phases in the two matchings. The predicted count is

$$
jk+4[ j=k=2 ]+4[a\text{ real}]([j=2]+[k=2])+2[\text{all imaginary}].
$$

Across 839,680 evaluations, the four-bit counts agreed tuple by tuple within a tolerance of $10^{-10}$. There were 402 hits in 215 tuples, with distinct distributions within each tuple after rounding to nine decimal places. The next smallest entropy was above 4.1175 on this finite grid. The minimum quadratic sum was within $2\cdot10^{-15}$ of four. I also tested 2,048 independent continuous-phase samples with $\rho=GG^\dagger/\operatorname{tr}(GG^\dagger)$ for complex Gaussian $4\times4$ matrices $G$ (NumPy default generator, seed 271828). All purity, collision and quadratic inequalities held. These finite checks are diagnostics only.
