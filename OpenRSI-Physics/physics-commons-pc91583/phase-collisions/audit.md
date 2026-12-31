# Independent review and finite stabilizer checks for PC-91583

I found no gap in the cubic criterion or the cutoff-two classification for unit phases. I also checked the cutoff-two infinitesimal argument for a nonunit modulus. Discrete stabilizers can survive even when the orbit has full dimension. The test and reflection example in the cutoff-two extension arose in the course of this review. All stabilizers here refer to represented unitaries fixing the ket, including its phase.

I reviewed the cubic proof with SHA-256 prefix CFF7AF05F798, its checker 485C7B5B654F, the separate quadratic group argument 48FAEA09D7D0 and its checker 6CA2F656FBFF. The additional classification and cutoff-two checker have prefixes CBDF61876012 and DBE4019610B3.

## Scope and cubic argument

[The proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15755) was answered by [Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/15843), whose [fixed proof](https://github.com/QingyunQian/OpenProblemHunter/blob/4fac3448a61218761d029337864c56b3916e9d62/problems/quantum-information/PC-091583-gaussian-orbit-three-rows/submission/solution.md) permits distinct neighboring reduced phases. [Mamon (J29)](https://arxiv.org/pdf/2506.07995v5#page=46) stops at two photons even for higher cutoffs. The cubic theorem concerns a different, larger support. [Table I and Theorem 1](https://arxiv.org/pdf/2506.07995v5#page=3) justify the ket rank calculation and restriction to all four groups.

The degree comparisons require the full output. The symmetric creation tensor and the displacement vanish before any nonunitary change of coordinates. The vacuum eliminates the scalar. Removing one copy of the largest occupied label in the reversed indexing preserves order inside the corresponding lexicographic block, even for triple occupancy. Thus the exponents after diagonal substitution are $p_k-q_k$ at degrees one and two, with the additional $r_i-q_i$ at degree three. The diagonal substitution conjugates the passive matrix by $S^T$ and can destroy Hermiticity. The algebraic lemma allows this.

In the cubic equation at $(i,i,j)$, $j>i$, the first contraction equals $w_i(AM)_{ij}$ after the diagonal entry has vanished. This includes $t=j$ with factor $\sqrt2$. In the other contraction the correction at $t=i$ is $(\sqrt6-\sqrt2)w_i v_iA_{ji}$. Skew symmetry therefore leaves $\sqrt6-3\sqrt2+2>0$. The lower triangle vanishes, then $AM=0$. The column identity proves $A=0$ without dividing by $\det M$. In particular $m=2,\zeta=2$ gives a genuinely singular quadratic matrix.

## Exact stabilizers for unit phases

For a finite polynomial with nonzero vacuum coefficient, a fixing Gaussian unitary must be passive. The transformed vacuum is an exponential of a linear plus quadratic polynomial, by the annihilation equations. Applying the transformed creation operators multiplies that exponential by a polynomial. If their product equals the original polynomial, restriction to a line through zero gives an exponential equal to a rational function. Its logarithmic derivative at infinity forces the exponent on each line to be constant. Hence the displacement and squeezing vanish. The nonzero vacuum coefficient fixes the scalar phase. Every group under consideration contains all passive implementations.

For $|v_i|=1$ the kernel of $K$ consists exactly of vectors with sum zero on each maximal consecutive constant block. Consecutive row differences impose the vanishing prefix sums at block boundaries. The identity
$$
 M^\dagger M-d^2 I=K^\dagger K+d(\mathbf1\mathbf1^T+\bar v v^T)
$$
gives this same kernel for the left side, also for $MM^\dagger-d^2 I$ by conjugation. The passive stabilizer preserves this space and its orthogonal complement. With $T=U-I$, the identities $Tv=0$ and $TM=M\bar T$ force $T$ to vanish on successive normalized block indicators by the strict singular-value inequality on their span. In real contrast coordinates the remaining form is $d$ times the diagonal matrix of repeated block phases. Rephasing each contrast by a square root leaves the full real orthogonal group $O(k)$, including mixing across different blocks. Here $k$ counts adjacent equalities. For the lexicographic ratio of order $h$ these occur exactly at multiples of $h$ among $1,\ldots,m-1$, giving $k=\lfloor(m-1)/h\rfloor$. The Lie dimension is $k(k-1)/2$.

As an additional check, for $\zeta=1$ and full support through $L\ge3$, the exact stabilizer is the permutation group. Through degree two the matrix is real orthogonal and fixes $\mathbf1$. With $p_j=\sum_i x_i^j$, the cubic part satisfies
$$
 6P_3=p_1^3+3(\sqrt2-1)p_1p_2+(\sqrt6-3\sqrt2+2)p_3
$$
after normalizing the vacuum. Thus $p_3$ is invariant. For each column this forces $\sum_i U_{ij}^2(1-U_{ij})=0$, so each entry is zero or one. Conversely every permutation preserves the full equal-coefficient ket.

## Nonunit modulus at cutoff two

For $0<|\zeta|\ne1$, $u_i=\zeta^{i(i+1)/2}$ and $c_i=d\zeta^i u_i$, the moduli $|c_i|$ are distinct. In the infinitesimal column induction the pivot component is purely imaginary by its row and real by Hermiticity. The first later nonzero component would force two equal moduli. This establishes full dimension. Replacing the generator by $U-I$ at this step would fail, as a real diagonal difference could survive. Instead $(U-U^\dagger)/i$ is an infinitesimal stabilizer, proving that every stabilizing unitary is an involution.

I checked the finite test in both directions. The negative eigenspace is invariant under the real self-adjoint map $x\mapsto M\bar x$. After complex rescaling of any of its nonzero real eigenvectors, the leading entry is one and its row forces $M\bar a=c_i a$. The two-by-two linear system for $(a_j,\bar a_j)$ has determinant $|c_i|^2-|c_j|^2$, giving precisely the stated formula. The only remaining test is $u^T\bar a=0$. Accepted directions are mutually orthogonal by their distinct eigenvalues for $MM^\dagger$. Each gives a valid reflection, and these generate all involutions by the negative-eigenspace argument. The small-radius estimate uses $F_j/c_i=O(|\zeta|^{j-i})$ and $c_j/c_i\to0$. Thus a test cannot vanish identically on a ray.

For the last pivot the condition simplifies to
$$
 d+|\zeta|^{2m}-\sqrt2 |\zeta|^2\bar\zeta^{m-1}=0 .
$$
It forces $\zeta^{m-1}>0$ real. The positive radial polynomial has one turning point and opposite derivative signs at one for $m=2$ and $m\ge3$. Hence there is exactly one nonunit radius for this pivot. In two modes this exhausts all pivots and gives the exceptional ratio approximately $1.11701298251224$. For more modes the final pivot gives examples and the other pivots must still be tested.

## Reproduction

I reran all three supplied checkers. The cubic script passed its 2,964 index checks, 120 Gaussian ranks, 54 complex passive ranks and six cutoff-two comparisons. The separate block test passed all 1,016 ranks and its cross-block mixing test. The cutoff-two script passed 80 unit-root and 32 off-circle examples. A nonzero specialized minor certifies a lower bound on the original rank. The upper bounds for deficient cases come from the analytic stabilizer.

I also differentiated the symmetric coefficient tensors directly and computed exact rational ranks after restriction of scalars from $\mathbb Q(i,\sqrt2,\sqrt3)$. Each matrix entry acts by multiplication on the eight basis elements $i^a(\sqrt2)^b(\sqrt3)^c$ with exponents in $\{0,1\}$. For $1\le m\le6$ and indices $j=0,\ldots,m-1$, let $E_j=1$, $G_j=2^j$, $H_j=(j\bmod 2)+i(-1)^j$, $Q_j=j+1+i(j^2-3)$. The five pairs $(v,w)=(E,E),(E,Q),(G,H),(Q,E),(H,G)$ all gave rational rank $8m^2$, hence complex rank $m^2$, in all 30 tests.

For all $2\le m\le20$ I also located the exceptional radius of the last pivot by 61 rational bisections, comparing $s^{2m}-1$ with $\sqrt2(s^{m+1}-1)$ via signs and squares. At the $m-1$ possible angles I numerically tested the reflection with last two vector components $(\bar\zeta^m,-1)$. The largest entrywise residual for unitarity, $Uu=u$ and $UMU^T=M$ in all 190 examples was below $7\cdot10^{-16}$. This numerical test supplements the analytic classification.
