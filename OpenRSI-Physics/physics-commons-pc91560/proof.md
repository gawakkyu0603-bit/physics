# Concavity of the Schmidt sum at a beam splitter with vacuum

**Theorem.** For the fixed normalized input in [Physics Commons PC-91560](https://github.com/OpenRSI-Foundation/physics-commons/issues/15708), the sum $S(T)$ of output Schmidt coefficients is concave on $[0,1]$, allowing the value $+\infty$. Consequently
$$
 S(T)\le S(1/2).
$$
In fact $S$ is nondecreasing on $[0,1/2]$ and nonincreasing on $[1/2,1]$. For finite photon support other than vacuum, the concavity is strict and the maximum unique.

This answers the logarithmic-negativity question in [Lupu-Gladstein, Hertz, Heshami and Goldberg, page 4](https://arxiv.org/pdf/2411.03423#page=4). Since $2\log_2$ is increasing and concave, the same concavity conclusion holds for logarithmic negativity. The input is unchanged throughout the comparison.

The proof first transfers one step of a matrix map between the two arguments of root fidelity. It then uses a truncated Hankel matrix to turn these steps into binomial approximations to the splitter coefficients.

## 1. One step of root fidelity

For finite positive semidefinite matrices write the unsquared fidelity as
$$
 F(P,Q)=\operatorname{Tr}\sqrt{P^{1/2}QP^{1/2}}.
$$
No trace normalization is required. For positive definite $P,Q$ the [variational formula, Watrous, Theorem 3.19](https://cs.uwaterloo.ca/~watrous/TQI/TQI.3.pdf#page=25) takes the form
$$
 2F(P,Q)=\min_{M>0}\big[\operatorname{Tr}(PM)+\operatorname{Tr}(QM^{-1})\big],
 \qquad MPM=Q\ \text{at the minimum}.                         \tag{1}
$$
Indeed set $K=P^{1/2}MP^{1/2}$ and $R=(P^{1/2}QP^{1/2})^{1/2}$. The excess over $2F$ is
$\operatorname{Tr}[(K-R)K^{-1}(K-R)]\ge0$,
with equality at $K=R$. In particular the two traces in (1) then both equal $F$.

Let $Z$ be any square complex matrix of the same size, and use the trace-adjoint maps
$$
 \Phi(X)=X+ZXZ^*,\qquad \Phi^*(X)=X+Z^*XZ.
$$

**Lemma.** For positive semidefinite $A,B$,
$$
 F(A,(\Phi^*)^2 B)+F(\Phi^2 A,B)\le 2F(\Phi A,\Phi^* B).         \tag{2}
$$

**Proof.** Initially suppose $A,B>0$. Put $P=\Phi A$, $Q=\Phi^*B$, and take the minimizer $M$ of (1) for $P,Q$. Set
$$
 U=\Phi^*(M),\qquad V=[\Phi(M^{-1})]^{-1}.
$$
The key identity is
$$
 M\Phi(U^{-1})M+\Phi^*(V)=2M.                                  \tag{3}
$$
To check it, conjugate both sides by $M^{-1/2}$ and put $X=M^{1/2}ZM^{-1/2}$. Define $D=(I+X^*X)^{-1}$ and $E=(I+XX^*)^{-1}$. The two terms on the left become
$$
 D+XDX^*,\qquad E+X^*EX.
$$
Since $XD=EX$, one has $XDX^*=I-E$ and $X^*EX=I-D$. This proves (3).

Use $U$ as a trial matrix in (1) for the first term of (2), and $V$ for the second. Moving maps across traces gives
$$
 \begin{aligned}
 2F(A,\Phi^* Q)&\le \operatorname{Tr}(PM)+\operatorname{Tr}(Q\Phi(U^{-1})),\\
 2F(\Phi P,B)&\le \operatorname{Tr}(P\Phi^*(V))+\operatorname{Tr}(QM^{-1}).
 \end{aligned}
$$
The two middle terms sum to $2\operatorname{Tr}(PM)$ by $Q=MPM$ and (3). The outer terms sum to $2F(P,Q)$. This gives (2). For general $A,B$ add $\epsilon I$ to each and take $\epsilon\downarrow0$, using continuity of the finite-dimensional positive square root. $\square$

In particular, for any integer $m\ge2$,
$$
 f_j=F(\Phi^j A,(\Phi^*)^{m-j}B),\qquad 0\le j\le m,            \tag{4}
$$
has $f_{j-1}+f_{j+1}\le2f_j$ for every interior index. This follows by applying (2) to $\Phi^{j-1} A$ and $(\Phi^*)^{m-j-1} B$.

## 2. Binomial approximation at fixed photon cutoff

Suppose $c_n=0$ for $n>N$. On the basis $e_0,\ldots,e_N$ set
$$
 H_{ab}=\sqrt{(a+b)!}\,c_{a+b},\qquad
 L e_i=e_{i+1}\quad (i<N),\qquad L e_N=0 .
$$
Then $L^* H=HL$, including the last row and column because of the zero tail. For $s\in[0,1]$ write $D(s)=\operatorname{diag}(s^a/a!)_{a=0}^N$, with constant term one. The splitter matrix is exactly
$$
 C(T)=D(T)^{1/2}H D(1-T)^{1/2}.                                 \tag{5}
$$
For any diagonal nonnegative $D_1,D_2$ we have
$$
 \|D_1^{1/2}H D_2^{1/2}\|_1=F(D_1,H D_2 H^*),                  \tag{6}
$$
by multiplying the matrix inside the norm by its adjoint. These formulas allow arbitrary complex input amplitudes.

For each $m$ take $Z=L/\sqrt m$, $A=e_0e_0^*$, $B=HAH^*$ in (4). The binomial theorem and the intertwining relation give
$$
 \Phi^j A=D_{m,j},\qquad
 (\Phi^*)^{m-j} B=H D_{m,m-j}H^*,\qquad
 D_{m,j}=\operatorname{diag}\left(\binom ja m^{-a}\right)_{a=0}^N ,
$$
with $\binom ja=0$ for $a>j$. Thus (4) and (6) prove discrete concavity of the corresponding trace norms.

If $j/m\to T$ as $m\to\infty$, the diagonal entries of $D_{m,j}$ converge to those of $D(T)$ by the falling-factorial formula. The other diagonal converges to $D(1-T)$, so $f_j\to S(T)$ by (5)–(6). The linear interpolant through $(j/m,f_j)$ is concave for each $m$. Both adjacent grid values tend to $S(T)$ at each $T$, hence the interpolants converge pointwise to $S$. Passing to the limit in the concavity inequalities proves the finite-support claim.

For the strict assertion let $N\ge1$ be the last occupied photon number. Reversing the columns of $H$ makes it triangular with nonzero diagonal $\sqrt{N!}c_N$. Thus $C(T)$ is invertible on the open interval, where $\operatorname{Tr}\sqrt{C(T)C(T)^*}$ is real analytic by analytic functional calculus on the positive definite cone. Its Hilbert–Schmidt norm is one by the binomial theorem. The Schmidt sum is therefore strictly larger than one in the interior and equals one at both endpoints. Equality on a nontrivial chord of a concave function would force an affine segment, hence by analyticity an affine function on the entire interior, contrary to these endpoint values and continuity.

## 3. Infinite inputs

Use the damping argument indicated in the [problem statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/15708). It also passes the full concavity inequality to the limit. For $0<r<1$, use $r^n c_n$ without renormalization, which is allowed by homogeneity. The anti-diagonal at photon number $n$ has rank at most $n+1$ and Hilbert–Schmidt norm $r^n|c_n|$. Its trace norm is therefore bounded by $\sqrt{n+1}\,r^n|c_n|$. These bounds sum by Cauchy–Schwarz, uniformly in $T$. The damped sum $S_r(T)$ is a limit of finite-support concave functions and is concave.

For each $T$, $C(T)$ is Hilbert–Schmidt, and damping gives the matrix $R_r C(T) R_r$ with $R_r=\operatorname{diag}(1,r,r^2,\ldots)$. It converges in Hilbert–Schmidt norm to $C(T)$ as $r\uparrow1$. In particular each fixed singular value converges, so finite partial sums give
$$
 S(T)\le\liminf_{r\uparrow1} S_r(T).
$$
The reverse upper bound holds because $R_r$ is a contraction when $S(T)<\infty$, and is automatic otherwise. This proves pointwise convergence even at infinite values. Concavity passes to the extended limit at all strictly interior mixing weights. In particular an infinite value at one interior point forces infinite values throughout the open interval.

Finally $C(1-T)=C(T)^{\mathsf T}$, so the Schmidt sums agree. Every point between $T$ and $1-T$ has value at least $S(T)$ by concavity. This proves both monotonicity statements and the desired global bound.

## 4. A finite analogue for symmetric qubits

The grid inequality also applies directly to every permutation-invariant pure vector of $m$ qubits. Write that vector as $\sum_{n=0}^m b_n|D_m^n\rangle$, where $|D_m^n\rangle$ is the normalized uniform superposition of strings with $n$ ones. Grouping $j$ qubits against the other $m-j$ gives, in their two Dicke bases, the coefficient matrix
$$
 b_{a+b}\sqrt{\binom ja\binom{m-j}{b}\big/\binom m{a+b}} .
$$
This follows by counting strings of each pair of weights. Pad the matrix to size $m+1$ with zeros. It is exactly $D_{m,j}^{1/2}H D_{m,m-j}^{1/2}$ with $H_{ab}=m^{(a+b)/2}b_{a+b}/\sqrt{\binom m{a+b}}$ for $a+b\le m$ and zero otherwise. The same shift relation still holds. Thus (4) proves discrete concavity of these Schmidt sums in the number of qubits placed on one side, with a maximum at the most even split.

## Verification

The proof is analytic. The optional [standard-library checks](check.py) test the variational identity with noncommuting rational matrices, the Hankel intertwining and both binomial recurrences, and sample strict concavity on number states by rational square-root enclosures. See the [recorded output](check_output.txt) and [research record](log.md).
