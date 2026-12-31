# Independent review of “One full row rank factor suffices”

**Reviewed manuscript.** full-one.md, SHA-256 **171FCB1A9DF9A6C37FBEBD0E96AD30CA427D6AD35F194283843BFCA17BE04761**. I checked the argument against [PC-91640, proposal #15993](https://github.com/OpenRSI-Foundation/physics-commons/issues/15993), [Yang and Gour, arXiv:2612.06433v1](https://arxiv.org/pdf/2612.06433v1) (YG), especially (26)–(31), (36)–(43), and the moving-base lower bound in §1 of the singular criterion (5FACE832…).

**Verdict.** I found no mathematical gap in the stated result for $1<p<2$. The proof removes the extra injectivity condition in the earlier one-factor argument. It works with arbitrary rank loss and degeneracy in the second factor. The first factor must be of full row rank after restricting the output rows to a common support for its entire matrix subspace. Exchange of factors and simultaneous adjunction are valid. Deleting rows on which only the base point vanishes would generally change the problem. The proof does not settle the case when neither factor has either full support after the permitted reductions.

## 1. Marginal gap and small coefficients

The Schmidt phases may be chosen so that $A_0\to X_1$ and $u_0\to X_2$. Compactness allows joint convergence of the remaining orthonormal vectors after subselection, including within repeated and zero singular subspaces. All the test vectors belong to $K_1$. Their squared norms are one by orthogonality. The first marginal tends to a positive matrix, and the tested outputs stay in a common compact positive neighborhood after choosing the fixed exceptional weight $\delta$ small enough. There the Hessian of $h$ is uniformly negative definite, also at repeated eigenvalues. Thus the constant in (2) is independent of the smallest Schmidt weight.

For a selected set $S$ of size one or two and $r=\min_{j\in S}\lambda_j^2$, subtraction of the exceptional masses leaves nonnegative coordinates. In fact $r\delta\le\lambda_j^2$ for each selected index, and $r(1-|S|\delta)<\lambda_0^2$ eventually. The residual sum is $1-r$ and its normalized zeroth coordinate tends to one. Each exceptional test stays in the local neighborhood since its distance from $B_0$ is bounded by $1-\sqrt{1-|S|\delta}+\sqrt{|S|\delta}$. Parseval applied conditionally on this event bounds the norm of each Fourier coefficient by $Ct/\sqrt r$. The coefficient for a pair of positive indices is $\delta B_j B_k^*$, so rescaling costs $\lambda_j\lambda_k/\sqrt r=\max(\lambda_j,\lambda_k)$. For a singleton, the constant term gives $\lambda_j a_j\le C(t+\lambda_j a_0)$. Hence
$$
 (\lambda_0^2-C\textstyle\sum_{j>0}\lambda_j^2)a_0
 \le Ct\textstyle\sum_{j>0}\lambda_j .
$$
The left coefficient tends to one and the sum on the right tends to zero in fixed dimension. This proves the required little-oh estimate without a lower bound on nonzero $\lambda_j$. Exactly zero coefficients disappear. The case $g=0$ follows from the same inequalities without division by $t$.

For (3), the weight $D$ is held fixed during phase averaging. The tangent plane at a scaled $\rho$ gives local nonnegativity of $H(B,B)$. Its mean is $g/\alpha+O(g^2)$, so the absolute value of every Fourier coefficient is $O(g)$ by positivity. The Hilbert norm term contributes no nonconstant coefficient. This additional order of smallness is used in (5).

## 2. Replacement outside the first subspace

On the subsequence with $g>0$, every omitted coefficient has size $O(t)$. The retained row Gram matrix of $\rho^{-1/2}B_j$ differs from identity by $O(t/\lambda_j)$, with error $o(t)$ for index zero. The cross Gram matrix against an earlier retained block $k$ has norm $O(t/\lambda_j)$ as well. Corrections of earlier blocks obey this same bound because $\lambda_k\ge\lambda_j$. The number of steps is bounded by $\dim K_2$, and every retained error tends to zero. Thus each projected Gram matrix is invertible eventually, even in a limiting configuration using all available columns. The construction itself rules out retaining more row blocks than can fit. No rate shared by all the large coefficients is needed.

The $L_j$ are orthonormal for the Hilbert–Schmidt inner product and have squared length $h(\rho)$ in the weighted inner product, with zero weighted cross terms. In particular
$$
 T_j L_0^* = m^{-1}\big(A_j L_0^*-c_j\rho\big),\qquad
 c_j=\operatorname{Tr}(D A_j L_0^*)/h(\rho).
$$
For $j>0$, $L_0=A_0/\lambda_0+o(t)$ and (3) imply $c_j=o(t)$. Since $A_j A_0^*=O(t)$, $m,\lambda_0\to1$, $\|T_j\|=O(t)$ and $L_0\to X_1$, this gives (5). Replacing the weighted projection by an unweighted one would not automatically give the derivative cancellation in (6).

The replacement need not preserve $K_1$. After this step the only use of the first local minimum is through the original phase experiment involving the $A_j$. The vectors $V_a$ still belong to $K_2$. In the proof of $h(\eta)\ge q_2$ they need not be orthogonal. Weighting each normalized output by its squared input norm gives a probability average with barycenter $\eta$. Its inputs stay uniformly near the second minimizing ray. Both derivative cancellations in (6) follow by expanding in the $L_a$ and $T_j$, since $\operatorname{Tr}D T_j L_a^*=0$. This requires only the existence of the first derivative of $f$ at $Y$. It imposes no bound on negative powers of the second marginal as its rank changes.

## 3. Compensation

For the ordinary phase test the constant term of $BB^*-\rho$ vanishes exactly. The terms with two positive indices are $o(t)$ by (1), even if both indices are retained. All the other coefficients divided by $t$ converge by (5), uniformly in phase since the number of terms is fixed. The first derivative of $h$ averages to zero at the actual $\rho$, and the continuous Hessian converges to its value at $\rho_*$. With $D_*=\rho_*^{\alpha-1}$ and $L=UX_1^*+X_1U^*$, comparison of the two expansions gives
$$
 -\tfrac12 D^2 h(\rho_*)[L,L]
 =\alpha\big(\operatorname{Tr}D_*UU^*-A_{X_1}(U)+\operatorname{Re} C_{X_1}(U)\big).
$$
This is an ambient identity, valid even if $U$ is neither tangent nor in $K_1$. Independent complex phases kill the complex bilinear term, including its diagonal entries. The remaining Hermitian terms average to the sum in (7), with the stated coefficient $\alpha$.

## 4. Mixed comparison and strictness

When $\Delta_X W=0$, the second factor of the tensor as a whole belongs to $V_2\cap\ker\Delta_{X_2}$ by the individual null-block projection. Individual $u_j^0$ in the original expansion need not belong to this smaller space. One can change the second orthonormal basis to a basis adapted to that kernel. The sum $\sum_j A_{X_1}(W_j)$ is invariant under this change because $A_{X_1}$ is Hermitian. This reconciles the coefficient vector in (8) with the original one in (7).

On the entire first matrix space the ratio $e_p/g_p$ is strictly less than one on each available pair, including repeated positive nodes. On support-to-null pairs it is zero. Full row rank excludes a null–null block in this factor. Thus a common $\kappa<1$ exists, and the contraction estimate uses $\kappa G_1$ and $D_2$ in YG Lemma 7. It needs no phase test at a first-factor local minimum in the enlarged space. The second phase test is valid on $V_2\cap\ker\Delta_{X_2}$ by YG (41) without quadratic growth. The nonnegative gaps in YG (43) are entrywise inequalities applicable to these ambient matrices.

Equality in (8) forces $\ker(I\otimes D_2)$ because $G_1>0$ and $1-\kappa>0$. Hence the bilinear contraction vanishes. The skew-Hermitian gap first forces a Hermitian support block. Only then does the zero contraction force every entry of that block to vanish. A pair involving just one null coordinate has positive gap by $g_p(s,u)<s^{p-2}$ for $s,u>0$, including equality of $s,u$. Two null row coordinates are impossible, since the first factor has no null rows. Thus any surviving block has two null column coordinates and support row coordinates. Each first-factor slice is pure upper-right, including in the original second basis, and consequently contributes zero to (7).

## 5. Limit argument

The actual normalization is $\|Y+T\|=1/m$ and $k(Y+T)=m^{-p}(q_1+t^2)$. No Hilbert orthogonality of $Y,T$ is required. The smooth marginal quotient has no first-order term by (6), and the linear coefficient at $X$ along $W$ vanishes because the limiting second basis vectors with $j>0$ are orthogonal to $X_2$. The moving-base lemma is valid on the ambient matrix space at $Y$, including a zero direction $W$ and a nonzero null–null block. In the finite alternative the lower bound for the quotient splits into
$$
 q_2\big[1-\alpha\sum_{j>0}(\operatorname{Tr}D_* W_j W_j^*-A_{X_1}(W_j))\big]
 +\alpha\big[A_X(W)-\operatorname{Re} C_X(W)-q_2\sum_{j>0} A_{X_1}(W_j)\big].
$$
Both terms are nonnegative. If the second is zero, the first is $q_2>0$, including when $W=0$. This gives the contradiction on each selected subsequence. A uniform positive lower bound over all possible subsequences is unnecessary.

## Numerical stress checks

I used independent floating-point calculations as diagnostics for two potentially delicate steps. Put $b=0.04$, $S=\operatorname{diag}(\sqrt{1-2b^2},b,b)$ and let $X_0,X_1',X_2'$ be the three disjoint horizontal placements of $S$ in $3\times9$ matrices. With $s=e^3$ the Schmidt blocks were
$$
 \sqrt{1-e^2-e^4-3s^2}X_0,\quad
 eX_1'+sE_{23},\quad e^2 X_2'+sE_{35},\quad
 s(E_{22}-E_{33})/\sqrt2 .
$$
The second directions were $E_{11},E_{12},E_{13},E_{21}$ in $2\times3$. For $p=1.2,1.5,1.8$ and $e=0.16,0.08,0.04,0.02$, the first three retained frames satisfied the Gram and weighted orthogonality tests to absolute tolerance $10^{-12}$. In all three runs $\|T_0\|/t$ and the maximum residual of (5) divided by $t$ decreased at each step. At $e=0.02$ they were below $1.4\cdot10^{-4}$ and $5.2\cdot10^{-6}$, respectively.

For (8) I used the entire $2\times3$ first space with singular values $\sqrt{1-z},\sqrt z$ for $z=0.25,0.5,0.8$. In the second $6\times6$ space the base was $S$ in the top-left block, and the three directions were a copy of $S$ in the top-right block and $E_{23},E_{32}$. Real polarization of the difference in (8) gave nine real symmetric matrices of size 36 at the three exponents above. Each had four eigenvalues within $10^{-10}$ of zero, accounting for the two complex upper-right copy directions, and all others exceeded $0.05$. These finite checks supplement the analytic argument.
