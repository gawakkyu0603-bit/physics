# Pointwise control of two-point correlations at separated bulk sites

This argument strengthens the temperature reduction in the [main paper](proof.md) from norm estimates to **every distinct pair of macroscopic bulk sites in PC-631**. It also supplies an explicit power-law upper bound. The proof uses no asymptotic expansion or hydrodynamic-limit theorem.

## Statement and implication for the problem

Use the energy coordinates $p_i,s_i=\sqrt K(q_{i+1}-q_i)$ and notation $M=N+1,\ a=(T_L+T_R)/2,\ d=(T_L-T_R)/2$ here. In the notation of the [main paper](proof.md), $M=N+1$, $a=t$, $d=\Delta/2$, $s=r$, $G_h=Q_h$, and $D_N=2\,\mathbb E B$. The contrast-only energy coefficient in (2) below is $B_{ij}=4H_{ij}$ of the main paper. Write $D_N=E_\omega(G_L-G_R)$; its norm is at most one. Let
$$
 \ell=\min\{i-1,j-1,N-i,N-j,|i-j|\}.
$$
For interior $i,j$ and either choice of coordinate $\alpha,\beta\in\{p,s\}$ there exists a constant $C(K,\gamma)$ such that
$$
 \left|(D_N)_{i\alpha,j\beta}\right|\le C(K,\gamma)(1+\ell)^{-1/2}.
 \tag{1}
$$
The bound is uniform in $N,\lambda$ and both temperatures. In particular, for distinct $x,y\in(0,1)$, $\ell$ grows proportionally to $N$ for $i=\lfloor Nx\rfloor,\ j=\lfloor Ny\rfloor$. The exact formula for the energy covariance $C^e_{ij}$ from the accompanying note therefore gives
$$
 \left|N C^e_{ij}(a,d)-N d^2 B_{ij}\right|
 \le {a^2 N\over 2M^2}
     + C(K,\gamma)|ad|\,{N\over M\sqrt{1+\ell}} .
 \tag{2}
$$
For any two unequal bath-temperature pairs and the same mechanical coefficients, the difference between the two $N C^e_{ij}/(T_L-T_R)^2$ is $O(N^{-1/2})$ at each such pair. If the scaled covariance has a pointwise limit for one unequal reference temperature pair, then it has that same limit for every other fixed unequal pair, for those $K,\lambda,\gamma,x,y$. This establishes the entire bath-temperature dependence conditionally on existence at one choice of baths. Existence and identification of the spatial kernel at even one reference choice, its mechanical parameter independence, and the proposed constant remain open.

## Exact separate-support identity

On $\mathcal H=\ell^2(\mathbb Z;\mathbb R^2)$, use the averaged infinite-volume one-particle generator
$$
 (Av)_{m,p}=\sqrt K(v_{m,s}-v_{m-1,s})+\gamma(v_{m+1,p}-2v_{m,p}+v_{m-1,p}),\qquad
 (Av)_{m,s}=\sqrt K(v_{m+1,p}-v_{m,p}).
 \tag{3}
$$
This bounded operator has interaction range one. Suppose $f,g$ are finite test vectors embedded into the finite chain, with supports far enough from the ends that $A^*f,A^*g$ agree with the true finite-chain adjoint mean drift there. Suppose also that no bond meets both supports. The stationary second-moment equation of the finite chain implies
$$
 \langle A^* f,D_N g\rangle+\langle f,D_N A^*g\rangle=0 .
 \tag{4}
$$
Indeed for two linear observables the product rule for the Hamiltonian drift is exact. For a swap the product rule adds the product of the increments; a given swap changes at most one of these two observables, so the extra term vanishes. The quadratic variation of the bath noises also vanishes on the separated interior supports. The remaining generator terms are the two independent averaged one-particle drifts. This identity holds for each positive-temperature covariance, hence for $D_N$ by taking a difference between bath settings and dividing by the contrast. Test vectors need not satisfy the stretch constraint: they are linear functionals on the physical strain subspace and the finite covariance annihilates its orthogonal complement.

## Short compactness proof of qualitative decay

For any subsequence of pairs satisfying $\ell\to\infty$, recenter finite-support test vectors at the two sites. Each pair of shifted vectors defines a bilinear matrix element of $D_N$, bounded by the product of its two norms. A further diagonal subsequence for the countable canonical basis gives a bounded bilinear form on $\mathcal H$, hence an operator $X$ of norm at most one. The supports of every fixed finite pair separate for large $N$. Equation (4) passes to the limit and yields $AX+XA^*=0$ by boundedness and density. Therefore $X=e^{tA}Xe^{tA^*}$ for all $t\ge0$.

At Fourier frequency $k$, the generator matrix in the $p,s$ order is
$$
 A(k)=\begin{pmatrix}
 -4\gamma\sin^2(k/2)&\sqrt K(1-e^{-ik})\\
 \sqrt K(e^{ik}-1)&0
 \end{pmatrix}.
$$
The Hermitian part is nonpositive. For $k\ne0$, the two eigenvalues have strictly negative real parts, since their characteristic polynomial is $\zeta^2+4\gamma\sin^2(k/2)\zeta+4K\sin^2(k/2)$. Hence $e^{t A(k)^*}$ converges to zero for almost every $k$ and has norm at most one. Plancherel and dominated convergence imply $e^{tA^*}$ is strongly stable on $\mathcal H$. Thus $X=0$ by taking matrix elements of its evolution identity. All subsequential limits vanish. In particular the original matrix element tends to zero. This compactness proof alone gives the pointwise temperature-pair equivalence, without an explicit rate.

## Quantitative proof

For $\alpha=p,s$, let $h(t)=e^{tA^*}\delta_{0,\alpha}$. Then
$$
 \|h(t)\|_2\le C(K,\gamma)(1+t)^{-1/4}.
 \tag{5}
$$
To see this, write $u=|\sin(k/2)|$. When $u>0$ is small the traceless matrix $H=A(k)^*+2\gamma u^2 I$ satisfies $H^2=-4u^2(K-\gamma^2 u^2)I$, with $\|H\|\le C u$. Thus the explicit cosine-sine exponential bounds $\|\exp(t A(k)^*)\|\le C e^{-2\gamma u^2t}$ uniformly for small $u$. At frequencies away from zero, every matrix $\exp(A(k)^*)$ has norm strictly below one. Equality would require its dissipating $p$-component to vanish throughout $[0,1]$, and then the nonzero off-diagonal entry forces its $s$-component to vanish. By continuity and compactness the bound is uniform there. These estimates imply $\|\exp(tA(k)^*)\|\le C\exp(-c u^2t)$ throughout the frequency circle. Integration of the square gives $C(1+t)^{-1/2}$, proving (5).

It remains to localize this infinite-chain test. Let $P_R$ project onto the sites $|m|\le R$ in both coordinates. For $R\ge1$, $h_R(t)=P_R h(t)$ and its residual satisfy
$$
 h_R'(t)-A^*h_R(t)=[P_R,A^*]h(t),\quad
 \|[P_R,A^*]h(t)\|\le2\|A\|\,\|(I-P_{R-1})h(t)\|.
$$
Since $A^*$ has range one, the last tail is bounded by $\sum_{n\ge R}(\|A\|t)^n/n!$. For $0\le t\le bR$, choose $b>0$ such that $e\|A\|b<1/2$. Then this sum is at most $2^{1-R}$, from $n!\ge(n/e)^n$. Also $\|h_R\|\le\|h\|\le1$.

Take $R=\lfloor\ell/4\rfloor$. For $\ell\ge8$ the radius-$R$ boxes about $i,j$ and their one-step margins are interior, and no bond can change observables in both boxes. Embed $h_R(t)$ with coordinate $\alpha$ at the first box center and its counterpart $k_R(t)$ with coordinate $\beta$ at the second. The change in $\langle h_R(t),D_N k_R(t)\rangle$ for $0\le t\le bR$ is at most $C R2^{-R}$: in its derivative the $A^*$ terms vanish by (4), while the two remaining tails are bounded as above using $\|D_N\|\le1$. At time $bR$, the absolute value of the inner product is at most $C(1+bR)^{-1/2}$ by (5). At time zero the inner product is exactly the desired matrix entry, which proves (1) after increasing the constant to handle small $\ell$.
