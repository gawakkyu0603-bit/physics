# A pointwise bath-temperature reduction for energy correlations in the harmonic momentum-exchange chain

**Yohtaro Soga · Independent researcher**  
Partial result for [OpenRSI-Physics, Physics Commons PC-631](https://openrsi.foundation/openrsi-physics/#commons/p/PC-631). 2 December 2026.

The proposed correlation law has three ingredients: the squared temperature difference, a universal amplitude, and the Green kernel of a fractional heat operator. Numerical simulations supported a collapse after division by the squared temperature difference. We prove that, for every pair of distinct macroscopic bulk points and fixed positive mechanical parameters, the difference between the scaled correlations at any two fixed unequal bath-temperature pairs is $O(N^{-1/2})$. It is enough to establish the conjectured limit at one reference temperature pair per mechanical parameter choice. The proof also gives an exact, experimentally interpretable transfer formula at every finite $N$. Existence of the reference-pair limit, identification of its spatial kernel and universality of its amplitude remain open. [Kundu et al., §4.4 and Appendix F](https://arxiv.org/pdf/1808.10870)

## An exact finite-chain identity

Use $k_{\rm B}=1$, $q_0=q_{N+1}=0$, $r_i=\sqrt K(q_{i+1}-q_i)$ for $0\le i\le N$, and $e_i=(p_i^2+r_i^2)/2$, $1\le i\le N$. The springs have stiffness $K>0$, adjacent momenta exchange at rate $\gamma>0$, and each end has Langevin friction $\lambda>0$. For bath temperatures $T_L,T_R>0$, put $\Delta=T_L-T_R\ne0$, $t=(T_L+T_R)/2$, $\theta=t/\Delta$, and $d=N+1$. Use $C_{ij}=\operatorname{Cov}(e_i,e_j)$ and $S_{ij}=\langle r_i r_j\rangle$. A star indicates any second temperature pair with nonzero contrast and the **same** $N,K,\lambda,\gamma$. For every $i\ne j$,

$$
\boxed{\quad \frac{C_{ij}}{\Delta^2}=
\frac{C^*_{ij}}{(\Delta^*)^2}
-\frac{\theta-\theta^*}{d}\frac{S^*_{ij}}{\Delta^*}
+\frac{(\theta-\theta^*)^2}{2d^2}.\quad} \tag{1}
$$

Thus the ordinary fourth- and second-order statistics at one reference temperature pair determine the specified energy covariance at any other pair, even when the contrast changes sign. For different sites the covariance of the kinetic energies $p_i^2/2,p_j^2/2$, divided by $\Delta^2$, is exactly temperature-independent already at finite $N$. The total local energies have the two explicit fixed-boundary corrections in (1).

## Proof

In the energy coordinates $Y=(p_1,\ldots,p_N,r_0,\ldots,r_N)$, the state lies in the Euclidean subspace $\sum_{b=0}^N r_b=0$. Write $\Pi=\operatorname{diag}(I_N,I_d-\mathbf1\mathbf1^\top/d)$ for its orthogonal projection. The equal-temperature Gibbs law at unit temperature is centered Gaussian with covariance $\Pi$. A prescribed momentum swap is orthogonal and preserves $\Pi$. The linear Langevin evolution between any prescribed swaps also preserves this Gaussian law when both baths have temperature one.

Fix the Poisson exchange history on the whole time line and let $\Phi(0,s)$ be its noiseless propagator from $s<0$ to 0 on the energy subspace. Damping cannot increase the energy, and a swap leaves it constant. On an interval of length one without a swap the propagator is a strict contraction for each fixed $N,K,\lambda$. Indeed, a nonzero vector could attain norm equality only if both end velocities vanished identically. From $p_1=0$, $q_1$ is constant and the equation at site 1 forces $q_2=2q_1$. Induction forces all positions constant and linear in their site coordinate. The second fixed boundary forces them all to be zero. Compactness of the unit sphere gives a contraction factor strictly below one. Independent disjoint unit time intervals have fixed probability $e^{-(N-1)\gamma}$ to contain no swap. Infinitely many such intervals occur towards the past almost surely. Therefore $\|\Phi(0,s)\|\to0$ as $s\to-\infty$. No contraction estimate uniform in $N$ is used.

With $u_L,u_R$ the two end momentum unit vectors, each bath contributes a positive semidefinite random covariance

$$
Q_\alpha=\int_{-\infty}^0 2\lambda\,\Phi(0,s)u_\alpha u_\alpha^\top\Phi(0,s)^\top\,ds,\qquad \alpha=L,R .
$$

For a finite lower integration limit their sum is $\Pi-\Phi(0,s)\Pi\Phi(0,s)^\top$ by equal-temperature Gibbs invariance for each prescribed swap history. Monotonicity and contraction give $Q_L+Q_R=\Pi$. Consequently the stationary law conditional on the exchange history is centered Gaussian with covariance

$$
\Sigma=T_LQ_L+T_RQ_R=t\Pi+\Delta B,\qquad B=(Q_L-Q_R)/2,\qquad \|B\|_{\rm op}\le\tfrac12 . \tag{2}
$$

The law of $B$ is independent of the bath temperatures. The invariant law follows from stationary driving on the whole past and contraction of initial conditions. Gaussian mixtures for related stochastic harmonic-chain noise have precedent; Appendix A of Bernardin et al. gives a conditional covariance construction for velocity flips. [Bernardin et al., 2012](https://arxiv.org/pdf/1110.5432)

For $Z_i=(p_i,r_i)$, let $\Sigma_{ij}$ denote the $2\times2$ cross-block. Conditional Wick contraction and total covariance give

$$
C_{ij}=\tfrac12\mathbb E\|\Sigma_{ij}\|_{\rm F}^2+
\tfrac14\operatorname{Cov}(\operatorname{tr}\Sigma_{ii},\operatorname{tr}\Sigma_{jj}).
$$

When $i\ne j$, $\Pi_{ij}$ has only its $r_i,r_j$ entry nonzero, equal to $-1/d$. Substitution of (2) yields

$$
\frac{C_{ij}}{\Delta^2}
= H_{ij}-\frac{\theta}{d}\bar B^r_{ij}
+\frac{\theta^2}{2d^2},\qquad
H_{ij}=\tfrac12\mathbb E\|B_{ij}\|_{\rm F}^2+
\tfrac14\operatorname{Cov}(\operatorname{tr}B_{ii},\operatorname{tr}B_{jj}), \tag{3}
$$

where $\bar B^r_{ij}=\mathbb E B_{r_i,r_j}$. All $H_{ij},\bar B^r_{ij}$ are bath-temperature-independent. Since $S^*_{ij}/\Delta^*=-\theta^*/d+\bar B^r_{ij}$, subtracting (3) at the reference pair proves (1). Applying the same argument to kinetic energies eliminates the last two terms, since the equilibrium momentum cross-covariance vanishes.

## Quantitative consequence at the scale in PC-631

Define the step kernel $\mathcal C_N^\theta$ on the unit square by $N C_{ij}/\Delta^2$ on cells of side $1/N$ for distinct indices, with the diagonal cells set to zero. One may use all $N$ consecutive cells. To use literally $i=\lfloor Nx\rfloor$ as in the problem, omit the first cell on each axis where this index is zero, and use $1,\ldots,N-1$ elsewhere. Compression to this principal submatrix preserves the estimates below. The diagonal cells have deliberately been removed because the problem concerns distinct macroscopic positions.

With $a=\theta-\theta^*$ and $b=\theta^2-(\theta^*)^2$, the two differences satisfy

$$
\|\mathcal C_N^\theta-\mathcal C_N^{\theta^*}\|_{L^2\to L^2}
\leq\frac{|a|}{d}+\frac{(N-1)|b|}{2d^2},\qquad
\|\mathcal C_N^\theta-\mathcal C_N^{\theta^*}\|_{L^2([0,1]^2)}
\leq\frac{|a|\sqrt N}{2d}+\frac{|b|\sqrt{N(N-1)}}{2d^2}. \tag{4}
$$

To see this, the integral operator in the normalized basis of cell indicators is represented by the difference matrix of $C_{ij}/\Delta^2$, with diagonal deleted. For a symmetric contraction of norm at most $1/2$, deleting its diagonal leaves operator norm at most 1 and Hilbert–Schmidt norm at most $\sqrt N/2$. These facts apply to the principal stretch submatrix of $\mathbb EB$. The other matrix in (3) is the all-ones off-diagonal matrix with norms $N-1,\sqrt{N(N-1)}$. This gives both estimates, uniformly in all positive $K,\lambda,\gamma$. In particular the discrepancy vanishes even if the mechanical parameters vary with $N$, provided the same parameters are used for the two temperatures in each comparison.

Every operator-norm or square-integrable kernel limit (and, in particular, every weak tested kernel limit) established at one temperature pair consequently extends to every fixed pair; for distributional convergence the vanishing $L^2$ discrepancy is enough. These estimates prove temperature-independence of the leading coefficient in the averaged formulation. These two norm bounds alone give no uniform local control for an arbitrary individual pair $i,j$, and do not prove that any scaling limit exists.

There is an exact pointwise subfamily. Equal frictions and homogeneous exchange rates give left-right reflection invariance after exchanging bath labels. Spatial reflection sends $r_i$ to $-r_{N-i}$ and $B$ to an oppositely signed reflected tensor in distribution. Thus $\bar B^r_{ij}=-\bar B^r_{N-i,N-j}$. If $i\ne j$ and $i+j=N$, symmetry of the matrix makes $\bar B^r_{ij}=0$. Equation (3) then leaves just the explicit equilibrium correction $\theta^2/(2d^2)$ at those mirror bonds. This uses the exact lattice pairing and makes no continuity assumption to replace an adjacent lattice index.

## Temperature transfer at each pair of bulk points

For $i=\lfloor Nx\rfloor$, $j=\lfloor Ny\rfloor$ and distinct fixed $x,y\in(0,1)$ define $\ell=\min(i-1,j-1,N-i,N-j,|i-j|)$. Condition (2) and the [local propagation proof](separated-sites.md) imply

$$
2|\bar B^r_{ij}| \le C(K,\gamma)(1+\ell)^{-1/2}.
$$

The factor of two converts the signed response in (2) to the difference of the two unit-temperature bath covariance operators. Subtracting (3) at two temperature pairs gives

$$
\left|\frac{N C_{ij}}{\Delta^2}-\frac{N C^*_{ij}}{(\Delta^*)^2}\right|
\le\frac{C(K,\gamma)N|\theta-\theta^*|}{2(N+1)\sqrt{1+\ell}}
 +\frac{N|\theta^2-(\theta^*)^2|}{2(N+1)^2}.
$$

Since $\ell$ grows proportionally to $N$ at the specified points, the difference is $O(N^{-1/2})$. All constants in the response bound are independent of the common end friction. The pointwise rate holds at fixed positive $K,\gamma$ and fixed temperature pairs; it does not assert uniformity as a temperature contrast approaches zero. Lepri et al. proposed the square-root scale in a continuum expansion for second moments. Our estimate controls the finite-chain error in comparing energy correlations for any two bath pairs. The local proof uses the exact stationary second-moment equation on separated supports, Fourier decay of the bulk evolution and a finite-range cutoff. [Lepri et al., §4.2, Eqs. (31), (34)](https://arxiv.org/pdf/0809.0453)

## Verification and relation to the source problem

The separate script `moment_check.py` applies the microscopic Markov generator directly to all monomials of degrees two and four and solves the stationary linear systems. Its calculation does not assume a Gaussian mixture. It compares (3) and the kinetic-energy law at six bath pairs for each of four chain lengths and mechanical parameter choices. For $N=2$ all comparisons hold as exact rational identities. For $N=3,4,5$ the greatest floating-point residual is $2.67\times10^{-13}$. Equilibrium is included in the checks in the unsimplified polynomial identity. These tests supplement the analytical proof.

For an explicit finite-size example take $N=2,K=1,\lambda=2,\gamma=3$. At reference temperatures $(3,1)$, the generator gives $C^*_{12}=173/5292$ and $S^*_{12}=-7/18$. Reversing the baths to $(1,3)$ changes $\theta$ from $1$ to $-1$. Equation (1) predicts $C_{12}=79/196$, in exact agreement with the direct calculation. The right-hand bond in each definition of $e_i$ matters in this small asymmetric example. The covariance of the two kinetic energies at either bath ordering is $-24107/444528$.

Kundu, Bernardin, Saito, Kundu and Dhar studied this fixed-end model and proposed the Green-function comparison in §4.4, Eq. (57). Appendix F and the discussion after Eq. (57) examine variation with mean temperature and contrast numerically. Their fourth-order scaling question concerns the microscopic stationary chain. Komorowski and Olla's 2026 paper proves a limit for the averaged microscopic energy field under superdiffusive time scaling. Its principal convergence concerns the mean profile. The conditional-Gaussian mechanism in (2) is related to earlier harmonic-chain work, and the quantitative consequences (1) and (4) are the candidate contribution. [Kundu et al., Eq. (57) and Appendix F](https://arxiv.org/pdf/1808.10870) · [Komorowski and Olla, 2026](https://arxiv.org/abs/2607.13229) · [Bernardin et al., Appendix A](https://arxiv.org/pdf/1110.5432)

The [literature audit](literature.md) gives the scope of the priority search. A related [finite-chain consequence](cumulants.md) gives explicit non-Gaussian corrections.
