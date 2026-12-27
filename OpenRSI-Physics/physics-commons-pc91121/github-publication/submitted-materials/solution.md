# What one equilibrium sample fixes about local forces

**Yohtaro Soga** (Independent researcher)

## 1. Results

This is a partial answer to [Huang, PC-91121, Issue 9367](https://github.com/OpenRSI-Foundation/physics-commons/issues/9367). Use the revised Gevrey-2 class, fixed target rule, positive fixed density, inverse temperature and friction, and the quotient and initial law of that question. I use only the diffusive target log-Sobolev inequality (LSI), the architecture bounds and exact force interpolation. The per-atom tolerances, energy interpolation and equilibrium accuracy need not be assumed for the results below.

Here a local force at a distinguished atom is evaluated using just that atom and any listed neighbors, with the same maps as for size $N$. Lists can repeat positions. The finite-particle evaluation is well defined even when the maps depend on the full training set. Write $F(S)$ for the surrogate minus target force at the distinguished atom with list $S$, suppressing positions. Only particles within radius $r_*=2L'r_c$ can affect the answer, by differentiating the site sums. We can therefore use ordinary Euclidean offsets for large $N$.

**Theorem 1.** There is a constant $c>0$ such that with probability tending to one the first training configuration alone has the following property, simultaneously for every allowed surrogate interpolating its forces. With
$$
 m=\lfloor c\sqrt{\log N}\rfloor
$$
we have
$$
 \sup_{|S|\le m}|F(S)|\le\exp(-(\log N)^3).                     \tag{1}
$$
If the target has zero explicit pair term one can instead take $m=\lfloor c\log N/\log\log N\rfloor$. The surrogate pair term is unrestricted in both assertions. In fact the difference of the two explicit pair functions is uniformly $O(1/m)$.

**Theorem 2.** Alternative A holds for the following restricted class. With probability tending to one suppose the force discrepancy has interaction order at most $m$ in the neighbors, in the precise sense
$$
 \sum_{S\subseteq T}(-1)^{|T|-|S|}F(S)=0
             \quad (m<|T|\le N-1).                              \tag{2}
$$
Only offsets inside $r_*$ are needed. Thus all fixed orders are allowed, including pair errors. With zero target pair term it suffices that for each fixed $K$ the same condition hold with high probability for $m<|T|\le K\log N/\log\log N$. The kinetic conclusion allows a polynomial number of training samples and velocity initialization as specified in the question.

**Theorem 3.** With zero target pair term, *without* (2), on target-typical configurations every rearrangement confined to a fixed ball has surrogate energy cost $O(\log N/\log\log N)$ in absolute value, uniformly over balls of a prescribed fixed radius. More precisely this applies whenever before and after the change all particles moved are inside that ball. The same estimate holds along a path moving only those particles within the ball. This rules out a superlogarithmic energetic wall supported by such a rearrangement. It does not rule out a collective or entropic bottleneck.

[Ananth and Yue](https://arxiv.org/abs/2610.15078v1), Theorem 4.6, give a sufficient global energy criterion. Here the input is a single random configuration with exact forces. The growing-order condition (2) is additional and need not follow from bounded feature dimensions. The [earlier wall observation](https://github.com/OpenRSI-Foundation/physics-commons/issues/9367#issuecomment-8111516133) concerns the class before the [Gevrey revision](https://github.com/OpenRSI-Foundation/physics-commons/issues/9367#issuecomment-8111682735).

## 2. Stability forced by the target LSI

Work first on the labeled product torus with normalized uniform measure $\mu$. Translation-invariant events have the required quotient probabilities. Let $Z$ be the target partition function in this convention. We prove that for some fixed $C$,
$$
 V_N\ge-CN,\qquad e^{-CN}\le Z\le e^{CN}.                         \tag{3}
$$
The lower bound on $Z$ follows from Jensen and the $O(N)$ expected count of pairs within cutoff.

First $\log Z\le C N^{5/3}$. Place $N$ small disjoint balls of fixed radius on a regular grid of spacing bounded above and below, using a grid with $\lceil N^{1/3}\rceil$ steps on each axis. In each ball choose the square of a translated smooth bump as a probability density. Take the product and average over common translations. Denote the resulting density relative to $\mu$ by $h$. On its support all local counts in balls of any fixed radius are uniformly bounded. Thus $|V_N|\le CN$ and $|\nabla V_N|^2\le CN$ by locality. The Fisher integral $\int|\nabla h|^2/h\,d\mu$ is at most $CN$ by convexity and the product formula. Apply the quotient LSI to the square root of $hZ e^{\beta V_N}$. This is legitimate by Sobolev approximation, or by regularizing the density by a positive constant and passing to the limit. The entropy is at least $\log Z-CN$ by $\int h\log h\ge0$, and the Dirichlet integral is at most $CN$ by the Fisher estimate. This proves the preliminary bound.

Write $\phi(x)=\tilde\phi(|x|^2)$ for the *fixed* target pair term on Euclidean space. For every finite cloud $(x_i)_{i=1}^j$,
$$
 \sum_{i,k=1}^j\phi(x_i-x_k)\ge0.                               \tag{4}
$$
Otherwise put equal populations near these positions on successively larger tori with $N$ divisible by $j$. By continuity, energy is at most $-c_0 N^2$ even with fixed small position tolerances, since all site terms together have absolute value at most $BN$. This region has uniform probability at least $\exp(-C_j N\log N)$, contradicting the preliminary bound. Apply (4) to a large cube of identical periodic copies of any fixed configuration and divide by the number of copies. The boundary fraction vanishes and finite range gives precisely the periodic sum including the diagonal, since the cutoff is below half the side length. Removing that diagonal and adding bounded site energies yields (3).

## 3. Sampling isolated configurations

Here and below all constants can depend on the fixed parameters. Let $b$ be a fixed length much larger than $r_*+1$. Tile the torus by cubes of side between $b$ and $2b$. Color them with a bounded number of colors so different cubes of a color have distance greater than $4r_*+4$. This is possible by greedy coloring. We use a finer argument than looking for high neighbor counts alone.

With probability tending to one at least $\delta N$ cubes are occupied, for some $\delta>0$. Indeed by (3) any event has Gibbs probability at most $e^{CN}$ times its uniform probability. For the event that at most $\delta N$ cubes are occupied, the latter is bounded by $2^{C_1 N}(C_2\delta)^N$, by choosing the cubes first. Hence a color has at least $d N$ occupied cubes for a fixed $d>0$.

For each color deterministically group its cubes in batches of $q=\lceil 4m/d\rceil$ cubes, ignoring one incomplete batch. Suppose the color has at least $dN$ occupied cubes. There are at most $C_3 N/q$ batches, with a fixed constant $C_3$ for the total number of cubes divided by $N$. Increase $q$ by a fixed factor $\max(1,C_3)$ so batches containing fewer than $m+1$ particles account for at most $dN/4$ occupied cubes. The numbers of particles in a batch and in its surrounding $r_*$ collar sum over the batches to at most $N$. Therefore at most $N/(Aq)$ batches have more than $Aq$ such particles. Choose $A>4/d$. Discarding these removes at most $N/A$ occupied cubes. There remain at least $c_2 N/m$ good batches with at least $m+1$ interior particles and at most $Aq$ in total, including collars.

Condition on the exterior of the complete batches of that color and on the label sets in each batch. Goodness and the number of good batches are measurable given this information. Do not condition on the occupied-cube count. The conditional laws factor over batches. A pair or site contribution involves variables from at most one batch, since all its inputs are within distance $2Lr_c$ of each other. On a good batch the oscillation of the conditional energy is $O(m^2)$ and is $O(m)$ for zero target pair term. Indeed affected sites have centers in the batch or its collar. All site terms are bounded.

Fix any list of $j\le m$ offsets in $[-r_*-1,r_*+1]^3$. In one cube of each good batch specify the first label near its center and the next $j$ near the prescribed offsets from that center. Put all remaining batch labels in a second cube. Take position tolerances $h/4$ where $h=(\log N)^{-P}$ with a large fixed $P$. The anchor and list are isolated from all other particles by the choice of $b$ and the coloring. Uniform independent placement within the batch has probability at least $\exp[-C m(\log m+\log(1/h))]$ for this event. The conditional Gibbs cost adds at most $C m^2$ to the negative log, or $Cm$ in the zero-pair case. For sufficiently small $c$ in the definition of $m$ the resulting probability is at least $N^{-1/4}$.

Take grids of mesh at most $h$ for all these lists. Their combined cardinality is at most $\exp(Cm\log\log N)$. Conditional independence makes the probability of missing any one prescribed grid list at most $\exp(-c_2 N^{3/4}/m)$ whenever there are enough good batches. Take the union bound over grids and colors and use the occupied-cube estimate. With high probability all lists are realized to within $2h$ per coordinate by isolated samples. In particular every interpolating discrepancy vanishes on these realized lists, including when the surrogate was chosen after seeing them.

## 4. Uniform extrapolation and explicit pair terms

For fixed $j\le m$ let the $3j$ offsets vary over the indicated product of cubes. Each scalar component $f$ of $F$ obeys for $k\ge1$
$$
 \sup\|D^k f\|\le [C(m+1)(k+1)]^{C(k+1)} .                     \tag{5}
$$
For clarity, propagate derivative bounds through the finite number of layers. In a composition, each partition of $l$ differentiations into $p$ blocks contributes an outer derivative at most $BR^p(p!)^2$ times inner derivatives of orders summing to $l$. There are at most $l^l$ partitions. Starting with affine offsets and quadratic squared distances, a bound $[C(m+1)l]^{Cl}$ for positive-order derivatives is thus preserved with an increased constant at each step. Products use the same estimate, and sums cost at most $(m+1)^2$ per step. The unbounded messages enter maps with uniform derivative bounds on that entire argument. Smooth zero extension at cutoff is legitimate to all orders. Differentiate the energy once more to form the force, including the anchor position among the input variables. This proves (5) with constants independent of the chosen rule.

Set $k=\lceil(\log N)^4\rceil$ and consider small cubes of radius $d=(\log N)^{-P_0}$ in the sup norm about arbitrary offsets in $[-r_*,r_*]^{3j}$. The order $k-1$ Taylor polynomial there has error at most
$$
 [C(m+1)(k+1)]^{C(k+1)}(\sqrt{3m}\,d)^k\le e^{-2k}
$$
for $P_0$ sufficiently large. Take $P>P_0+14$. The realized samples inside each such cube form a $6h$ net, by moving a desired point inward by $3h$ first. Markov's univariate polynomial inequality on each coordinate line bounds each partial derivative of the polynomial by $k^2/d$ times its supremum on the cube. Hence the supremum is at most $e^{-2k}$ plus $18m h k^2/d$ times itself. This proves (1) with room to spare. The zero-neighbor case follows by invariance. Atoms outside the cutoff of influence can be dropped.

For any cloud of at most $m$ atoms in a fixed bounded region the energy discrepancy, after subtracting the same number of isolated-atom discrepancies, is $O(m e^{-(\log N)^3})$. Move the atoms to separated positions one at a time, with total path length $O(m^2)$, using (1) throughout. More precisely this argument gives $O(m^2 e^{-(\log N)^3})$, which also implies the preceding bound by the stronger $O(e^{-2k})$ estimate. Use the same rules on these clouds as above. At coincident positions this gives $|\hat\phi(0)-\phi(0)|\le C/m$ because site terms grow at most linearly. At two positions separated by any distance below $r_c$, put $\lfloor m/2\rfloor$ atoms at each and use the diagonal estimate to control the within-group terms. The cross-pair multiplicity proves the claimed uniform $O(1/m)$ estimate.

## 5. Occupancy and path control

Suppose the target has no explicit pair term. In a tiling by cubes of fixed side comparable to $b$, let $J$ be the largest occupancy. There is a constant $C$ such that
$$
 \Pr(J=k)\le CN(C/k)^k .                                      \tag{6}
$$
Choose the maximizing cube and its $k$ labels. Hold all other positions fixed. On this event the particles outside the chosen list within a fixed interaction distance of that cube number $O(k)$, by the maximum property. Removing the list changes at most $O(k)$ bounded site terms. In the denominator of the conditional density reinsert the $k$ particles anywhere on the torus. Under uniform reinsertion the expected number of affected old centers is at most $C k$ by a union bound, for every fixed exterior. At least half the uniform choices affect at most $2C k$ by Markov's inequality. Thus the conditional probability of this event is bounded by $2e^{C'k}(C''/N)^k$ even allowing arbitrary interactions among the reinserted atoms. The factors $O(N)$ and $\binom Nk$ give (6). This proof uses the full product torus to represent the quotient draw.

On $J\le K\log N/\log\log N$ all fixed-radius balls contain $O_K(m)$ particles. Rearrangements inside a prescribed ball affect at most $O_K(m)$ site terms and $O_K(m^2)$ pairs, with pair magnitudes $O(1/m)$ by Theorem 1. This proves Theorem 3 using (6).

For a target trajectory of any fixed polynomial duration started in equilibrium, every fixed-radius ball contains $O_K(\log N/\log\log N)$ particles throughout, with probability tending to one for a suitably large constant depending on that polynomial. Indeed use a time mesh of size at most $N^{-b_1}$ and stationarity at the mesh points. If duration is $N^a$, expected total integrated squared velocity is $O(N^{a+1})$. For $b_1>a+2$, Cauchy-Schwarz bounds each particle displacement on a step by one with probability tending to one, simultaneously over the mesh. Enlarge each ball by one, use (6) and choose $K$ large enough for the polynomial union bound. Lift by a common uniform translation at time zero and use the zero-momentum velocities. The lifted law stays stationary by translation invariance and quotient stationarity.

## 6. Polynomial time for the target

We include a rate argument since the position start is singular and the dimension grows. Let $\nu$ be the target phase-space equilibrium measure on the quotient with Maxwell velocities. Write $T=v\cdot\nabla_x-\nabla V_N\cdot\nabla_v$ and $S=\gamma(\beta^{-1}\Delta_v-v\cdot\nabla_v)$. Relative densities solve $\partial_t f=(S-T)f$. All derivatives are intrinsic flat derivatives. We use the modified norm of Dolbeault, Mouhot and Schmeiser. Let $\Pi$ average velocities, $B=T\Pi$, $D=B^* B$ on positions and $A=(1+D)^{-1}B^*$. Here
$$
 D=-\beta^{-1}\Delta_x+\nabla V_N\cdot\nabla_x .
$$
For mean-zero $f=u+g$, $u=\Pi f$, use
$$
 \tfrac12\|f\|_2^2+\delta\langle Af,f\rangle .
$$
We have $\|A\|\le1/2$, $\|BA\|\le1$ by spectral calculus and $AS=-\gamma A$. The microscopic dissipation is at least $\gamma\|g\|^2$ by Gaussian Poincaré. Since the target LSI gives position gap at least $\lambda_N=c_{\rm LSI}/(\beta\ell_N^2)$ for $D$, the term from $-ATu$ contributes dissipation at least $\delta\lambda_N\|u\|^2/(1+\lambda_N)$.

The remaining operator $ATg$ projected against a position test $w$ is controlled by the norm of $(1-\Pi)T^2 z$ where $z=(1+D)^{-1} w$. This is the centered Gaussian quadratic form in the Hessian of $z$. Its squared norm is $2\beta^{-2}\|\nabla^2 z\|_{\rm HS,2}^2$. Two integrations by parts give
$$
 \|Dz\|^2=\beta^{-2}\|\nabla^2 z\|_{\rm HS,2}^2+
 \beta^{-1}\int \nabla^2 V_N[\nabla z,\nabla z]\,d\nu .
$$
Hence $\|ATg\|\le C(1+\|\nabla^2 V_N\|_\infty)^{1/2}\|g\|$ by the resolvent estimates. The remaining pairing with $(S-T)f$ in the second slot is bounded by $\|g\|^2$ before multiplication by $\delta$, because $Af$ is macroscopic. Thus the errors are bounded by $\delta(\|g\|^2+P_N\|g\|\|u\|)$ with $P_N$ polynomially bounded by the Hessian assumption. Young's inequality allows $\delta$ inverse polynomial and gives an inverse-polynomial exponential rate, with norm equivalence uniform for $\delta\le1/2$. These calculations extend from smooth tests by approximation. For fixed $N$ the smooth bounded force on a torus gives a stochastic flow with bounded first and second derivatives on finite time intervals by the variational equations. The adjoint dynamics is obtained by velocity reversal. Thus for smooth bounded initial data with bounded derivatives, all integrations by parts follow by Gaussian cutoff, then by $L^2$ contraction and density for general data.

After one time unit from any position and a Maxwell velocity, the relative density has $L^2(\nu)$ norm at most $\exp(\operatorname{poly}(N))$. Indeed remove the target force first. Conditional on final velocity, the free position is a shift of a fixed positive-variance isotropic Gaussian modulo the quotient lattice, by the integrated stationary Ornstein-Uhlenbeck formula. This Gaussian is the projection of a product Gaussian on the ambient torus. Its density relative to uniform is at most $(C(1+\ell_N))^{3N}$ by wrapping each coordinate. The position Gibbs density is bounded below by $\exp(-C N^2)$ by the uniform architecture bounds. Restoring the force by Girsanov costs at most $\exp(C\|\nabla V_N\|_\infty^2)$ in the second moment of the likelihood, by the exponential martingale identity. This is exponential in a polynomial by the architecture bounds. Conditional expectation onto the endpoint and the free density bound prove the assertion. Thus there is a fixed $a$ for which at time $N^a$ the target is within $o(1)$ of equilibrium in total variation, uniformly in the initial position.

## 7. Transferring the dynamics

On the event (2), inclusion and exclusion expresses every covered list force as the sum over subsets of size at most $m$ of the alternating differences in (2). By (1) it has norm at most $(m+1)(2N)^m e^{-(\log N)^3}$, smaller than every inverse polynomial. Under the general order hypothesis this holds everywhere. Under the zero-pair local version it holds up to the first time a ball of radius $r_*$ contains more than the permitted number of neighbors. Choose $K$ in that hypothesis for the time $N^a$ of Section 6, using Section 5.

Condition on the training sample and start both laws with the same empirical position mixture and Maxwell velocity. For the stopped comparison use the surrogate drift up to this exit time and the target drift thereafter. The relative entropy of target paths against these modified paths is bounded by $\beta/(4\gamma)$ times the duration times the uniform squared force difference before exit, including the factor $N$ for all atoms. It tends to zero. Thus path total variation tends to zero by Pinsker. The conditional target exit probability tends to zero in probability over training draws, since its average is precisely the stationary exit probability estimated in Section 5. The modified exit probability obeys the same conclusion, and the actual surrogate coincides with the modified process up to exit by pathwise uniqueness. In the global case no stopping is needed. Combining with Section 6 proves the asserted relaxation by polynomial time.

An unrestricted update map applied to a sum can have nonzero alternating differences of every order. Theorems 1 and 3 do not propagate (1) across this remaining range, so the original unrestricted dichotomy remains open.
