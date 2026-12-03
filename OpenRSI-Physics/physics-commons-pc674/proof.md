# Which velocities can a stationary gas of freely moving hard disks admit?

**Yohtaro Soga · Independent researcher · 3 December 2026**

## The problem and the result

In founding problem PC-674 the disk diameter is one. At time zero a locally finite collection in the plane consists of centers and velocities $(x_i,v_i)$. Center $i$ travels along $x_i+t v_i$. Every pair stays at distance at least one for all positive and negative times. The law is invariant under translations, simultaneous proper rotations, and free motion, and ergodic under the group of spatial translations. It is nonempty almost surely, the velocities are distinct, and $0<m\le |v_i|\le M<\infty$.

The following are necessary conditions under exactly these hypotheses. They leave existence open. Write $\lambda$ for the intensity and $\mu$ for the one-particle velocity distribution. Spatial stationarity implies that the intensity measure is $\lambda\,dx\,\mu(dv)$. The packing bound makes $\lambda$ finite, and countable covering and nonemptiness make it positive. Rotation invariance makes the angle uniform conditionally on speed. Thus $\mu$ has no point atoms, even if every particle has exactly the same speed.

1. For each deterministic nonzero velocity a ballistic observer revisits an arbitrarily small disk around the centers for a positive time density. It encounters infinitely many distinct particles. This remains true when all particles initially inside any prescribed bounded region are removed.
2. From the configuration initially outside an arbitrarily large bounded region, one can construct a closed set of velocities which contains every actual velocity originating in any specified compact observation window inside that region. Almost surely that set has zero measure for the one-particle velocity law. In an occupied window small enough to distinguish a single particle, the local velocity and the distant exterior have a joint law singular with respect to the product of their conditional-on-occupancy marginals.
3. Even two small, bounded observation windows obey a quantitative obstruction. Their marked strong-mixing coefficient at center separation $R$ is at least a positive explicit constant times $1/R$. This last result uses neither time stationarity nor spatial ergodicity.

## 1. Deterministic ballistic observers

On the configuration space let $T_{a,t}$ move each center to $x_i+t v_i-a$ and leave its velocity unchanged. The commuting transformations define a measure-preserving measurable action of $\mathbb R^3$. One can use the usual vague topology of locally finite marked counting measures. Compact velocity support makes the transformations jointly continuous on this space. Its probability $L^2$ is separable and the induced unitary representation is strongly continuous.

**Directional lemma.** For each deterministic $u\ne0$, $T_{tu,t}$ has absolutely continuous spectral measures on mean-zero $L^2$, hence is mixing in time. In particular its positive-time ergodic averages equal their means.

Let $E$ denote the joint spectral resolution with spatial frequency $k\in\mathbb R^2$ and temporal frequency $\omega\in\mathbb R$. We can use the convention that $T_{a,t}$ has multiplier $e^{i(k\cdot a+\omega t)}$. On the mean-zero subspace $E(\{k=0\})=0$ by spatial translation ergodicity. Take a finite maximal spectral measure $\sigma_0$, for instance a summable positive weighted mixture of the spectral measures of a dense sequence of unit vectors. Rotation of $k$ preserves its measure class, because spatial rotations conjugate the action and rotate its spectral projections. Averaging $\sigma_0$ over these rotations gives an equivalent, rotation-invariant finite measure $\sigma$. In particular, any $\sigma_0$-positive Borel set has positive measure under every rotated measure and under their average. At a fixed $(|k|,\omega)$ with $k\ne0$, uniform angular averaging sends $\omega+k\cdot u$ to the translated arcsine distribution on $[\omega-|k||u|,\omega+|k||u|]$. It therefore gives zero mass to every Lebesgue-null subset of the frequency line. Integration proves absolute continuity of the pushforward of $\sigma$, and hence of each scalar spectral measure of the restricted action. The Riemann–Lebesgue lemma gives mixing. The conclusion for ergodicity alone also follows directly by averaging the indicator of the zero-frequency plane. This is an application of directional spectral theory.

For $0<b<1/2$, at most one center is in the open disk $B_b$. Its occupancy has mean $p_b=\lambda\pi b^2>0$. For deterministic $x,u$ with $u\ne0$, applying the continuous-time ergodic theorem to this indicator gives

$$
\lim_{T\to\infty}\frac1T\int_0^T
\mathbf 1\{\exists i:\ |x_i+t v_i-(x+t u)|<b\}\,dt=p_b
\quad\text{almost surely}.
$$

For fixed $u$, almost surely no particle has velocity $u$, by the one-particle intensity on countably many bounded position windows. A single particle contributes for at most $2b/|v_i-u|$ units of time. Hence deleting finitely many initial particles leaves the limit for fixed $x$ intact. In particular infinitely many distinct particles are encountered at arbitrarily late times. For a version valid for **all** initial offsets $x$ simultaneously, intersect the full-probability events for rational offsets and rational radii. Disks centered at a nearby rational offset, with radii arbitrarily close to $b$ from below and above, sandwich the target disk. Continuity of $p_b$ yields the same limit for every $x$ and $0<b<1/2$. This common event concerns a single deterministic velocity $u$.

## 2. Conditional singularity at arbitrary distance

Fix a compact $K$ and a bounded Borel window $D\supset K$. Observe only the initial particles with positions outside $D$, denoted by $Y$. Define the following admissible velocity set on the compact annulus $V=\{m\le |u|\le M\}$:

$$
S_K(Y)=\{u\in V:\ \exists x\in K,\quad
 |x+t u-y-t w|\ge1\quad
 \text{for all }(y,w)\in Y,\ t\in\mathbb Q_{\ge0}\}.
$$

Continuity extends the inequalities to all positive real times. For any fixed exterior, the feasible pairs $(x,u)\in K\times V$ form a closed compact set, so its projection on $V$ is closed. Measurability can be seen by measurably enumerating the exterior points and rational times. For finitely many inequalities the projection test is closed in $(x,u)$, and can be tested at a countable dense subset of $K$ with arbitrarily small slack. Compactness makes feasibility of every finite initial list equivalent to feasibility of the whole list for a fixed $u$. Thus the membership graph in $(Y,u)$ is measurable. This also gives a random closed set in the usual hit-or-miss sense, by applying the same compact test on compact subdomains of $V$.

All actual velocities of centers in $K$ belong to $S_K(Y)$ by hard-core exclusion; particles elsewhere within $D$ impose no conditions in this definition. By Section 1, for every fixed $u\in V$, with probability one **every** $x\in K$ encounters an exterior center within distance $1/4$ at positive times. The set removed from the initial configuration is finite by local finiteness. Hence $\Pr\{u\in S_K(Y)\}=0$ for each fixed $u$. For every *prescribed* deterministic probability $\nu$ on $V$, Tonelli gives $\nu(S_K(Y))=0$ almost surely. In particular this holds for $\nu=\mu$ even for a speed distribution concentrated on one circle. The exceptional event may depend on $\nu$.

For the information statement, let $K$ be a closed disk of radius $a<1/2$ with positive radius, $H$ its occupancy event, and $U$ the particle's mark on $H$. Its marginal under $\Pr(\cdot\mid H)$ is $\mu$, by the one-particle intensity. Under this same conditional probability the joint law of $(Y,U)$ assigns mass one to $u\in S_K(Y)$, and the product of the two marginals assigns it zero. Thus their total variation distance (supremum over events) is one, and their mutual information is infinite. This holds for each finite distance between the observation window and the exterior. Unconditionally, a local variable consisting of the mark or an empty sentinel and the exterior have total variation distance from independence at least $p_a$, by the same membership test excluding the sentinel. The local conditional distribution on occupied windows is supported on an exterior-dependent $\mu$-null set. This rules out a positive absolutely continuous component for an exterior-conditional single-particle velocity redraw. It does not show that the mark is uniquely recoverable, or that the intersection of all exterior sigma-fields determines it.

## 3. Removing isotropy and spatial ergodicity from conditional singularity

In fact Section 2 holds for any nonempty spatially and temporally stationary planar gas of the stated kind with pairwise distinct bounded velocities. There need be no common positive lower speed, provided the velocity domain used for the compact-set construction is enlarged to the closed ball. We retain bounded speeds for the configuration-space action. Neither ergodicity nor rotation invariance is required.

**Velocity-line exclusion.** For every deterministic affine line $L$ in velocity space, $\mu(L)=0$. Indeed, take any two marks on $L$. Their nonzero difference is parallel to $L$, so their minimum separation over all real times equals the absolute difference of their initial center coordinates normal to $L$. These transverse coordinates are therefore 1-separated. At most $1+\lfloor\sqrt{2}\,s\rfloor$ such particles can lie in a square of side $s$. Spatial stationarity gives expected count $\lambda s^2\mu(L)$, proving the assertion as $s\to\infty$. Distinct velocity marks and both time directions matter here. This proves diffuseness as well.

**Spectral reduction.** Without rotation invariance, take any finite maximal spectral measure of the full representation. For any $(k,\omega)$ with $k\ne0$, the set of velocities $u$ satisfying $k\cdot u+\omega=0$ is an affine line. Tonelli and velocity-line exclusion show that, for $\mu$-almost every deterministic $u$, the spectral measure of the resonance plane away from $k=0$ is zero. The resonance plane intersects the frequency axis $k=0$ only at the origin, regardless of spectral mass elsewhere on that axis. Thus the invariant projection for the observer flow agrees with the projection for the entire space-time action. This argument applies to any prescribed velocity measure that vanishes on affine lines.

Write $\mathcal I$ for the invariant sigma-field of the entire space-time action, and $F_b$ for occupancy of $B_b$ with $0<b<1/2$. Its conditional mean $f_b=\mathbb E[F_b\mid\mathcal I]$ is positive almost surely. Otherwise, on the invariant event $\{f_b=0\}$ there is almost surely no center in $B_b$ or in any of its countably many rational translates, contradicting nonemptiness. Translated windows have the same conditional mean by invariance. The observer ergodic theorem gives time density $f_b>0$ for every rational initial offset and each rational radius, for each fixed $u$ in the full-$\mu$ set of directions just obtained. No actual velocity equals this fixed $u$, so deletion of finitely many particles preserves positive occupation. A smaller rational disk with a nearby rational offset gives a positive lower time density for any initial offset. This suffices in the compact projection test in Section 2, proving $\mu(S_K(Y))=0$ and the corresponding conditional singularity and information assertions without either symmetry assumption. This extension yields an almost-every-velocity statement. Section 1 obtains every deterministic nonzero velocity under the official symmetries.

## 4. A quantitative two-window test

Fix disjoint disks of radius $0<a<1/2$, with centers $0,R e_1$, $R>2a$. Let $\alpha_a(R)=\sup_{A,B}|\Pr(A\cap B)-\Pr(A)\Pr(B)|$, where each event reads its corresponding initial **marked** window. Set $p=\lambda\pi a^2$ and

$$
N=1+\left\lfloor\frac{2 M R}{m(1-2a)}\right\rfloor.
\qquad
\boxed{\displaystyle\alpha_a(R)\ge\frac{p^2}{36N}}.
$$

Partition $[-M,M]$ into $N$ intervals of equal length $h=2M/N<m(1-2a)/R$, with disjoint endpoint conventions. The left events $A_i$ select a particle in the left disk with $v_x\ge m/2$ and $v_y$ in bin $i$. The right events $B_i$ use $w_x\le-m/2$ and the same transverse bin. Their marginal probabilities are equal, $p_i=\Pr(A_i)=\Pr(B_i)$, by reflection symmetry of the *one-point* velocity law and translation invariance. Proper rotational symmetry suffices for the one-point reflection. Isotropy and $|v|\ge m$ give $\sum_i p_i\ge p/3$ by the angular aperture of the sector.

The matching pair $A_i,B_i$ cannot occur. For their displacement $z=R e_1+e$, $|e|\le2a$, and relative velocity $d=v-w$, one has $d_x\ge m$, $|d_y|\le h$. The minimum separation on the line of relative motion is
$$
\frac{|\det(z,d)|}{|d|}
 \le 2a+R\frac{|d_y|}{|d|}<1.
$$
The denominator is nonzero. This argument uses the all-real-time hard core, as in PC-674.

Take independent uniform signs $s_i\in\{-1,1\}$, used only to select observables. Define $F_s=\sum_i s_i\mathbf 1_{A_i}$, $G_s=\sum_i s_i\mathbf 1_{B_i}$. Disjoint bins and one-particle windows ensure $|F_s|,|G_s|\le1$. Averaging their covariance over the signs cancels the off-diagonal terms, giving $-\sum p_i^2$. Some choice of signs has covariance of absolute value at least $\sum p_i^2\ge p^2/(9N)$. Integrating the threshold indicators of $(F_s+1)/2,(G_s+1)/2$ bounds this covariance above by $4\alpha_a(R)$. This proves the bound. It excludes local marked mixing faster than $1/R$, including finite dependence and summable integer-distance coefficients. The events depend on $R$; fixed-observable asymptotics and the unmarked process are separate questions.

There is a directly measurable second test. For $R>1+2a$, imagine **independent** draws from the two individual window laws. Conditional on occupancy their locations are independent uniforms in the respective disks and their velocities are independent with common law $\mu$, independent of location. Their relative velocity is nonzero almost surely and has uniform direction. At separation $z$, their infinite-line trajectories would approach within one with probability $2\arcsin(1/|z|)/\pi$. This marked two-window event has probability zero in the true law. With $X,Y$ independent uniform displacements in $B_a$, it follows that

$$
d_{\rm TV}(P_{0,R},P_0\otimes P_R)\ge
p^2\,\mathbb E\left[\frac{2}{\pi}\arcsin\frac1{|R e_1+Y-X|}\right]
=\frac{2p^2}{\pi R}+O_a(p^2 R^{-3}).
$$

The remainder follows by Taylor expansion uniform for bounded $Y-X$, using $\mathbb E(Y-X)=0$. Total-variation events may involve the pair jointly. The sign argument above supplies the separate-event estimate appropriate to $\alpha$.

## Scope

The absolutely continuous spectrum for each specified moving observer uses the official symmetries and spatial ergodicity. The exterior conditional singularity survives under the weaker hypotheses of Section 3. The finite-window covariance bound uses spatial stationarity, isotropic one-point marks, the speed bounds, a positive intensity, and the hard-core geometry. None requires the speed to have a density. Conditional singularity concerns arbitrarily distant *entire exteriors*, while the rate concerns *two bounded windows*. These constraints allow highly coordinated hypothetical stationary disk configurations. No construction of such a gas or contradiction to mere translation ergodicity is obtained. The founding record designates Lean verification. No Lean solution or checker pass is claimed.

The disk formulation and earlier line-process and directional ergodic results are documented in [the literature comparison](literature.md).
