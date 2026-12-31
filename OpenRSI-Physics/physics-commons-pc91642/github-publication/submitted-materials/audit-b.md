# Independent review of the tangent pole bound

I reviewed the manuscript with SHA-256 6768B7E971A689D2F02157AA3F2712A1E1FD39646C881FCCB724F8DFA2E62A80 against [PC-91642](https://github.com/OpenRSI-Foundation/physics-commons/issues/15978) and [the earlier argument in #16181](https://github.com/OpenRSI-Foundation/physics-commons/issues/16181). I found no mathematical defect in Theorems A or B. The nonsingularity hypothesis in A concerns the projective plane model over the complex numbers. B supplies necessary conditions on a normalization for more general models.

## Analytic continuation

I checked the sign of (5) from the velocity convention and the interior Cauchy formula. If the first coefficient vanishes, the area integral forces $\lambda=0$, and the exterior holomorphic function $zC(z)$ is bounded at infinity and real on the whole boundary. This gives a circle and handles the possibility of a degenerate coefficient independently of the angular speed.

Trivializing the two finite permutations need not trivialize the Cauchy germs. The proof explicitly handles a nonzero additive change first. In that case the entire change is an integral combination of meromorphic branches on the cover. Otherwise the continued coefficients are single-valued there away from the punctures. On a small punctured disk, equality with a fixed local Cauchy determination plus finitely many single-valued sheets on one sector suffices, because both sides are then single-valued on the punctured disk. This also works if a different branch has a critical point over a contour value. The exponent $h_p(b)/e_p(a)$ is multiplied by the degree of the composed projection. This explains the pullback in (1) even when its base coefficient is fractional.

## Divisor calculations

From $u=-v(G\circ\pi)$ the two lower bounds on $\operatorname{div}v$ give the negative of the coefficientwise minimum in (3). Their common relaxation has degree $\deg B-\deg G$. For a disk the minimum has one coefficient $+1$ and one $-1$. For (7) one sums $\operatorname{ord}dz-\min(\operatorname{ord}dz,\operatorname{ord}dw)$ over the normalization. Affine contributions to the minimum give exactly $c$, including singular branches whose two projections both ramify. At infinity the pole of larger order has the multiplicity of the line section, even at an isotropic direction. The total minimum there is $-d-r$.

For a smooth model the genus formula gives (8) independently of the polar calculation. If the isotropic contact is simple, $z$ extends at the point where $w$ has a simple pole. The extra fiber divisor outside the line section has degree at most $d-2$ on each side. At contact order $e\ge2$ the pole orders are $e-1,e$ up to exchange, so a factor two suffices. The cubic case has a third point when the two isotropic contacts are simple. As a diagnostic I checked the strict comparisons with $d$, $3d-4$ and $2d$ for all relevant degrees through 1,500.

## Examples and scope

For the Fermat ovals the sign-pair partition survives continuation. The binomial expansion has both pure coefficients nonzero in the stated degrees. For the singular octic the four linear tangent factors at zero are distinct, and any partition into two sets gives at most four transverse intersections counted with multiplicity. The Bézout lower bound is seven, and the smooth points at infinity cannot supply an intersection. All affine branches are immersed, so $c=0$. The new test excludes both families without relying on the transitivity assumption of the earlier solution. I found no implication in the converse direction when the degree inequalities pass.
