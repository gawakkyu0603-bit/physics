# PC-91098 · Independent review of recovery

28 December 2026 UTC. A separate Codex reviewer checked the [supplement](supplement.md), the [original problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/9639), the submitted solution and lower certificate, and the [request for confirmation](https://github.com/OpenRSI-Foundation/physics-commons/issues/10538#issuecomment-8128504070). I found no unresolved gap in either the general recovery implication or its use for the printed polynomial. In particular the construction gives a bound for the full resistance integral at every sufficiently large radius.

## Obstacle and choice of parameters

The identity for $H^2-J^2$ follows by subtracting $J^2$ and rationalizing $Z-|w|$. Near a node at distance $s$, $J\le2s+s^2\le9s/4$ by bounding the product of the coordinate deviations by $s^2/2$. The given bounds for $|w|,Z,|y|$ then suffice for (5). The tilted spherical frequency obeys $(B^2-J^2)(B^2+u^2)=\epsilon^2 B^2$. On $K$, $|w|\ge r/2\ge2\epsilon$. This makes the comparison valid even for $J=0$.

For general data the strict failure on each circle, if assumed, survives smoothing on any fixed compact interval of log radii. Its smoothing scale can shrink with that interval. The upper bound on $e^{-s/2}N$ is independent of the interval. The Dirichlet constant $1/4$ on the cut circle cancels the term from differentiating $e^{s/2}$ twice. The forcing from $c_1 e^{s/2}$ survives with lower bound $\pi c_1^2/(2C_2)$ after rescaling. Testing on an interval of length $D$ gives growth proportional to $D$ against a bounded upper estimate. This proves the small-circle assertion. For the concrete data the stronger linear estimate (3) follows from $|h'|\le1$ and $P'(1)<75$ and bypasses this step.

For the auxiliary Poisson integral I get $8C/(\pi M)$ from the paired shifts up to $M$ and $2C/(\pi M)$ beyond it. The resulting derivative jump has the required sign. The outer gain before shrinkage is at least $\lambda/(96 L^2)-16CM/L^4\ge\lambda/(192L^2)$. On the inner circles $H\ge\sqrt r/2$ absorbs the allowed negative minimum. In the rough case the second auxiliary function dominates the smoothed weight in an outer collar, so only compact-set convolution accuracy is required. Crucially $d,\epsilon$ are chosen before $\eta$.

## Two weighted equations and the support constraint

The estimate (10) agrees with [Hörmander, Theorem 4.4.2, p. 94](https://www.math.ens.psl.eu/~benoist/refs/Hormander.pdf#page=103). I also checked the supplied derivation. The cutoff and compact mollification preserve the graph norm in the smooth-weight case. Orthogonal projection onto the closed forms preserves the adjoint image because the complementary summand annihilates the range of the first operator. Adding twice the logarithm yields the inverse-square factor, and local weak compactness suffices for continuous weights.

In the first equation division by $w$ occurs away from the nodes, permitting $G$ to vanish at both. The mean estimate uses disks of reciprocal radius $A^2 Q^4$, leaving powers $A^4 Q^8$. In two variables the smaller of the two distances to $z_2=\pm z_1 t$ is bounded by $\sqrt{|\mathcal P|}$. This includes the singular origin. The second right side is zero in an open tube of the curve, hence the solution is holomorphic there and the trace is pointwise. Squaring the polynomial growth and inserting the weight gives exponent $2(8+3)-30=-8$ in four real dimensions. The solution costs $Q^{17}$ locally, the polynomial costs $Q^4$, and the mean bound costs $A^2$, giving (14).

The Fourier symmetry preserves both the trace and the zero at the origin. With the positive sign in the forward transform the negative imaginary shift gives decay outside radius $(1-d)R+1$. The added smoothing leaves integrable decay of order five even during each fixed contour shift. The reference dominates the real, zero-mass correction throughout its support because $\eta<c$ and the extra two units of radius fit once $dR\ge4$. The normalized band probability, second tilted projection and final smoothing therefore have the required sign, mass, smoothness and radius. The second projection controls all $|t|\ge T$. The last smoothing gives an integrable majorant independent of $R$, and $S=(1+\tau)R+2$ runs over a half-line. This proves the lower-limit claim without interchanging a design infimum and a frequency supremum.

## Numerical cross-checks

I reran the original lower tests for the axes and quadrant under python-flint 0.9.0 at 128 bits. The axis tests used 1 and 11 leaves and the quadrant used 50,140 leaves at maximum depth 23. I ran the new [rational checker](check.py) separately. I also read the 32 integers from the original printed list and evaluated the polynomial by integer Horner recursion with denominator $5^{32}$ before the common scale. Both the exact value of $\xi$ and the derivative at one agree with [the recorded output](check-output.txt). The final strict margin is
$$
 \frac{324805020}{100000001}-3.24805
 =\frac{335039}{2000000020000}>0 .
$$
The computations check the data and scalar comparisons. The recovery proof is analytic and supplies no practical threshold radius. I did not re-evaluate the separate upper certificate.
