# Independent review of the local certificate and return estimates

|File|SHA-256|
|---|---|
|[proof.md](proof.md)|88027B2BF0A691B47BA476085D2FEE55C32E7E5F5F08077E528E3DE1C9DE8424|
|[check.py](check.py)|54A09668EC488A8A579D3347D4DC0394B5984C34FFF87D7196A6D97507FFD281|
|[check_output.txt](check_output.txt)|342C5B57FA3150744A1AB7CECF4E1F1EA778B09C2CC2F33DFCE0DFBE6FB97D93|
|[windows.md](windows.md)|CD6D5665DCE6A47A60109213545D6FA8BD1B15625C27DFF604F92C424B87D3C4|

**Verdict and scope.** I found no unresolved error in the stated local, volume or waiting-time results. The 54 points are certified local minima. This calculation gives no global exclusion outside their neighborhoods. The lower bound on the longest gaps concerns visits restricted to the local neighborhoods, and nonattainment applies to these exact points. The upper waiting bound can target any minimizer by compactness.

## Attribution

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15876) gives the orbit relations. [Gradina's saturation theorem, part 4](https://github.com/ilgrad/large-wave-effect/blob/b200e5b65771c06c9ea0a73fa5da78d134a99117/paper/sections/linear.tex#L1388-L1407) already excludes arbitrarily close mixing on 27 sites. The Laplacian convention preserves these probabilities by conjugation and a global phase. The [fixed solution in #16067](https://github.com/gitchw/physics-commons-contributions/blob/3eedc777e2429847a508fd4c866061a9d387f750/pc91630/proof.md) gives the two-sided bounds on the maximum probability error. Its §6 numerators at indices 1 through 9 agree exactly with the checker seed, and its other five are obtained from the displayed linear relations. I inspected the fixed text, without rerunning its global exclusion code. The local verification only requires the nine seed coordinates. The waiting estimate uses the established quantitative filling principle for Diophantine linear flows, with an explicit Fourier proof here. See [Bounemoura](https://arxiv.org/abs/1506.06469).

## Local computation

I ran the local checker with Python under both normal and optimized execution using isolated mode, with bytecode suppressed. Both outputs matched the recorded text after line-ending normalization. The checks use explicit exceptions. My additional numerical test used 105-digit decimal arithmetic, the arithmetic-geometric mean iteration for $\pi$, all 27 Fourier terms directly, and cofactors obtained from determinants with pivoting. At the certified center it gave the stated active indices and signs and the following diagnostics.

|Quantity|Independent numerical value|
|---|---:|
|Largest active residual|$6.92\cdot10^{-70}$ or less|
|Largest inactive absolute deviation|0.0010114939363|
|Smallest dual weight|0.0012365586524|
|Maximum inverse row sum|78.89517980|
|Maximum spatial entry divided by its column weight|13125.37685 or less|
|Volume coefficient for the 54 copies|388513289838.12243|

These decimal values check consistency. The certificate instead uses deterministic rational error bounds. The checker reduces the kernel arguments modulo 27 before approximating cosines. The stepwise floor recurrence has component error below 150 per Taylor term, including negative arguments. Summed over 121 terms this gives a complex error below $10^5/q$, including the argument and truncation allowances. The power series for the real-angle complex exponential has the required remainder by integration along the real segment. The Jacobian is evaluated by the product rule at the approximate factors, so there is no need to differentiate the integer rounding operations. The Gauss–Jordan pivots are checked and the accumulated determinant is that of the approximate Jacobian, consistent with the reciprocal used for the volume.

The mean squared row norm of the phase forms is two. This gives the Hessian bound eight in mixed unit directions, hence the inverse contraction estimate on the stated ball. The active signs and the inactive separation persist out to the larger local cube by $3\rho=0.000015$. The simplex weights stay positive under the inverse perturbation. For a nonzero displacement the radial derivative of every active maximizer is positive because $1/15000-8\rho>0$, so inward motion decreases the maximum. The isolated polynomial solution has algebraic phases by transfer with a rational isolating box. To see the transcendence step even when $e^{it}=1$, take $m$ large enough that $e^{it/2^m}\ne1$. If both phases were algebraic, this root and $e^{-it\mu_1/2^m}$ would be algebraic, contradicting Gelfond–Schneider with exponent $-\mu_1$ and the logarithm $it/2^m$.

## Volume and waiting times

The common cube-root shift respects the triple products. The units modulo sign act faithfully on the positive active set, since a stabilizer must fix the index 3 up to sign and 10 sends 7 to $-11$ modulo 27. Distinct permutations are separated by the active margins, and the six other images at each permutation are separated by their ninth angles. Images preserve Haar measure even when a cube is mapped to a skew parallelepiped. Appending ones to the simplex vertices gives columns $-B_{*,i}/w_i^*$, so the determinant formula and the factor $54/(9!(2\pi)^9)$ follow. The inner and outer dilations change volume by $O(\epsilon^{10})$.

In the filling proof the degree-nine norm lower bound is applied to differences of frequency vectors as well as to single vectors, accounting for $36H$ in the shell sum. On each side of zero, the $n$th frequency has absolute value at least $n(36H)^{-8}$. The two independent time uniforms give the squared reciprocal decay. The shell majorant totals $4(1+2^{16}/(1-2^{-4}))/2^{22}<1$. This yields a positive average for the localized nonnegative density on every interval. The lower gap argument uses enlarged boxes of radius $80002\epsilon$, allowing both the symmetry distortion and an extra time $\epsilon$ on either side of the visit. Their Haar mass is $O(\epsilon^9)$, so the disjoint-window lower bound indeed forces a gap scale of order at least $\epsilon^{-8}$.

## Finite windows

The spatial sandwich in [windows.md](windows.md) applies uniformly for small $\epsilon$, since the inverse symmetry maps every $\eta\epsilon$ perturbation to one of radius at most $2\eta\epsilon$, inside the original fixed cube around the relevant sublevel set. The shift in the error threshold is at most $3\eta\epsilon$. The shortened temporal interval convolved with the triangular kernel stays within the observation interval, and the enlarged one gives value one throughout it. Extending to negative times for the enlarged integral is legitimate even at $a=0$. Each spatial coefficient carries the factor $\nu_\pm$, so the relative nonconstant error is controlled by the reciprocal-square sum times $\tau^{-2}$, without dividing by another factor of $\epsilon^9$. With $\tau=\eta W$ and $\delta=\eta\epsilon$, the shell bound is $O((W\epsilon^8)^{-2}\eta^{-18})$. Balancing it with $\eta$ yields exactly the stated exponent $2/19$. No step depends on the starting time. The lower obstruction follows by taking a smaller constant than the one in the lower bound on the supremum of the gap lengths.
