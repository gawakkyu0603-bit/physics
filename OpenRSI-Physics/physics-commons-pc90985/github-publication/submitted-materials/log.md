# PC-90985 research and verification log

UTC on 2026-12-26. This is a selected technical record of public sources, attempts and tests. It omits private data, internal deliberations and routine environment setup. Times identify work intervals to the nearest minute.

## 18:53–18:55 — Scope and prior work

Read [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8851), both comments, the official problem record and all 20 sections of [Zhang and Cui's fixed note](https://github.com/DelicateNorman/zero-dipole/blob/b173f089783e0c4122447ae1d9b35161c53bf461/proof.md). The published problem asks about every radius above one. The proposal already supplies the sparse reduction, kernel convexity, the diameter case, circle comparison, exact large-radius result for radii at least 4096, and a thin-shell asymptotic. Those results are credited in the manuscript.

Searched issues in OpenRSI-Foundation/physics-commons for “PC-90985”, “PC-090985” and “open magnetic flux”. Web searches included “zero dipole” with “open magnetic flux”, PFSS, star and square, “PC-90985”, “PC-090985” and “maximizing the open magnetic flux of a star”. The [Yeates paper](https://doi.org/10.1093/mnras/stag2221) treats the unconstrained dipole case, as confirmed by the abstract and theorem excerpts. No equivalent result was identified in the checked sources. This search does not establish worldwide priority.

## 18:55–18:58 — Three-point comparison

Tested the absolute residual against the secant through the projections of a non-diametral chord. A separate square bound for each third point fails. For instance at radius 2.5 in the coplanar test with b = −0.5 and v = 1 the integrated residual was approximately 1.405 times the reference. This does not furnish an admissible counterexample. Tested a correction proportional to the dot product of the chord midpoint with the displacement of the third point from that midpoint. This term integrates to zero under the physical constraint.

Computed the residual sign in circle coordinates and its exact integral on angular Fourier modes. The formula permits independent Legendre summation only after fixing the sign using the full convex kernel. Tested a floating-point grid of chord and third-point configurations. A simple correction succeeded on the tested grid at radius 2.5 but failed at 1.8. This informed the choice of a finite certificate.

## 18:58–19:02 — Exact arithmetic

Implemented rational polynomial coefficients for projected Legendre modes, bounds for the two angular functions and conversion to a tensor Bernstein basis. Consulted [Kalmykov, Nagy and Totik, §1](https://sat.net.technion.ac.il/files/2021/04/19.pdf) for the derivative inequalities. Used a gap-scaled analytic bound for the infinite remainder.

The first successful run used reference radius 5/2, 14 degree pairs and a correction affine in the squared half-chord length. Both boxes passed, with 198450 coefficient bounds per box. Lower reference radii required stronger estimates. A trial at radius 2 with 12 pairs gave 22 negative coefficients in the positive-b box. An initial quadratic modification produced negative coefficients in the other box. Using the quadratic modification only on prefixes of length at least three and retaining 20 pairs gave the final certificate. The first 12 pairs alone were insufficient for the tail estimate even after the polynomial tests passed.

## 19:02–19:06 — Verification

Wrote the proof including the arbitrary-measure equality argument. Repeated the final check with Python 3.14.11 and NumPy 2.4.2 using `python -B check.py`. The successful runs agreed with `check-output.txt` after normalizing line endings. There were 714420 nonnegative lower bounds on each of the two boxes. The rational upper bound for the tail coefficient is less than 1/500. This is an exact arithmetic calculation accompanied by analytic arguments, without a proof-assistant verification.

For a separate numerical check of equations (4)–(6), evaluated the defining secant with the Legendre polynomials of degrees 2 through 40, step two. Used 32-point Gauss–Legendre integration in z and 80 points on each of the two sign intervals of the azimuth modulo pi. Tested both choices of the sign of cos(beta) at (w,b,v) equal to (1,0,1), (1/3,−2/3,1/5), (9/10,−9/10,−1/2), (7/8,3/4,4/5). The largest absolute discrepancy from the polynomial formula was below 6.5e−15. The degree-40 reference values were 0.5879506000783906 at R = 2 and 0.3973131612191495 at R = 5/2. These checks are diagnostics outside the proof.

At 19:05, refreshed the issue search with “90985”, “PC-090985”, “zero dipole” and “four spots”. Only the proposal matched this problem among the returned records.

The final result covers every R at least 2 including equality classification. The remaining interval 1 < R < 2 is unresolved here. No counterexample was certified.
