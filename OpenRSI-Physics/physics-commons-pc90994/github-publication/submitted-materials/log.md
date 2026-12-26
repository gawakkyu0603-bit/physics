# PC-90994 research record

Dates and times below use JST on 27 December 2026. This is a technical summary of the work with Codex. No external submission was made.

## 04:40–04:42 — Prior work and setup

Read [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8933) from the intake snapshot. The [decision](https://github.com/OpenRSI-Foundation/physics-commons/issues/8933#issuecomment-8101217902) concerns admission of the problem. I retrieved the [fixed Markdown manuscript](https://github.com/DelicateNorman/capillary-lobe/blob/b89daa1432619808dc60649cb269888f5d6256ec/proof.md) by Zhang and Cui and examined the problem formulation, Sections 1–4, the Fourier formulas and large-index estimates in Sections 6 and 8–9, the small-contrast argument and quadrature setup in Sections 14–15, and the references. Their estimate rules out profiles within 0.04 of one on both sides. Their directional solution lacks half-turn symmetry. I did not rerun their certificate.

The initial web search used "capillary" "anisotropic" stationary directional cascades Kochurin Zakharov Korotkevich and the problem title. I checked the local issue index for "capillary" and "90994". A GitHub search for "PC-90994" in OpenRSI-Foundation/physics-commons returned the proposal.

## 04:42–04:45 — Angular analysis

I tested the strong form against the profile and matched the integrated cubic terms to a sum of weighted squares. One weight is negative, preventing an immediate global dissipation argument. The magnitudes of that weight transported to shifts A and B are bounded after their respective changes of variable. The images have disjoint interiors on the half-turn circle. This observation permits the mass above a lower bound to control the negative term. Large positive peaks carry no separate penalty.

A floating-point exploration with NumPy and SciPy isolated the interaction between the weak second harmonic and two adjacent higher harmonics. Multiplying the second harmonic in the test by about 4.1847 cancels the cubic term containing two copies of the weak harmonic. Summing adjacent pairs by rows gives a smaller bound than estimating each interaction by a common maximum.

## 04:45–04:48 — Certificate

The checker uses 96-bit ball arithmetic with Python 3.14.11 and python-flint 0.9.0. The initial complex quadrature estimate lost precision through inversion of wide phase enclosures. Bounding the imaginary parts by analytic derivatives instead resolved that problem. An initial endpoint split gave an insufficient bound on the tail of the mixed coefficient. The final interval split uses cells 640 through 2329, numbered from zero, for integration by parts. It controls shifted and unshifted comparisons at every frequency above the finite block.

Run the following command from this directory with python-flint available.

    python -B -X utf8 check.py

The [saved run](check-output.txt) passes all assertions. It requires no network access, randomness, external input files or proposer code. The [proof](solution.md) explains the bounds on quadrature errors, transport densities and the infinite tail. This is a computer-assisted proof subject to review. There is no formal proof assistant transcript.

## 04:48–04:52 — Checks and limitations

I compared equation (7) before imposing stationarity with the original weak integral on five random real profiles in a floating-point diagnostic. The implementation used NumPy 2.4.2, SciPy 1.17.1, default_rng(90994), second Fourier coefficient 0.17, and eight higher complex coefficients with independent real and imaginary normal samples scaled by 0.012. Both orientations were averaged on 97 angular points and 250 Gauss nodes in t. The largest absolute difference was below 6.2 times 10 to the power minus 16. This diagnostic checked the algebra separately from the interval proof. It is not used for any certified inequality.

I checked both comments on the proposal. Further repository searches used "PC-090994", "capillary wave cascade", "capillary-lobe" and "90994". They showed only the proposal or no matches. Web searches by the titles and arXiv identifiers supplied abstract-level material for [the anisotropic simulation](https://arxiv.org/abs/2610.40090), [the kinetic simulation](https://arxiv.org/abs/2612.18493) and [Galtier's review](https://arxiv.org/abs/2001.10270), plus portions of that review. Direct access to the version-specific abstract links failed. I found no solution of this exact question in that limited search. This does not establish priority.

The result is a necessary relation between the minimum and the second angular moment. It rules out any height of spike above a sufficiently high minimum. It leaves the deeper-trough regime open, including the additional requirement of positive flux.
