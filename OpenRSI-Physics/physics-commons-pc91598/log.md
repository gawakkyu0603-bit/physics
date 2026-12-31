# Research record for PC-91598

31 December 2026, UTC. This is a summary of the public mathematical work and checks.

## Question and literature

- From 10:25, compared the official record with [proposal 15799](https://github.com/OpenRSI-Foundation/physics-commons/issues/15799) and [Zhang and Cui's fixed analysis](https://github.com/DelicateNorman/elastic-rim-bond-threshold/blob/e71e47419cc796f6d733aafbfdca96c0236fd0a6/proof.md). Their global spacing bound, the sharp leading term and the small-budget example are essential for interpreting the question. A Physics Commons search for 91598 also returned 2212, where that number occurs in an unrelated array.
- Searched for equally spaced boundary arcs, optimization of Robin and mixed eigenvalues in the disk, frequent alternation and inverted interfaces with rim energy. [Legendre](https://doi.org/10.4153/CJM-2010-042-8) considers mixed Dirichlet and Neumann conditions. [Borisov](https://arxiv.org/abs/math-ph/0209004) treats frequent interchange of boundary conditions. [Extremal Steklov–Neumann boundary partitions](https://arxiv.org/abs/2612.11040) concerns eigenvalues with a boundary weight. These comparisons are from abstracts or search excerpts. I did not identify an exact global comparison in the constrained disk problem with a bounded Robin contrast. The search does not establish priority outside the sources checked.

## Proof and review

- 10:26–10:29. Compared regular and stretched cells using logarithmic radial distance. The leading half-cylinder solution vanishes on vertical seams. Varying its amplitude permits independent stretching with a strictly negative quadratic excess after the linear term cancels. Keeping the exact periodic profile in a second comparison removes the constant error. The unconstrained test has to be corrected in the radial direction. The correction for nearby lengths must be small relative to the squared deviations.
- 10:29–10:31. Added the second coefficient, whose trace contribution and the conversion from the radial logarithmic derivative are separate. The internal reviewer suggested using a shifted spectral parameter for the strict order-one estimate. This change is included. The [review](audit.md) covers the final proof, the volume correction and the second coefficient.
- The [exact arithmetic check](check.py) covers the two cell identities, seam energy constants and expansion algebra. The [optional diagnostic](diagnostic.py) uses a Fourier truncation of the regular coating. It solves the equation for the dipole trace after eliminating the high harmonics. The finite cutoff and rounding affect the displayed numbers. This experiment neither establishes optimality nor determines a cutoff for the theorem.
