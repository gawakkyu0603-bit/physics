# Reading the no-return proof

This guide accompanies [the paper](https://aixiv.science/abs/aixiv.261227.000001). The initial excitation probability is p. Derivatives refer to dimensionless time t. The coordinate x = (N−2)t is used to cut time intervals. The witness μ = b−g and the polynomial J = −exp(Nt) μ have opposite signs.

| Objects | Role |
|---|---|
| Fⱼ, Pⱼ, B | Birth tail, point mass and integrated absorbing-state mass |
| S, U | Positive sums expressing the zero condition (1) |
| rⱼ, Lⱼ | Adjacent tail ratios with the stated normalization, and logarithmic time derivatives |
| h, β | Explicit comparison functions for the early sign estimate |

Qian’s diffusion acts on the initial variable. On p^k its generator gives −k(N+1−k)p^k+k(N−k)p^(k+1). Removing exp(−Nt) from the mean and rescaling its coefficients gives the birth tails. On the same basis the operator D gives k(N−k)(p^k−p^(k+1)). The factor 1−p cancels the pole of 4V. Substitution gives (G+4V)D−DG=D degree by degree. The diffusion controls the other block of the partial transpose. The birth chain instead permits a sign calculation with positive weights.

## Certificate algorithm

1. Propagate the componentwise box of tails by a stochastic uniformization step. Accumulate floored Poisson weights through order 128, bounding the omitted sum by the last term since the mean is below 17.
2. Add the missing mass to each upper endpoint. This covers discarded and rounded weights since every tail lies in [0,1]. Use monotone endpoint enclosures over a closed time cell.
3. Raise the lower probability only on a strictly positive lower sign for J/p. Lower the upper probability only on a strictly negative upper sign. Fixed-time uniqueness brackets every root throughout the cell.
4. Test the lower bound for the time derivative divided by p on the whole bracket. Apply summation by parts with endpoints selected by the sign of each difference.
5. Bisect an inconclusive cell, restarting from the left enclosure and passing the first child's result to the second. Stop with failure if depth 16 is exhausted. Closed cells cover shared endpoints.

The analytic comparison covers early times. The finite certificate covers 33–512 emitters in the middle regime. Higher sizes use analytic tails there. At late times the curvature estimate rules out a first stationary point. The CSV in the package reports all 480 sizes. The code and directed bounds provide the proof. The checksum checks file integrity.

## Physical scope

For fixed finite N, restrict time to a compact subinterval strictly inside the entangled ray. A negative partial-transpose eigenvalue stays uniformly separated from zero there. Continuity of finite-dimensional evolution and eigenvalues protects entanglement on that interval against sufficiently small bounded generator changes. This argument gives no uniform margin at onset or at infinity. Added local channels can break closure on the symmetric ladder. Conditional dynamics and finite detection thresholds need separate analysis.
