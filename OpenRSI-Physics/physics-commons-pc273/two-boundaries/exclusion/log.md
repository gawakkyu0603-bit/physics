# Development of the four-plane exclusion

27 December 2026 UTC. Starting point: [Soga's lifted-radius argument, Section 6](https://github.com/gawakkyu0603-bit/physics/blob/23bf92ab38243bfcd3414e054794942464011c52/OpenRSI-Physics/physics-commons-pc273/lifted-radius/expanded/lifted.pdf) and [Zhang and Cui's recheck](https://github.com/OpenRSI-Foundation/physics-commons/issues/8491). Their respective certified radii were 0.27125 and 0.27126.

* Explored new separating forms and separating row spaces. A congruence normalizing the sum of the two weights to twice the identity allowed numerical searches over the common scale. I used L-BFGS on a Schur margin and varied the splits where the edges were most sensitive.
* Adaptive bisections after the outer splits gave successful checks at 0.272, 0.2725, 0.273, 0.2735 and 0.274. Generalized eigenvalues for the frozen data suggested the first obstruction around 0.27403960303. No floating point inequality is needed for the final certificate.
* Attempts at 0.27425 and a different ten-plane clipping experiment near 0.275 and 0.276 were inconclusive. Those failures give no physical upper bound.
* The archived 47 leaves give 2,585 exact positive definiteness checks in addition to the weights. The same certificate fails at a radius larger by one unit in the tenth decimal place. See [proof.md](proof.md) and [the independent check](final-audit.md).

Run python -B check.py in this directory. Only the Python standard library and branches.json are needed. The independent audit used a separate real symmetric representation.
