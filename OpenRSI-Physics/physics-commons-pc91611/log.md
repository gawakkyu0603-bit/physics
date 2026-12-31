# PC-91611 research record

31 December 2026. Approximate UTC. This is a short record of evidence, intermediate results and checks.

## Source comparison

- 10:36–10:37. Compared the official question and [issue 15814](https://github.com/OpenRSI-Foundation/physics-commons/issues/15814) with the [Zhang–Cui fixed proof](https://github.com/DelicateNorman/quantum-mirror-static-detunings/blob/301a5cce6608af0b3127a33e230c4c9e04bfb9f4/proof.md). It establishes the speed penalty, the logarithmic lower bound under a spatial assumption and the matching order for the square-root family. We reuse the coefficient identities, speed penalty, short-time comparison and spectral bins. The periodic comparison does not apply to unrestricted couplings.
- 10:38–10:40. Searched for register-wide reflection, time-averaged returns, diagonal disorder, inverse participation bounds and robustness in spin chains. The [mirror construction](https://arxiv.org/abs/quant-ph/0405029) and [disorder](https://arxiv.org/abs/1001.2444) and [robustness](https://arxiv.org/abs/1105.0071) studies are background. Comparisons to this literature were at abstract or excerpt level. Searches and an independent internal review did not locate the same unconditional bound for the stated measure of fidelity. No global priority claim follows.

## Mathematical work

- 10:37–10:39. Used the eigenvalue spacing and reflection symmetry to control the mass of a selected mode at all cuts of a block. Running maxima avoid having to choose a single energy for the whole path. A nested partition counts scales by a telescoping logarithmic mass ratio. Cutoffs of this same eigenvector supply orthogonal tests near the local upper edge. Summation of overlapping spectral bins gives the logarithm.
- 10:39–10:44. Independent review checked the cut residual, the number of admissible scales, the endpoint convention, interaction of the cutoff tests, and the transfer to the full evolution. The check program uses a family with squared couplings proportional to the product of distances from the two ends, for which the eigenvector signs under reflection alternate and the scaled eigenvalues differ by two. It tests the cut inequalities and cutoff identities exactly, plus the nested-bin estimates at multiple rational scales. This program checks algebra only. The proof does not extrapolate from regular couplings.
