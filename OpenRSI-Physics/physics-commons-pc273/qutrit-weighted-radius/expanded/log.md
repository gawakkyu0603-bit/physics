# Sources and methods for the closed radius 1/75

Yohtaro Soga · Independent researcher · 19 December 2026

## Attribution and scope

1. [Knill and Laflamme](https://arxiv.org/abs/quant-ph/9604034) give the exact correction conditions. In our application only the span of the two perturbed errors is being corrected. The identity is used to test independence of products.
2. [Soga, #29](https://github.com/OpenRSI-Foundation/physics-commons/issues/29) treats a separate qubit theorem. Its [rank-three supplement](https://github.com/OpenRSI-Foundation/physics-commons/issues/29#issuecomment-7346563396) and [#943](https://github.com/OpenRSI-Foundation/physics-commons/issues/943) identify the [original pair](https://github.com/gawakkyu0603-bit/physics/blob/f96101ce7ab1d71437ae2a7e1804802de157bf4f/OpenRSI-Physics/physics-commons-pc273/qutrit-stability/ball.md). We keep all eleven rows, their order and their scale.
3. [Soga, 1/400](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7697223307) introduced the trace-ratio formulation and the site estimates for this pair. The [pinned files](https://github.com/gawakkyu0603-bit/physics/tree/51ce1ad79a9997004eded508aa633f1d3c48bcde/OpenRSI-Physics/physics-commons-pc273/qutrit-radius) remain the reference for that result. The [maintainer's confirmation](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7859556678) concerns the 1/400 supplement.
4. [Xinglang Zhang and Zhiqing Cui, #2632](https://github.com/OpenRSI-Foundation/physics-commons/issues/2632) supplied the partition 01221220110, the new base code, different weights on the two physical inputs and the expansion pairing AX and BX with EW and FW, including EZ and FZ. Their certified radius is 1/120. We retain these ideas and give the new estimates below.
5. [#1045](https://github.com/OpenRSI-Foundation/physics-commons/issues/1045) concerns normalization and general dimension ranges. No normalization is applied here. We make no global priority claim.

## Derivation and checks

- The first search weighted whole rows. Splitting the weights by column allowed the diagonal and off-diagonal horizontal directions to have different costs. Weighted orthogonal projection subtracts a separate mean for each group and column. The resulting Gram can still be checked with four small forms.
- Instead of taking a norm over arbitrary traceless matrices at a site, the calculation uses the form on the traceless part of a single outer product. The phases disappear in the inverse Gram form. Six rational comparisons per site suffice.
- To combine the mixed and quadratic bounds, use the tangent majorant for the square root and reserve the row-dependent part before comparing coefficients. The uniform term is charged only once.
- Python with NumPy and SciPy was used to search for candidate weights. The search was exploratory. It does not certify an optimum. The displayed rational tables suffice to reproduce the proof without running the search. All decimal constants in the proof are rational.
- Two internal AI checks examined the proof and the implementation. One constructed a separate, full-coordinate rational audit. A second checked coefficient normalizations, the complex signs, the fixed-point argument and the presentation. The reporting of column indices was aligned across the programs.
- OpenAI Codex assisted with derivation, numerical search, implementation, drafting and independent internal checks. This file is a summary of methods. The public organizers have not been asked to endorse these internal checks.
