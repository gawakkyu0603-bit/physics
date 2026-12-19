**Analytical supplement to #943: a certified radius of 1/400 for the same error pair**

For the two diagonal matrices in the [original certificate](https://github.com/gawakkyu0603-bit/physics/blob/f96101ce7ab1d71437ae2a7e1804802de157bf4f/OpenRSI-Physics/physics-commons-pc273/qutrit-stability/ball.md), I obtain an exact three-dimensional correcting code for every pair of independent complex perturbations with operator norm at most 1/400 each, including the boundary. This increases the certified radius by a factor of 200 at unchanged scale. The code can depend on both perturbations.

Eliminating the four scalar unknowns gives 1/4000. Separate Gram estimates for the physical derivative and the eleven quadratic contributions give 1/400. On the frame ball of Frobenius radius 1/24 the iteration has norm at most 1493/36000 and Lipschitz constant at most 2627/2880. Two exact checks use integer leading minors and an independent 32-dimensional rational calculation.

This strengthens the [rank-three supplement to #29](https://github.com/OpenRSI-Foundation/physics-commons/issues/29#issuecomment-7346563396). The rank-two result in #29 is separate. The general sufficient bound reported in #945 gives dimension 13 at rank three and system dimension five. Here the system has dimension five throughout a specific ball in dimension eleven. I make no claim of optimality or of a universal result for all pairs in dimension eleven.

Could you include this stronger bound in the written review of #943? The original pinned submission remains unchanged. There is no new Lean or benchmark verdict.

[Paper](https://github.com/gawakkyu0603-bit/physics/blob/main/OpenRSI-Physics/physics-commons-pc273/qutrit-radius/radius.pdf) ・ [Source, inputs, certificates, work log and reproduction instructions](https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc273/qutrit-radius)

SHA-256 of the SHA256SUMS file: `6544a41402f6b45069ae8754d694bd06128993c7c7e7fedac9647a3eacec3360`

Yohtaro Soga, Independent researcher. OpenAI Codex assisted with derivation, implementation, literature comparison, drafting and independent internal review. Python was used for exact arithmetic and NumPy for illustrations.
