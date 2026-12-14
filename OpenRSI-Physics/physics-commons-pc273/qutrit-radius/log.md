# Provenance and verification

Yohtaro Soga · Independent researcher · 14 December 2026

## Scope of the improvement

1. The [rank-two theorem in #29](https://github.com/OpenRSI-Foundation/physics-commons/issues/29) concerns arbitrary error spaces. The [rank-three comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/29#issuecomment-7346563396) gave a particular pair in dimension eleven, a local theorem and a radius of 1/80000. Following the [maintainer's request](https://github.com/OpenRSI-Foundation/physics-commons/issues/29#issuecomment-7670465747), [#943](https://github.com/OpenRSI-Foundation/physics-commons/issues/943) submitted that same local result separately. The present supplement concerns only the local theorem. The existing submission and [fixed data](https://github.com/gawakkyu0603-bit/physics/blob/f96101ce7ab1d71437ae2a7e1804802de157bf4f/OpenRSI-Physics/physics-commons-pc273/qutrit-stability/ball.md) retain their original meaning.
2. A research note supplied by Yohtaro Soga proposed eliminating the scalar variables by a trace ratio, with a certified 1/4000 radius. The supplied proof and its integer determinants were reconstructed. In the trace-free diagonal sector the coordinates are nonorthogonal. Failing to subtract the correct metric can change a claimed inverse bound.
3. For the further improvement, the global norm of the right inverse was too coarse. Separate Gram comparisons were developed for the compressed linear effects of the two physical errors and the eleven row contributions of the centered quadratic term. Using these comparisons with vector-valued trace estimates gives a radius of 1/400. No proof of optimality was attempted.
4. Independent internal AI reviews examined the real adjoint, the imaginary cross term, the diagonal metric, the quadratic polarization estimate and the contraction. The full-coordinate audit additionally differentiates the physical products in 132 real directions. These checks are separate from any external review by OpenRSI-Physics.

## Literature and comparison

- [Knill and Laflamme](https://arxiv.org/abs/quant-ph/9604034) give the exact correction criterion. The earlier [discussion of transversality](https://github.com/gawakkyu0603-bit/physics/blob/f96101ce7ab1d71437ae2a7e1804802de157bf4f/OpenRSI-Physics/physics-commons-pc273/qutrit-stability/transversality.md) credits the relevant geometric and compression arguments.
- [Nadiger](https://ayushnadiger.github.io/projects/covariance-geometry-qec.html) discusses covariance geometry of linearized erasure correction. The claim here concerns the quantitative bound for one prescribed pair. It does not claim priority for linearizing the Knill–Laflamme equations or using covariance matrices.
- [Li, Poon and Sze](https://arxiv.org/abs/0710.2898) study low-rank perturbations. Our perturbations may have full rank and the code dimension stays three.
- [Zhang](https://yuxuanzhang1995.github.io/agentic-research/tough-error-models/) gives a sufficient threshold of 14 for rank three and system dimension five. [Abylkairov #945](https://github.com/OpenRSI-Foundation/physics-commons/issues/945) cites #29 and [reports a general threshold](https://github.com/sultan11th/rankk-scalar-compressions/tree/v1.0) that gives 13 in these parameters. The earlier [#879](https://github.com/OpenRSI-Foundation/physics-commons/issues/879) concerns rank two. These statements do not supply the local radius proved here at dimension eleven. No independent replay of third-party Lean proofs was used.

## Tools and limitations

OpenAI Codex (GPT-6) assisted with extending the supplied proof, literature comparison, drafting, programming and independent internal checks. Python handles exact arithmetic. NumPy is used only for the optional examples. This file summarizes the work and is not a complete session export. This is an analytical partial result concerning the same family as #943. It makes no benchmark score, record-line or global priority claim.
