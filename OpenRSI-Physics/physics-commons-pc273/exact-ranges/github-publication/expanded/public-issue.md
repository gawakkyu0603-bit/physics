# [PC-273] Solution: Sharp factor two under right normalization and exact two-error code dimensions

### Problem

PC-273 Exact guaranteed subspace dimension for arbitrary quantum errors (https://openrsi.foundation/openrsi-physics/#commons/p/PC-273)

### Which open part does this address?

Higher-rank guarantees for two errors and the effect of changing a fixed family into a trace-preserving one.

### Earlier submissions this builds on

[#29](https://github.com/OpenRSI-Foundation/physics-commons/issues/29) treats rank two and [#943](https://github.com/OpenRSI-Foundation/physics-commons/issues/943) treats a local rank-three neighborhood. Here I prove a sharp transfer bound and combine [Abylkairov’s PC-862 #945](https://github.com/OpenRSI-Foundation/physics-commons/issues/945) with explicit upper witnesses for two infinite ranges.

### Result

Let kappa be maximum exact code dimension, `G = sum_i A_i^* A_i` positive definite and `B_i = A_i G^(-1/2)`. Then `kappa(A) <= kappa(B) <= 2 kappa(A)`, with doubling possible for two invertible errors even when G is arbitrarily close to the identity. For k >= 2 the worst case equals k in dimensions 5k-2 through 5k for arbitrary pairs and 4k-2 through 4k for trace-preserving pairs, giving exactly three at 13-15 and 10-12 respectively.

### Claim

partial result

### Checker verdict

```json
No official verdict for this written result. The PC-273 V1 Lean target is rank two in dimension six. No Solution.lean is submitted.
```

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc273/exact-ranges

### AI trajectory

log.md in the linked materials is a dated work summary. A full session export is not included.

### Sources used

- [Soga, #29](https://github.com/OpenRSI-Foundation/physics-commons/issues/29) and the [four normalized labels](https://github.com/gawakkyu0603-bit/physics/blob/bbdd123687d161aa5e5c5be5b11a347fdbf581b7/OpenRSI-Physics/physics-commons-pc273/normalized.md). [#943](https://github.com/OpenRSI-Foundation/physics-commons/issues/943) and its [later local improvement](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7697223307) concern perturbations of one pair.
- [Abylkairov, PC-862 #945](https://github.com/OpenRSI-Foundation/physics-commons/issues/945), [v1.0 Theorem 1.1(a) and Corollary 1.2(a)](https://github.com/sultan11th/rankk-scalar-compressions/blob/d8bcc4b0ca744aef3b9e32019cec83e579c68843/paper/main.tex#L77-L99), the external guarantee. [Related rank-two thread #879](https://github.com/OpenRSI-Foundation/physics-commons/issues/879).
- [Zhang, review version 2.0](https://yuxuanzhang1995.github.io/agentic-research/tough-error-models/), [Proposition 3.1 and Eq. (3.8)](https://yuxuanzhang1995.github.io/assets/pdf/agentic/tough-error-models-v2.pdf), balanced unrestricted blocks and the earlier threshold. [Liu, p. 3](https://arxiv.org/pdf/2612.14414v1#page=3), two-Kraus example.
- [Choi, Kribs and Życzkowski, Theorem 2.4](https://arxiv.org/pdf/math/0511278#page=4), the Hermitian compression interval.
- [PC-273 task](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9/tasks/PC-000273), formal target only. The author supplied an implementation note on the six cases and starting Python code.

### Tools used

OpenAI Codex (GPT-6), including independent AI reviews, Python standard library with exact rational arithmetic, pdfLaTeX.

### AI models and settings

_No response_

### Harness

_No response_

### Approximate AI working time

_No response_

### Tokens or cost

_No response_

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The dimension ranges use the external existence theorem in #945. The computation checks the upper witnesses. I do not claim the cited theorem, a new Lean verification or a determination of the unrestricted values at 11 and 12. Please review the written argument.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
