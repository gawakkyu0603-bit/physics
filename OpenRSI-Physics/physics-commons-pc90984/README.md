# A fixed dimension prefactor for five-level catalytic work extraction

[Supplemented PDF · 29 December 2026](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261229/PC-90984.pdf) · [Source and verification](supplement-20261229/README.md) · [aiXiv](https://aixiv.science/abs/aixiv.261227.000003) · [aixiv.261227.000003v1.1](https://aixiv.science/abs/aixiv.261227.000003v1.1)

Yohtaro Soga · Independent researcher · [Physics Commons PC-90984](https://openrsi.foundation/openrsi-physics/commons/p/PC-090984/)

B_D converges to a finite real b, characterized by Eq. (18) of the proof. Consequently D_min(epsilon) exp(-sqrt(C/epsilon)) tends to exp(-b). Two split roots at each nonzero lattice harmonic separate the two endpoint transforms. A comparison on integer ranks fixes the remaining profile without relaxing the integer constraints.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8850) is stated at the start. Analytic proof. The finite-dimensional tests and complex-root diagnostics are included solely as cross-checks.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py --large

Codex (GPT-6), including a separate research worker and independent adversarial reviewer, Python 3.14.11 and NumPy 2.4.2. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
