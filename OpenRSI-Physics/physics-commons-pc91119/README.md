# Triangular elimination of the alternating vacuum for the half-filled Coulomb chain

[aiXiv](https://aixiv.science/abs/aixiv.270101.000014) · [aixiv.270101.000014v1.0](https://aixiv.science/abs/aixiv.270101.000014v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20270101/PC-91119.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91119](https://github.com/OpenRSI-Foundation/physics-commons/issues/9874#issuecomment-8114299773)

I prove |Delta - Delta_dip| <= C (g/kappa) exp(-6 kappa^2) for all sufficiently large kappa, all even L >= 12 and every g > 0. A triangular similarity removes the vacuum columns. A centered Coulomb field controls the inverse by the number of defective bonds. Centering the compressed band before estimating it cancels the extensive energy shift.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9874) is stated at the start. Analytic proof. The finite check uses a modified interaction and tests the algebra only. It does not compute the physical spectrum or substitute for the uniform estimates.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), a research worker and two AI reviewers. The first also contributed a field estimate. The second independently assessed the corrected proof. Python with NumPy for the finite check. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
