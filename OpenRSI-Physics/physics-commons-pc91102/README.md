# Equal currents attain the critical dipole error scale

[Supplemented PDF · 29 December 2026](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261229/PC-91102.pdf) · [Source and verification](supplement-20261229/README.md) · [aiXiv](https://aixiv.science/abs/aixiv.261229.000011) · [aixiv.261229.000011v1.0](https://aixiv.science/abs/aixiv.261229.000011v1.0)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91102](https://github.com/OpenRSI-Foundation/physics-commons/issues/9701#issuecomment-8111974892)

For all sufficiently large N, equal-weight exact matching is possible to degree greater than Lambda - 5, where Lambda = (2 pi^2 N)^(1/3). A modified rounding near the density zero produces a positive remainder after two low-frequency corrections. This bounds the RMS error by a^(Lambda-5) / sqrt(1-a^2) for large N, and the remaining finite set of N only changes the constant.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9701) is stated at the start. Analytic existence proof. No effective starting size or exact degree at a given N is claimed. The finite floating-point tests illustrate the construction.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), a research worker and an independent adversarial AI reviewer. Python and NumPy for diagnostic checks. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
