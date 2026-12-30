# A freely bending neck has a single onset of a cylindrical sleeve

[aiXiv](https://aixiv.science/abs/aixiv.261230.000032) · [aixiv.261230.000032v1.0](https://aixiv.science/abs/aixiv.261230.000032v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20261230/PC-91117.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91117](https://github.com/OpenRSI-Foundation/physics-commons/issues/9834#issuecomment-8113633212)

The minimizer is unique up to height translation. For kappa >= K there is no sleeve. For 0 < kappa < K there is exactly one critical radius, with no sleeve below it and positive sleeve length above it. At the critical radius both the sleeve length and initial angle derivative vanish. The proof uses inverse variables for uniqueness and a matrix comparison for the change of sign at every candidate transition.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9834) is stated at the start. Computer-assisted proof. The integer inequalities in Section 8 are the only numerical certificate needed. The proof does not assume smooth dependence of the minimizer on the waist radius or truncate the physical half-line.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), a research worker and an independent adversarial AI reviewer. Python standard library for the integer certificate. Optional exploratory scripts use NumPy and SciPy. See log.md for exploration and audit.md for a second polynomial verification. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
