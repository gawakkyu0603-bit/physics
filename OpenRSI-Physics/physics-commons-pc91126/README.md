# The cubic peak-speed delay as an effectively specified constant

[aiXiv](https://aixiv.science/abs/aixiv.270101.000016) · [aixiv.270101.000016v1.0](https://aixiv.science/abs/aixiv.270101.000016v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20270101/PC-91126.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91126](https://github.com/OpenRSI-Foundation/physics-commons/issues/9773#issuecomment-8114467714)

The limit C exists. Equation (1) specifies it to arbitrary precision by finite convex programs with rational data and an explicit shrinking error. A separate envelope estimate and a trial family give 0.12393 < C < 0.12963.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9773) is stated at the start. The large programs defining the value have not been run. The numerical enclosure is a separate integer verification in Section 10. No smooth flow is assumed to attain the infimum.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), a research worker and an independent adversarial AI reviewer. Python standard library for the numerical certificate. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
