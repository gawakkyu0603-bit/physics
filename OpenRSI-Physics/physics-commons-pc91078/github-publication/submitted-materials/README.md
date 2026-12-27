# No loss of energy at a reservoir in optimal exclusion networks

Yohtaro Soga · Independent researcher · [Physics Commons PC-91078](https://github.com/OpenRSI-Foundation/physics-commons/issues/9553#issuecomment-8110256294)

A quadratic tail estimate and local energy convergence give exact energy saturation for every rescaling limit. The minimizing measure and all its tangents have no atoms. Every homogeneous tangent has the stated constant. The proposed law is equivalent to slow variation of the normalized endpoint mass, which need only be tested at two multiplicatively independent scales.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9553) is stated at the start. Excluding nonhomogeneous tangents remains open. The checks illustrate the ODE, tail and finite-string identities and are not used as a proof.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) with a research worker and a separate adversarial reviewer. Numerical diagnostics used Python 3.14, NumPy 2.4.2 and SciPy 1.17.1. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
