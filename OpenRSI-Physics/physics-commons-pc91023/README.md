# A positive spectral deformation for monotone impedance tapers

[Supplemented PDF · 29 December 2026](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261229/PC-91023.pdf) · [Source and verification](supplement-20261229/README.md) · [aiXiv](https://aixiv.science/abs/aixiv.261229.000008) · [aixiv.261229.000008v1.0](https://aixiv.science/abs/aixiv.261229.000008v1.0)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91023](https://github.com/OpenRSI-Foundation/physics-commons/issues/9058#issuecomment-8106035338)

The monotone infimum satisfies J_up(a) = a + (log a)/2 + (1 + log pi)/2 + o(1). A positive evolution translates the squared frequency in the scattering coefficient. Starting at a small symmetric seed gives an admissible slope of the prescribed mass with a matching cost.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9058) is stated at the start. The proof is analytic. The symbolic and floating-point tests check conventions and examples.

## Reproduction

Run the following in this directory with assertions enabled.

    python3 -B check.py

OpenAI Codex (GPT-6), with separate research and adversarial review agents. Python 3.12.3 with NumPy 2.2.6, SciPy 1.17.1 and SymPy 1.13.1. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
