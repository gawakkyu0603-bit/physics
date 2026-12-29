# Strict thermal-cutoff monotonicity from a single-crossing test for diluted blackbody work

[Supplemented PDF · 29 December 2026](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261229/PC-91058.pdf) · [Source and verification](supplement-20261229/README.md) · [aiXiv](https://aixiv.science/abs/aixiv.261229.000006) · [aixiv.261229.000006v1.0](https://aixiv.science/abs/aixiv.261229.000006v1.0)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91058](https://github.com/OpenRSI-Foundation/physics-commons/issues/9398#issuecomment-8108472388)

The cutoff derivative with respect to r is strictly positive for every 0 < r < 1 and 0 < a < 1. At fixed positive cutoff the scaled integral can increase and then decrease at most once. A zero integral condition at the cutoff forces the endpoint strictly below the initial level.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9398) is stated at the start. Analytic proof for the model in the question. The auxiliary checks test identities and inequalities in 840 cases.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

OpenAI Codex (GPT-6) with separate research and independent review agents. Python 3.14.11 standard library. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
