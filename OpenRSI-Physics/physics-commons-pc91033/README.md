# The additive Brownian pursuit exponent as a Poisson boundary energy

[Supplemented PDF · 29 December 2026](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261229/PC-91033.pdf) · [Source and verification](supplement-20261229/README.md) · [aiXiv](https://aixiv.science/abs/aixiv.261229.000007) · [aixiv.261229.000007v1.0](https://aixiv.science/abs/aixiv.261229.000007v1.0)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91033](https://github.com/OpenRSI-Foundation/physics-commons/issues/9206#issuecomment-8106485777)

The excess converges to one quarter of the infimum in (1) over functions on a single Poisson process with intensity exp(-u) du. The energy charges time slope mismatch and the motion of individual points. Section 7 gives stricter analytic lower and upper bounds, approximately 0.25707505 and 0.31832832.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9206) is stated at the start. The characterization fixes the constant independently of the original sequence. The decimals approximate bounds. They do not evaluate the infimum.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

OpenAI Codex (GPT-6) with two independent review agents. Python 3.14.11 standard library for exact identity tests and numerical diagnostics. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
