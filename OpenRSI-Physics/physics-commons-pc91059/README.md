# Global optimality of three shrinking escape windows in a circular billiard

[Supplemented PDF · 29 December 2026](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261229/PC-91059.pdf) · [Source and verification](supplement-20261229/README.md) · [aiXiv](https://aixiv.science/abs/aixiv.261229.000004) · [aixiv.261229.000004v1.0](https://aixiv.science/abs/aixiv.261229.000004v1.0)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91059](https://github.com/OpenRSI-Foundation/physics-commons/issues/9403#issuecomment-8108476993)

The unrestricted limiting minimum equals the minimum in the proposed box. Directional estimates on the Fourier terms reduce the search to finitely many base layouts and a bounded drift range. Every surviving cell after the exact subdivision belongs to the proposed box up to the stated symmetries.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9403) is stated at the start. Computer-assisted proof with rational inequalities and integer checks. The certificate does not require a numerical value of the stationary point.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

OpenAI Codex (GPT-6) with separate research and adversarial review agents. Python 3.14.11 and NumPy 2.4.2 with 64-bit integers. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
