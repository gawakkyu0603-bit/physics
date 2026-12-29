# Uniqueness of the optimal thin scattering screens by spectral interpolation

[Supplemented PDF · 29 December 2026](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261229/PC-91036.pdf) · [Source and verification](supplement-20261229/README.md) · [aiXiv](https://aixiv.science/abs/aixiv.261229.000009) · [aixiv.261229.000009v1.0](https://aixiv.science/abs/aixiv.261229.000009v1.0)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91036](https://github.com/OpenRSI-Foundation/physics-commons/issues/9244#issuecomment-8106844830)

There is exactly one maximizing measure. For a prescribed simple spectrum of trace one I find the minimum required span and prove uniqueness at that span up to translation. The exponential of the minimum span is convex on the ordered trace-one chamber. The half-maximum determinant then selects a unique spectrum, and the allowed span must bind.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9244) is stated at the start. Analytic proof. The finite exact tests check identities and examples, including nonminimal realizations. No continuum relaxation of the site cap is used.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

OpenAI Codex (GPT-6), with separate research and adversarial review agents. Python 3.14.11 standard library for exact checks. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
