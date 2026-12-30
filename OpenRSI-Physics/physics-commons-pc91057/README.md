# Eventual uniqueness of a saturated stellar core at fixed inertia

[aiXiv](https://aixiv.science/abs/aixiv.261230.000025) · [aixiv.261230.000025v1.0](https://aixiv.science/abs/aixiv.261230.000025v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20261230/PC-91057.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91057](https://github.com/OpenRSI-Foundation/physics-commons/issues/9386#issuecomment-8108204472)

Yes. For each fixed 0 < p < 1 and all sufficiently large finite C, the two-layer profile in the question uniquely minimizes the squared radial frequency up to null sets. A median flux estimate determines the cap multiplier, and strict local increase of the reduced contact function rules out even arbitrarily close splitting.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9386) is stated at the start. Analytic proof. No uniform or numerical threshold in C is claimed. The rational tests check auxiliary identities only.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

OpenAI Codex (GPT-6) with separate research and independent review agents. Python 3.14.11 standard library for the included checks. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
