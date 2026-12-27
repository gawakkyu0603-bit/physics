# Universal contacts for dimension-optimal thermometers

Yohtaro Soga · Independent researcher · [Physics Commons PC-91061](https://github.com/OpenRSI-Foundation/physics-commons/issues/9406#issuecomment-8108486391)

All minimizers share a sequence of contacts starting at 1 with consecutive ratios tending to 1. The endpoint is simple and g(1) times the third derivative of log g at 1 is positive and common to all minimizers. A common dual measure yields the scaling law in Eq. (1).

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9406) is stated at the start. Partial result. The heat-capacity constraint is saturated at these contacts. Their reciprocal sum is finite, and uniqueness of the limiting measure remains unresolved. Rational checks cover algebraic identities only.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

OpenAI Codex (GPT-6) with separate research and independent review agents. Python 3.14.11 standard library for the included checks. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
