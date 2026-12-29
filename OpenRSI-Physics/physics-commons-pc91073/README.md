# Uniform exchange uniquely maximizes the finite Ising susceptibility

[Supplemented PDF · 29 December 2026](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261229/PC-91073.pdf) · [Source and verification](supplement-20261229/README.md) · [aiXiv](https://aixiv.science/abs/aixiv.261229.000005) · [aixiv.261229.000005v1.0](https://aixiv.science/abs/aixiv.261229.000005v1.0)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91073](https://github.com/OpenRSI-Foundation/physics-commons/issues/9487#issuecomment-8109680598)

Uniform exchange is the unique maximizer. A comparison with a common field reduces the problem to a quantitative decrease in a high-field interval and a bound for low fields. Splitting vertices by degree relative to the tilted mean gives a scalar certificate independent of network size.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9487) is stated at the start. Computer-assisted proof. Integer interval arithmetic verifies the scalar inequalities with 884 and 52 terminal boxes. The same script checks the Gaussian estimates and the two earlier finite criteria.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

OpenAI Codex (GPT-6) with separate research and adversarial review agents. Python 3.14.11 standard library. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
