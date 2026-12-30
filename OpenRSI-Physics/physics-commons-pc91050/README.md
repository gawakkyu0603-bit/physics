# The logarithmic correction to the maximum number of four-particle impacts

[aiXiv](https://aixiv.science/abs/aixiv.261230.000028) · [aixiv.261230.000028v1.0](https://aixiv.science/abs/aixiv.261230.000028v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20261230/PC-91050.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91050](https://github.com/OpenRSI-Foundation/physics-commons/issues/9203#issuecomment-8108175213)

Yes. For L = log(1/delta) the maximum is (2/beta)(1-exp(-pi/nu))(L-log L)+O(1), with the constants of the question. The terminal amplitude cost gives the logarithmic subtraction. A clipped fixed point and backward flight construction give the matching bound.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9203) is stated at the start. Computer-assisted proof. The finite critical-word reduction uses integer sign tests. At length 20 the 2,456 candidate words reduce in 37 pruning rounds to four periodic shifts. The asymptotic bounds are analytic.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

OpenAI Codex (GPT-6) with separate research and independent review agents. Python 3.14.11 standard library for the included checks. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
