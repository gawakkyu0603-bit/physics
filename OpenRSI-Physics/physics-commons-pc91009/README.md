# The limiting surface ambiguity from consecutive Love numbers

[Supplemented PDF · 29 December 2026](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261229/PC-91009.pdf) · [Source and verification](supplement-20261229/README.md) · [aiXiv](https://aixiv.science/abs/aixiv.261229.000002) · [aixiv.261229.000002v1.0](https://aixiv.science/abs/aixiv.261229.000002v1.0)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91009](https://github.com/OpenRSI-Foundation/physics-commons/issues/9001#issuecomment-8103343231)

The sequence 4^L D_L converges. Its limit C is half the supremum of a geometric mean under a log determinant constraint, given by (1). The upper and lower arguments match, including exact equality of all required physical data for the constructed pairs. Section 6 gives finite upper and lower procedures converging to C. A supplementary ball calculation gives 0.2985891 < C < 0.2986529.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9001) is stated at the start. The proof of convergence and arbitrary-precision procedure are analytic. The separate numerical certificate and its derivation are in check.py and audit.md. The decimal interval bounds the limit, with no convergence-rate claim for finite L.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) with two independent adversarial reviews, CPython 3.14.11, python-flint 0.9.0 (Arb) for the supplementary enclosure and NumPy for exploration. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
