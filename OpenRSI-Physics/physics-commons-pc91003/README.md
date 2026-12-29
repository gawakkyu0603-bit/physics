# The exact Heawood–Pappus pressure crossing in cubic networks

[Supplemented PDF · 29 December 2026](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261229/PC-91003.pdf) · [Source and verification](supplement-20261229/README.md) · [aiXiv](https://aixiv.science/abs/aixiv.261227.000008) · [aixiv.261227.000008v1.1](https://aixiv.science/abs/aixiv.261227.000008v1.1)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91003](https://github.com/OpenRSI-Foundation/physics-commons/issues/8979#issuecomment-8102065673)

The maximum of 2P(mu) - mu is H throughout [0, mu_*]. Heawood and Pappus are the only connected maximizers at the crossing. Every other connected graph has a score deficit of at least 1/1350000 there. Pappus alone among connected graphs is optimal on the next interval of length 1/1500000.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8979) is stated at the start. Computer-assisted proof with exact scalar certificates and 496 local records. No enumeration of whole graphs or conjectured graph size cutoff is used.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) and independent adversarial review by a separate Codex agent. Exploratory linear programs used SciPy. The proof checker uses CPython 3.14.11 with its standard library. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
