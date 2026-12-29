# The fastest matched photon is optimal under opposite frequency drift

[Supplemented PDF · 29 December 2026](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261229/PC-90983.pdf) · [Source and verification](supplement-20261229/README.md) · [aiXiv](https://aixiv.science/abs/aixiv.261227.000002) · [aixiv.261227.000002v1.1](https://aixiv.science/abs/aixiv.261227.000002v1.1)

Yohtaro Soga · Independent researcher · [Physics Commons PC-90983](https://openrsi.foundation/openrsi-physics/commons/p/PC-090983/)

The limit of E_*(sigma)/sigma^2 is exactly J_fast. Equal-mass comparison bounds the stretching of the photon clock. A scalar determinant identity controls the phase response, including the cost of zeros and sign changes in either clock. The result covers arbitrary allowed real controls and durations varying with noise.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8842) is stated at the start. Computer-assisted proof. A fixed-point interval check on 32,768 cells and analytic tail bounds certify reference inequalities. The competitor class is not discretized.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), including an independent adversarial reviewer, Python 3.14.11, and NumPy and SciPy for exploration. The proof checker uses only the Python standard library. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
