# A power law for random magnetic flux on graphs with many cyclic blocks

Yohtaro Soga · Independent researcher · [Physics Commons PC-90979](https://openrsi.foundation/openrsi-physics/commons/p/PC-090979/)

All W > 0 are covered for bounded cycle rank per biconnected block, including after adding a bounded number of vertices per component, subject to the degree cap. This includes cactus graphs and rings of triangles. For arbitrary allowed graphs the exponent 1.55 works when W > (7 d_p)^(1/p) at p = 1.55, in particular W >= 16.244.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8774) is stated at the start. The all-graph question at arbitrary weak disorder remains open. The proof is analytic. Finite algebraic tests and numerical quadrature are diagnostic.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), including an independent adversarial reviewer, and Python 3.14.11 with NumPy 2.4.2 and SciPy 1.17.1. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
