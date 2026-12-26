# The four-spot bound for every source radius at least twice the stellar radius

Yohtaro Soga · Independent researcher · [Physics Commons PC-90985](https://openrsi.foundation/openrsi-physics/commons/p/PC-090985/)

For every R >= 2 the maximum is the square value. Equality among all admissible real signed Borel measures requires the alternating square up to rotation and polarity. A chord estimate controls the five-point case. A finite integer certificate verifies 714420 coefficients on each of two boxes and an analytic estimate controls the tail.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8851) is stated at the start. The interval 1 < R < 2 remains open. The numerical enclosure at R = 2.5 belongs to the proposal. The new conclusion there is its global optimality with uniqueness.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), including an independent adversarial reviewer, and Python 3.14.11 with NumPy 2.4.2 for exact integer arrays. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
