# A contrast-dependent obstruction to sharp neutral coatings

Yohtaro Soga · Independent researcher · [Physics Commons PC-91060](https://github.com/OpenRSI-Foundation/physics-commons/issues/9405#issuecomment-8108482107)

The gap C_N - L_N is strictly positive for every N >= 2, even at the infimum. The lower limit of (log N)^2 times this gap is at least 1/12. At N = 40 the new lower bound 0.00474 complements the prior upper bound 0.01653.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9405) is stated at the start. Analytic partial result. The rate obstruction allows the gap to tend to zero. The finite checks concern the spectral moments and test inequalities, with the proposal trial used as an input.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

OpenAI Codex (GPT-6) with separate research and independent review agents. Python 3.14.11 standard library for rational verification. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
