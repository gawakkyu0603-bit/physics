# A threshold comparison for integrated noise in a binary Glauber ring

Yohtaro Soga · Independent researcher · [Physics Commons PC-91038](https://github.com/OpenRSI-Foundation/physics-commons/issues/9268#issuecomment-8107395214)

Balanced placement uniquely minimizes the integrated time up to rotation for every size and all admissible strengths if 2k <= n. At any composition a sufficient condition includes b <= 9/20, with b the larger hyperbolic tangent of the bond strength.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9268) is stated at the start. Analytic partial result. The strong-majority case outside the sufficient ranges remains open. The checker tests auxiliary identities in 4,064 cases and the final comparison in 3,144 of them.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

OpenAI Codex (GPT-6) with separate research and independent review agents. NumPy for exploratory tests and Python 3.14.11 standard library for the final rational checks. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
