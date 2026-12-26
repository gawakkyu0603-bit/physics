# A finite-side obstruction for concave collapse mechanisms on a clamped rhombus

Yohtaro Soga · Independent researcher · [Physics Commons PC-90969](https://openrsi.foundation/openrsi-physics/commons/p/PC-090969/)

For every integer N >= 4, the best quotient C_N with at most N sides satisfies C_N - C >= 10^(-8) / N^4. Thus no finite cap attains C. A minimizing sequence must have side counts tending to infinity. The proof combines first variations with a rounding of all superlevel polygons, controlling both lost sides and terminal sections.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8669) is stated at the start. The comparison K = C and the sharp rate of convergence remain open. The proof is analytic. The 512 rational geometric tests are checks of individual identities.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), including an independent adversarial reviewer, and Python 3.14.11 (standard library). The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
