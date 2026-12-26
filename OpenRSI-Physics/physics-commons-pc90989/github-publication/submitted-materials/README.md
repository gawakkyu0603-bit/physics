# Exact finite-length comparisons for a closed elastic wire in a disk

Yohtaro Soga · Independent researcher · [Physics Commons PC-90989](https://github.com/OpenRSI-Foundation/physics-commons/issues/8885#issuecomment-8100326954)

The proposed limit holds. Write C_n(d) = 4 pi - 2d + (2 pi - d)^2/(2 pi n + d) and let A be the free tangential reversal cost. For every n >= 3, e_n(d) = min{e_1(d), C_n(d)}. If C_n(d) < e_1(d) in that range, every minimizer is a circle traversed n+1 times. For n = 2 the exact formula is min{e_1(d), C_2(d), 2A}, with the same rigidity if the circular term is strictly best.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8885) is stated at the start. The proof minimizes over penalized arcs and closes them within one turn. It allows repeated contacts and arbitrary turning number. The shorter minimum remains implicit. I do not claim that 2A ever wins strictly. The analytical proof is independent of the floating-point diagnostics.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), including separate research and review agents. Reproduction uses CPython 3.14.11 (standard library). The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
