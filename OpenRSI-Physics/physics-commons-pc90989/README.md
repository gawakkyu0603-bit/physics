# A free-length comparison for a closed elastic wire in a disk

Yohtaro Soga · Independent researcher · [Physics Commons PC-90989](https://github.com/OpenRSI-Foundation/physics-commons/issues/8885#issuecomment-8100326954)

Yes. For every n >= 1 and 0 <= d <= 2 pi, e_n(d) >= min{e_1(d), 4 pi - 2d}. Consequently the proposed limit holds, and if e_1(d) <= 4 pi - 2d then equality e_n(d) = e_1(d) already holds at every n.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8885) is stated at the start. The proof minimizes a penalized free-length arc subject to a lower bound on length minus signed turn, then closes it within one turn. The shorter minimum stays implicit, as in the question. Floating-point diagnostics play no role in the proof.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) with separate research and adversarial review agents, Python 3.14.11 (standard library). The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
