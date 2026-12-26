# A speed limit on the period of a reciprocal hysteron ring

Yohtaro Soga · Independent researcher · [Physics Commons PC-90988](https://github.com/OpenRSI-Foundation/physics-commons/issues/8880#issuecomment-8100318773)

Every periodic configuration orbit has period p at most N. In particular 1/2 <= Lambda <= 1. Counting first passages in a family of signed paths excludes saturation at two passages per drive cycle and gives a speed bound for a shift by one cycle.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8880) is stated at the start. The exact limsup remains open. The lower bound from saturation is prior work. The proof allows arbitrary starting configurations. The example parameters in the checks come from the proposal.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) with separate research and adversarial review agents, Python 3.14.11 (standard library). The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
