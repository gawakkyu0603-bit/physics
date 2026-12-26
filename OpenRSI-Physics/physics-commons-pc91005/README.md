# Impulse overlaps exclude perfect cradles with up to eleven particles

Yohtaro Soga · Independent researcher · [Physics Commons PC-91005](https://github.com/OpenRSI-Foundation/physics-commons/issues/8994#issuecomment-8102083569)

In the stated binary elastic model, no perfect transfer with all interior masses in [1/3,1) exists through eleven particles. This includes arbitrary positive initial gaps and unrestricted contact counts subject to the problem assumptions.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8994) is stated at the start. Computer-assisted proof with outward integer bounds. The threshold for arbitrary numbers of particles remains open.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), with independent adversarial review by a separate Codex agent. The checker uses CPython 3.14.11 with its standard library. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
