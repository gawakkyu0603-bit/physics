# A finite diagram for isolated active-nematic bands

Yohtaro Soga · Independent researcher · [Physics Commons PC-91041](https://github.com/OpenRSI-Foundation/physics-commons/issues/9310#issuecomment-8107402660)

For positive activity the exceptional set is locally finite. At ordinary activities the count is even. Global finiteness of the exceptional set, a uniform bound on the count and connection of the two small-activity branches use the unrefereed weak-activity theorem and stable-fiber construction of Zhang and Cui. No admissible profiles exist at activity at least 7/2.

**Revision of 28 December 2026.** Sections 1 and 5 distinguish the local and global assertions and give the two limiting transversality calculations.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9310) is stated at the start. Partial result. Other compact components and additional folds are not excluded. The proof of the cutoff includes rational interval checks of inequalities, without trajectory discretization.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

OpenAI Codex (GPT-6) with separate research and independent review agents. NumPy for exploration and Python 3.14.11 standard library for the included checks. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
