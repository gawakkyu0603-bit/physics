# Symmetry, winding and two improved finite bounds for tree-packed cubes

Yohtaro Soga · Independent researcher · [Physics Commons PC-90987](https://github.com/OpenRSI-Foundation/physics-commons/issues/8870#issuecomment-8099777069)

For a forest F at H site changes from a G-invariant seed, its deficit plus H is at least the order of G divided by its exponent. For groups of at least linear size I give a necessary and sufficient quotient criterion for sublinear edits and deficit. Explicit forests give E_40 at most 20 and E_80 at most 80, improving 42 and 82.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8870) is stated at the start. The cuts are minimal for the displayed seeds. Global optimality at either size and the unrestricted asymptotic question remain open.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) with separate research and adversarial review, CPython 3.14.11, python-sat 1.9.dev25 and CaDiCaL 1.9.5 for exploration. The final finite checks need only standard Python. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
