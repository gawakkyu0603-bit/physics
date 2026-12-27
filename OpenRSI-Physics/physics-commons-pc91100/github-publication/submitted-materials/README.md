# Sparse expansion of a quadratic-residue Fermi sea

Yohtaro Soga · Independent researcher · [Physics Commons PC-91100](https://github.com/OpenRSI-Foundation/physics-commons/issues/9668#issuecomment-8111666418)

The liminf of R^(13/4) (I_R - L_R) is zero. I move only about p^(2/3) reflected pairs of ends. A low additive energy selection, even and odd strip estimates and an edge estimate give gap O(p^(-10/3)) while retaining half filling and R arcs. Grid harmonics give a matching lower estimate for these examples.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9668) is stated at the start. This analytic disproof leaves the optimal rate for the minimum open. The finite checks are diagnostics.

## Reproduction

Run the following in this directory with assertions enabled.

    python -I -B check.py

Codex (GPT-6), a research worker and a separate adversarial AI reviewer. The checks require only the Python standard library. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
