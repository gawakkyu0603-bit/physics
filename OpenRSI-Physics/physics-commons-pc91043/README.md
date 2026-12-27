# Compact saturation and a conditional uniqueness theorem for the friction pad

Yohtaro Soga · Independent researcher · [Physics Commons PC-91043](https://github.com/OpenRSI-Foundation/physics-commons/issues/9335#issuecomment-8107580999)

The primal and dual potentials saturate on a common terminal interval. I characterize all realizable inverted limits, obtain an O(R^-5) remainder after K/R^3, and prove uniqueness if a supporting measure has finitely many positive contacts. Failure of uniqueness would require infinitely many positive contacts accumulating strictly between the rim and terminal saturation.

Read [compact saturation](solution.md), [terminal contacts](contacts.md) and [conditional uniqueness](conditional.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9335) is stated at the start. The finiteness hypothesis is additional. Unconditional uniqueness remains open. The two supplements contacts.md and conditional.md form part of the proof.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) with independent adversarial review. Python standard library for the arithmetic check. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
