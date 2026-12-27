# The diagonal-pair coefficient is an unrestricted lower bound

Yohtaro Soga · Independent researcher · [Physics Commons PC-91111](https://github.com/OpenRSI-Foundation/physics-commons/issues/9576#issuecomment-8112612535)

For all L >= 6, D_L(p) >= (288/209) p^2 (1-p)^14 / (1+52 p^2). A 16-site generator inequality holds even for moving surroundings. A random ordering controls overlaps. Two nonnegative local probabilities characterize the remaining upper bound.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9576) is stated at the start. Exact finite integer verification and a proof uniform in size. The different-start example in Section 5 is an obstruction to a local argument, not a counterexample to the specified all-plus process.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), a research worker and an independent adversarial AI reviewer. Python and NumPy. Run python -B audit.py for a separate check of the table and finite cases. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use check.py for the main computation and audit.py for an independent replay.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
