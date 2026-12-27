# A finite height reduction and a three-dimensional exclusion for two string dampers

Yohtaro Soga · Independent researcher · [Physics Commons PC-91021](https://github.com/OpenRSI-Foundation/physics-commons/issues/8965#issuecomment-8106028577)

For x = z = 0.3395, y = 0.321 and A = 0.298, the open sublevel at 3.79488 times the open interval (-1,1) has critical determinant strictly greater than one. This excludes every three-dimensional slab lattice for that design. A general finite height lemma and two different convex subsets reduce the test to a certified subdivision through denominator 20.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8965) is stated at the start. This settles the obstruction example at the stated level only. The global comparison over all designs is open.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) with independent adversarial review. Python with python-flint, NumPy and Numba. Assertions must be enabled. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
