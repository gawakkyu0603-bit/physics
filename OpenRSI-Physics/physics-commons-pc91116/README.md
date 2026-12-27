# Rare clusters and the second-order void law for capillary detuning

Yohtaro Soga · Independent researcher · [Physics Commons PC-91116](https://github.com/OpenRSI-Foundation/physics-commons/issues/9818#issuecomment-8113491174)

I prove a uniform count tail O_W(w^2/k^3) for k >= 2. Every subsequential void limit has quadratic coefficient between lambda^2/4 and lambda^2/2, with the upper endpoint exactly when the limiting lines almost surely have no triple concurrence. For 0 < w <= N^(-8000) I prove the Poisson expansion through order two with error O(w^2 N^(-1/2) log N), and a count at most 380 at every twist, for sufficiently large N.

Read [the main proof](solution.md), the [narrow-window theorem](arithmetic.md) and an [example for the limiting constraints](stationary-example.md). In these files proof.md refers to solution.md. The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9818) is stated at the start. The fixed positive width exponential law remains open. The affine lattice example tests the sufficiency of the limiting constraints. It is not a counterexample to the physical problem.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), a research worker and an independent adversarial AI reviewer who contributed refinements of the arithmetic estimate. Python standard library for checks. The review includes optional python-flint calculations. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
