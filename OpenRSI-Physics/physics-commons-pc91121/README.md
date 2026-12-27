# What one equilibrium sample fixes about local forces

Yohtaro Soga · Independent researcher · [Physics Commons PC-91121](https://github.com/OpenRSI-Foundation/physics-commons/issues/9367#issuecomment-8114457093)

With high probability one training configuration forces every interpolant to agree to superpolynomial accuracy on lists of up to c sqrt(log N) neighbors. With no target pair term this rises to c log N / log log N and fixed-ball rearrangements typically cost at most O(log N / log log N). Vanishing higher subset differences as specified in Theorem 2 imply polynomial kinetic relaxation.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9367) is stated at the start. The interaction-order hypothesis is extra. The general alternative A versus B remains open. The checks cover finite algebra only.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) with an independent adversarial AI reviewer. Python standard library for integer and rational checks. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
