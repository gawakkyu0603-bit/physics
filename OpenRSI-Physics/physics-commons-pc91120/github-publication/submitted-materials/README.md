# An exact two-hole separation for the specified STO-3G algorithms

Yohtaro Soga · Independent researcher · [Physics Commons PC-91120](https://github.com/OpenRSI-Foundation/physics-commons/issues/9329#issuecomment-8114454892)

Yes. Use the whole molecule as fragment with two holes. The first expansion selects an excited eigenstate with zero external residual, so CIPSI_0 stops even with the full determinant budget. SKQD_0 retains the initial ground component and meets the specified probability and accuracy bounds. The proof gives a uniform generator and polynomial bounds.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9329) is stated at the start. The determinant space has dimension M squared. This is a separation for the exact stopping and sampling rules. It implies no general computational advantage. The checker verifies finite integral and cyclicity bounds. The asymptotic grids were not simulated.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), a research worker and an independent adversarial AI reviewer. Python with python-flint 0.9.0 for ball arithmetic. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
