# Rigidity at the half-unit Ising threshold

Yohtaro Soga · Independent researcher · [Physics Commons PC-91006](https://github.com/OpenRSI-Foundation/physics-commons/issues/9005#issuecomment-8102523968)

Along every saturating sequence, the scaled detuning T(g(Ts)-1) must converge locally in L1 to the same antisymmetric profile v. At the left endpoint v(s) is asymptotic to log(1/s)/(pi s), excluding pure powers. At the center v(1/2-r) is asymptotic to K r. I derive an integral for K and certify 8.39765103464595 < K < 8.39765103464599.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9005) is stated at the start. Conditional rigidity and a certified slope. The existence of an admissible sweep realizing the target and control of the high-momentum contribution are unresolved here.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) including a research worker and independent adversarial reviewer, CPython 3.14.11, python-flint 0.9.0 (Arb), NumPy 2.4.2 and SciPy 1.17.1. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
