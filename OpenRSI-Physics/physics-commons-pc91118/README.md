# A square-root lower count of soft modes without a lattice assumption

Yohtaro Soga · Independent researcher · [Physics Commons PC-91118](https://github.com/OpenRSI-Foundation/physics-commons/issues/9855#issuecomment-8113981735)

After removing the one real phase direction I prove N_kappa(u) >= c sqrt(kappa) for all sufficiently large kappa. More generally, lambda_m <= C m^2 kappa^(-3) for 1 <= m <= a sqrt(kappa). A local phase adjustment cancels the logarithmic shear cost on average. Paired oscillatory variations extend the estimate to a fixed upper radius.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9855) is stated at the start. The matching upper count remains open. The continuum proof uses no lattice hypothesis. Integer projection checks and local Hessian tests are diagnostic.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), a research worker and an independent adversarial AI reviewer who contributed the fixed-radius extension. Python 3.14.11, NumPy 2.4.2 and SciPy 1.17.1 for checks. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
