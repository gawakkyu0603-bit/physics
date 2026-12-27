# Spatial fluctuations and critical energy for first-contact charging

Yohtaro Soga · Independent researcher · [Physics Commons PC-91137](https://github.com/OpenRSI-Foundation/physics-commons/issues/10034#issuecomment-8117157980)

On a bounded time interval the leading centered vacant-area field converges to the negative of a Gaussian field. After local compensation the second-order field converges to half its Wick square plus independent spatial white noise on the lens clock. The proof gives sharp Sobolev thresholds. At the critical exponent -1/2 for the first field I identify the additional deterministic term in the two-time inner products and prove non-tightness.

Read [the introductory argument](solution.md) and [the spatial theorem](extension.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10034) is stated at the start. The new claim concerns the spatial extension. No priority is claimed for the original joint path limit. The finite checks are diagnostics for identities used in the proof.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py
python -B spatial.py

Codex (GPT-6) with independent adversarial review of both arguments. Python standard library for the supplied checks. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Run both check.py and spatial.py. See log.md for the comparison with #10628.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
