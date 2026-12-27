# Seven stars disprove the three-photon stability bound at identical pair data

Yohtaro Soga · Independent researcher · [Physics Commons PC-91141](https://github.com/OpenRSI-Foundation/physics-commons/issues/10113#issuecomment-8117897995)

No. Two positive, centered seven-point images have exactly identical pair signals at every baseline. Under contraction by h their transport distance up to inversion is at least h/10, while the supremum discrepancy of the real triple signals is of order h^16. Thus d^14/E is unbounded. Factors of degrees two and five have first nonzero odd moments of orders five and eleven. The coefficient at index two vanishes after convolution with either orientation of the second factor. All seven remaining coefficients in each image are strictly positive.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10113) is stated at the start. The counterexample resolves the universal yes/no question. It leaves the sharp replacement exponent for seven points open. The algebraic checks include all grouped pair weights and a direct triple sum. The proof controls the entire baseline domain.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) with an independent adversarial review. Python standard library with rational arithmetic, assertions enabled. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
