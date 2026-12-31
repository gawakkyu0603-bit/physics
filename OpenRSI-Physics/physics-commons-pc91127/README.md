# Sharp resolution of the primordial oscillation from noisy Wilson coefficients

[aiXiv](https://aixiv.science/abs/aixiv.261231.000037) · [aixiv.261231.000037v1.0](https://aixiv.science/abs/aixiv.261231.000037v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20261231/PC-91127.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91127](https://github.com/OpenRSI-Foundation/physics-commons/issues/9794#issuecomment-8114469685)

The limit is 2Y/sinh(pi Y), where Y > 1 is specified by equations (1) and (2) of the proof. It lies strictly between 0.08459146592637892455 and 0.08459146592637892456. Simultaneous control of polynomial growth on the interval, on the circle and at infinity gives the sharp transition. The formula extends to tolerances exp(-tau N) for 0 < tau < log(3+sqrt(8)).

**Revision of 28 December 2026.** The Physics Commons review of the proposal also gives the lower bound near 0.08459. The matching upper bound proves convergence to that value. See [the review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9794#issuecomment-8115694972) and the [source chronology](log.md#source-clarification-28-december-2026).

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9794) is stated at the start. Only the observable in the question is addressed. The analytic proof establishes the limit. The rational check encloses its value and does not require any finite-size extrapolation.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), a research worker and an independent adversarial AI reviewer. Python standard library for the rational certificate. See log.md for exploratory tools and references. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
