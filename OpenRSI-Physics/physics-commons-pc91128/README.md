# A sharp level-set formula for the fourth-order critical-area penalty

[aiXiv](https://aixiv.science/abs/aixiv.270101.000018) · [aixiv.270101.000018v1.0](https://aixiv.science/abs/aixiv.270101.000018v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20270101/PC-91128.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91128](https://github.com/OpenRSI-Foundation/physics-commons/issues/9905#issuecomment-8114762449)

The limit exists and equals 225(M_0-M)/(8 lambda) with the scalar quadratic minimizations in equations (3) and (4). Positive rearrangement deficits give a lower bound for arbitrary moving slip levels. Weighted approximation recovers the cost by smooth area-preserving transports. Section 7 gives converging upper and lower brackets with a stopping test.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9905) is stated at the start. No optimal patch regularity is assumed. I have not computed the limit numerically. The checks only test the normalization and the local variation at individual pairs of radii.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) and two independent adversarial AI reviewers. Python with NumPy for local numerical tests and rational arithmetic for prefactors. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
