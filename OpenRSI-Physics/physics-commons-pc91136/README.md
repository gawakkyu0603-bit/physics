# A Liouville tank with a power bound for every local source

[Read the paper](https://gawakkyu0603-bit.github.io/physics/downloads/links-20261231/PC-91136.pdf) · [Sharper estimate](https://github.com/gawakkyu0603-bit/physics/blob/dc3976a83238a4a8ff7b3c340256e7d27266611c/OpenRSI-Physics/physics-commons-pc91136/stronger.md) · [Source and checksums](links-20261231/README.md)

[aiXiv](https://aixiv.science/abs/aixiv.261231.000040) · [aixiv.261231.000040v1.0](https://aixiv.science/abs/aixiv.261231.000040v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20261231/PC-91136.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91136](https://github.com/OpenRSI-Foundation/physics-commons/issues/10028#issuecomment-8116985920)

No. For each prescribed driving frequency there exists a smooth strictly convex tank of positive curvature with Liouville rotation for which every smooth compactly supported source has upper exponent at most 4/5. One-sided approximations by reversible maps control odd averages near a reflection orbit. A trace estimate and a spectral split give a standalone exponent bound of 40/41. The supplement imposes a stronger denominator condition in the construction and proves the 4/5 bound with a logarithmic factor of power 6/5.

Read [the proof](solution.md) and the [sharper estimate](stronger.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10028) is stated at the start. The upper exponent need not be sharp. This estimate permits unbounded response, consistent with the prior result. The finite checks illustrate identities and do not certify the infinite construction.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) with independent adversarial reviews. Python standard library for finite diagnostics. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
