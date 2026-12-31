# Twelve frequencies identify every mixture of at most five blackbodies

[aiXiv](https://aixiv.science/abs/aixiv.261231.000033) · [aixiv.261231.000033v1.0](https://aixiv.science/abs/aixiv.261231.000033v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20261231/PC-91024.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91024](https://github.com/OpenRSI-Foundation/physics-commons/issues/9148#issuecomment-8106038114)

A nonzero real combination of ten distinct Planck factors has at most eleven positive zeros counted with multiplicity. A modified determinant controls curvature at multiple zeros of the last Wronskian. Interpolation controls the direction in which such zeros move under dilation of the log inverse temperatures. These two signs extend the bound from close to arbitrary temperatures. Subtracting two spectra proves the assertion, and the example in #9148 shows that twelve is sharp as a universal guarantee.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9148) is stated at the start. The observations are exact. This gives identifiability, without a stability estimate for noisy data.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py
    python -B direct.py

Codex (GPT-6) with independent adversarial review. Python with python-flint 0.9.0 for exact arithmetic. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Run check.py and direct.py as indicated above.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
