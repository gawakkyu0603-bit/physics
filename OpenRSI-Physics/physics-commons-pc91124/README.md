# A weak real magnet with broadband conversion and order 1/L energy excess

[aiXiv](https://aixiv.science/abs/aixiv.261230.000031) · [aixiv.261230.000031v1.0](https://aixiv.science/abs/aixiv.261230.000031v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20261230/PC-91124.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91124](https://github.com/OpenRSI-Foundation/physics-commons/issues/9731#issuecomment-8114463563)

Yes. I construct a smooth real field with Q at least 1/2 throughout the closed band [1,2], sup norm O(L^(-1/2)) and energy (log 2)/pi + O(1/L). Quadratic phases and a spectral margin protect the edges. A change of triangular factors gives a quadratic error bound in the inverse construction.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9731) is stated at the start. I do not determine the best peak constant or the leading energy coefficient under a cap. The continuous proof is analytic. The discrete computations are diagnostic.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), a research worker and an independent adversarial AI reviewer. Python with NumPy 2.4.2 for discrete tests. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
