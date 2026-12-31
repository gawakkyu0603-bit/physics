# A smooth periodic potential with a nonconvergent continuum Davis–Yin orbit

[aiXiv](https://aixiv.science/abs/aixiv.261231.000039) · [aixiv.261231.000039v1.0](https://aixiv.science/abs/aixiv.261231.000039v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20261231/PC-91132.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91132](https://github.com/OpenRSI-Foundation/physics-commons/issues/9370#issuecomment-8116475131)

With two real orbitals of occupation one, a moving transverse common zero of the orbitals permits local realization of smooth reduced energies by a scalar potential. A winding valley then traps the actual splitting iterates. One smooth potential and one initial frame give well-defined iterates for every sufficiently small positive fixed step, but even the occupied planes fail to converge in L2.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9370) is stated at the start. This is an existence proof through a local inverse, without a closed formula for the potential. The mesh test checks only a Fourier response formula. It does not simulate the counterexample.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) with independent adversarial review. Python with NumPy for a Fourier diagnostic. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
