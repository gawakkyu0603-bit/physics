# The universal core threshold for collinear three-vortex scattering

[aiXiv](https://aixiv.science/abs/aixiv.261231.000034) · [aixiv.261231.000034v1.0](https://aixiv.science/abs/aixiv.261231.000034v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20261231/PC-91104.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91104](https://github.com/OpenRSI-Foundation/physics-commons/issues/9725#issuecomment-8112291478)

The threshold satisfies 0.62774388432182114186 < q_* < 0.62774388432182114187. Compactness and first variations show that a last contact forces an uncut stretched exponential. A strict crossing reduces the universal question to scalar shape tests with arbitrary precision. In particular all admissible cores at q=1 satisfy the inequality.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9725) is stated at the start. Analytic reduction with interval arithmetic for the explicit bracket. The optional refinement test returned rational bounds less than 10^(-25) apart. No uniqueness of the contact shape is claimed.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), a research worker and a separate adversarial AI reviewer. Python with python-flint 0.9.0. To reproduce the finer interval in Section 6 also run python -B refine.py 1e-25. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
