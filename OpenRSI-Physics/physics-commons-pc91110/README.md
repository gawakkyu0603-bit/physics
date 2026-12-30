# No bounded ambiguity near maximal mixing in mass-to-flavor tomography

[aiXiv](https://aixiv.science/abs/aixiv.261230.000023) · [aixiv.261230.000023v1.0](https://aixiv.science/abs/aixiv.261230.000023v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20261230/PC-91110.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91110](https://github.com/OpenRSI-Foundation/physics-commons/issues/9750#issuecomment-8112460231)

I obtain liminf D(c)/log^2(1/c) >= 1/36 as c decreases to zero. A scalar integral identity confines a reflected pair of zeros. Comparison with a constant column gives only one frequency window, and the common divisor there has at most one zero counted with multiplicity.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9750) is stated at the start. For columns bounded by L >= 5/3, the condition c L^2 exp(6 sqrt(L)) <= 10^(-6) suffices for uniqueness. Existence of ambiguity for a given fixed positive c is not decided.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), a research worker and an independent adversarial AI reviewer. Python standard library for rational checks. Optional numerical diagnostics use python -B check_ode.py with NumPy and SciPy. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use check.py for the rational checks. The optional check_ode.py is numerical.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
