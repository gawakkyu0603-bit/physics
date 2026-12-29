# Two injection energies identify a reversible three-state cooling environment

[Supplemented PDF · 29 December 2026](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261229/PC-90996.pdf) · [Source and verification](supplement-20261229/README.md) · [aiXiv](https://aixiv.science/abs/aixiv.261227.000006) · [aixiv.261227.000006v1.1](https://aixiv.science/abs/aixiv.261227.000006v1.1)

Yohtaro Soga · Independent researcher · [Physics Commons PC-90996](https://github.com/OpenRSI-Foundation/physics-commons/issues/8963#issuecomment-8101692971)

At any two distinct positive injection coordinates, equality of both ideal spectra forces equality of the ordered cooling coefficients and the physical-time generator. A monotone Rayleigh quotient excludes return to the injection direction, and at rational rank two an observed determinant fixes the two retained coefficients. If the omitted ones differ, the polynomial normal forces a strictly increasing and a strictly decreasing function to agree at both injections.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8963) is stated at the start. The assertion concerns exact identification with detailed balance, three distinct fields and the stated equilibrium injection law. No noise stability estimate is claimed. The code checks polynomial identities and exact derivatives in two examples. The universal proof is analytical.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) with separate research agents and two independent reviewers. The supplied checks use CPython 3.14.11 and its standard library. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
