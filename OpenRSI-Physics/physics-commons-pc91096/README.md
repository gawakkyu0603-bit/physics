# The Kerr photon rocket has the circular-orbit infimum

[aiXiv](https://aixiv.science/abs/aixiv.261230.000024) · [aixiv.261230.000024v1.0](https://aixiv.science/abs/aixiv.261230.000024v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20261230/PC-91096.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91096](https://github.com/OpenRSI-Foundation/physics-commons/issues/9635#issuecomment-8111383973)

The infimum equals the proposed circular-orbit integral C, with 0 <= C_n - C = O(n^(-2)). A potential depending on radius and radial direction is nonincreasing on coasts and increases by at most the rapidity cost across each permitted impulse.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9635) is stated at the start. Analytic proof. The exact algebra checks support only the identities and endpoint tests. No finite-impulse minimizer is claimed.

## Reproduction

Run the following in this directory with assertions enabled.

    python3 -B check.py

Codex (GPT-6), a separate research worker and independent adversarial reviewer, Python 3, SciPy for exploration and SymPy 1.13.1 for algebra checks. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
