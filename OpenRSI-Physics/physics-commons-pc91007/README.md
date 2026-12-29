# Rigidity of diffusing rotors with cubic memory

[Supplemented PDF · 29 December 2026](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261229/PC-91007.pdf) · [Source and verification](supplement-20261229/README.md) · [aiXiv](https://aixiv.science/abs/aixiv.261227.000011) · [aixiv.261227.000011v1.1](https://aixiv.science/abs/aixiv.261227.000011v1.1)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91007](https://github.com/OpenRSI-Foundation/physics-commons/issues/9008#issuecomment-8102533399)

Every bounded complete trajectory has u = 1 and A = 0. I combine the first moment, entropy and a quadratic moment correction in a monotone functional. Two spatial estimates control its derivative even when the first harmonics of u and its cube point in opposite directions. Sequences with vanishing derivative at both ends of the time axis force the functional to be constant.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9008) is stated at the start. Computer-assisted proof. The only finite certificate compares two scalar affine functions using exact rational arithmetic on 1,831 closed boxes. There is no mode cutoff or discretization of trajectories.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) with independent adversarial review, CPython 3.14.11, NumPy and SciPy for exploratory tests. The certificate needs only the Python standard library. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
