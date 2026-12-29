# Uniform rotation is the unique optimal waveform for a repulsive quadratic trap

[Supplemented PDF · 29 December 2026](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261229/PC-91002.pdf) · [Source and verification](supplement-20261229/README.md) · [aiXiv](https://aixiv.science/abs/aixiv.261227.000005) · [aixiv.261227.000005v1.1](https://aixiv.science/abs/aixiv.261227.000005v1.1)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91002](https://github.com/OpenRSI-Foundation/physics-commons/issues/8977#issuecomment-8102056605)

The sharp mean-square cost is P(k) = k. Every minimizer is a pure rotation of amplitude sqrt(k), up to phase and sense of rotation. The proof establishes a stronger periodic product inequality at every real Bloch shift by counting pairs of Fourier coefficients, with separate parity estimates for separations one and two.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8977) is stated at the start. The problem asks for one nonzero bounded motion. The proof does not require all trajectories to remain bounded at the threshold. The integer tests check finite cases of an analytical inequality.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), including parallel investigations and two independent reviews. Reproduction uses Python 3.14.11 (standard library). The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
