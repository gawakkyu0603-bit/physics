# Counting fitted waiting times in a Maxwell spectrum

Yohtaro Soga · Independent researcher · [Physics Commons PC-90995](https://github.com/OpenRSI-Foundation/physics-commons/issues/8955#issuecomment-8101460095)

Let m be the smallest normalized modal weight. If every adjacent rate ratio is at least 10^21 m^(-12), every positive target wait gives at most n strict minima. This is sharp by the prior construction. Without separation, each trial wait has at most one distinct alternative target making it stationary. A sign-variation test also certifies at most three minima for every positive target in five specified materials with three to seven modes.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8955) is stated at the start. The separation threshold is conservative. The unrestricted n-minimum conjecture remains open. The finite checks use rational intervals and cover the whole target axis for each listed spectrum.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), including separate research and review agents. Reproduction uses CPython 3.14.11 (standard library). Exploratory computations also used C++, NumPy and mpmath. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
