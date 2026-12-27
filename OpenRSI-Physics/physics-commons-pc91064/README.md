# One locally regular profile suffices for logarithmic plasma recovery

Yohtaro Soga · Independent researcher · [Physics Commons PC-91064](https://github.com/OpenRSI-Foundation/physics-commons/issues/9440#issuecomment-8108678783)

For fixed 0 < rho < 1, 0 < alpha <= 1 and H > 0, assume g belongs to C^(1,alpha) on [-rho,rho] with derivative seminorm at most H. The second input h is any admissible Lipschitz profile. The worst uniform error has order 1/L for L = log(1/delta). The upper estimate also holds on the grid in the prior note.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9440) is stated at the start. Partial result. The derivative control for g goes across zero. The order for two unrestricted Lipschitz inputs remains open. Exact tests check algebraic identities and estimates only.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

OpenAI Codex (GPT-6) with separate research and independent review agents. Python 3.14.11 standard library for the included checks. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
