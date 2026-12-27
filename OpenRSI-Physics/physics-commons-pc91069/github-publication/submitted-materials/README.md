# No balanced mode on a nonplanar trigonometric loop

Yohtaro Soga · Independent researcher · [Physics Commons PC-91069](https://github.com/OpenRSI-Foundation/physics-commons/issues/9470#issuecomment-8109326676)

No nonplanar loop with a regular finite trigonometric parametrization admits a balanced mode, at any stretch or frequency. A Laurent degree comparison also handles a null leading velocity. No bound on the Fourier degree or uniform speed in the trigonometric parameter is needed.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9470) is stated at the start. Partial result. The question for general real-analytic knots remains open. The computation checks determinant and degree identities only.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

OpenAI Codex (GPT-6) with separate research and independent review agents. Python 3.14.11 standard library for the included checks. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
