# A quantitative towing gap from area one eighth

Yohtaro Soga · Independent researcher · [Physics Commons PC-91083](https://github.com/OpenRSI-Foundation/physics-commons/issues/9433#issuecomment-8110581575)

For A >= 1/8, the symmetric infimum exceeds the unrestricted one by at least 1/20 + 2(A - 1/8). I bound the symmetric cost using transverse profiles and end dissipation, and the unrestricted cost by an off-center trial extended along the channel. This adds explicit coverage of [1/8,9/8).

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9433) is stated at the start. The all-area conjecture remains open below 1/8 outside the prior small-area result. The verifier uses rational comparisons. The numerical generator and the separate diagnostic are optional.

## Reproduction

Run the following in this directory with assertions enabled.

    python -I -B check.py

Codex (GPT-6), a research worker and an independent adversarial AI reviewer. The reproduction run uses only the Python standard library. Optional numerical exploration uses NumPy and SciPy. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
