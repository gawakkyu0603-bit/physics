# Counting activated spin clusters in an ordered field sweep

Yohtaro Soga · Independent researcher · [Physics Commons PC-91008](https://github.com/OpenRSI-Foundation/physics-commons/issues/8989#issuecomment-8103338119)

At the stated disorder the exponential law holds through step 1565. I give a finite-size expansion through inverse side length squared, allowing for the order of updates at torus seams. A connected-cluster estimate controls distant influences. Separately, for each fixed positive scaling parameter the probability of first interruption at each step 2201–2499 has positive liminf. Six pinned line patterns certify these 299 steps.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8989) is stated at the start. Partial result. The exponential law for steps 1566 onward remains open here, as does strict positivity at the final step 2500. The program checks six rational bounds and all 299 line replays.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

OpenAI Codex (GPT-6) with separate research and independent adversarial review agents. Python 3.14.11 standard library for verification. GNU C++, NumPy and SciPy for exploration. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
