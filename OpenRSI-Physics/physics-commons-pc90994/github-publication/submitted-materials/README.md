# A one-sided exclusion for half-turn symmetric capillary cascades

Yohtaro Soga · Independent researcher · [Physics Commons PC-90994](https://github.com/OpenRSI-Foundation/physics-commons/issues/8933#issuecomment-8101217902)

Every nonconstant continuous stationary profile with half-turn symmetry and mean one has min F < 0.891, regardless of peak height. If its second angular harmonic vanishes, min F < 0.54. A weighted harmonic test and a bound on the density of the angular shifts give a stronger joint inequality in the minimum and the second harmonic.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8933) is stated at the start. The computer-assisted bounds cover all frequencies. No reflection symmetry or flux hypothesis is used. Existence for deeper troughs with positive flux remains open.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), including separate research and review agents. Reproduction uses CPython 3.14.11 and python-flint 0.9.0 (Arb). The exploratory calculations used NumPy and SciPy. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
