# A convergent two-sided computation of the Plummer escape-flux constant

Yohtaro Soga · Independent researcher · [Physics Commons PC-90999](https://github.com/OpenRSI-Foundation/physics-commons/issues/8969#issuecomment-8102026012)

For each integer n >= 16 a finite rational linear program gives an interval of width at most 20000/n containing C_*. The proof controls both directions of approximation and gives a single nonnegative equilibrium for each lower trial. Separately, an explicit three-label oscillatory trial proves C_* > 1.0030185.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8969) is stated at the start. The general procedure is very large. Its error bounds are analytical. I did not run the full linear programs. The small trial, inverse tests and numerical constants have a separate rational certificate.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), with independent adversarial review by a separate Codex agent. NumPy and SciPy assisted exploration. The checker uses CPython 3.14.11 with its standard library. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
