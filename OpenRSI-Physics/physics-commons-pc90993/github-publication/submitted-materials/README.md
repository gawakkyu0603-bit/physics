# A uniform width bound for optimal tracer stripes

Yohtaro Soga · Independent researcher · [Physics Commons PC-90993](https://github.com/OpenRSI-Foundation/physics-commons/issues/8937#issuecomment-8100967080)

For all 0 < m < 1, the global threshold lies between c_* and (29/25)c_*. Equivalently the stripe is optimal at physical widths up to at least 5/sqrt(29) times the first instability width. At m = 1/2 the sufficient test gives c_g at most 3.468.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8937) is stated at the start. Partial answer. The exact identity c_g = c_* remains open in general. The proof treats the ends analytically and verifies sufficient scalar inequalities on a continuous intermediate range using 1,704 intervals.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) for research, drafting and independent adversarial review, SciPy for exploration, CPython 3.14.11 and python-flint 0.9.0 with 224-bit Arb arithmetic for the certificate. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
