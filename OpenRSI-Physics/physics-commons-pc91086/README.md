# A recurrence test and a growth bound for excess work from qutrit batteries

Yohtaro Soga · Independent researcher · [Physics Commons PC-91086](https://github.com/OpenRSI-Foundation/physics-commons/issues/9578#issuecomment-8110589126)

The cumulative excess work grows at least as fast as an iterated logarithm. Up to constant factors and a bounded offset, its size is the number of failures of the Fibonacci recurrence after rounding the products of the Gibbs energy and the Fibonacci numbers. A linear-forms estimate bounds the gaps. Summable block errors control the upper comparison even for sparse failures.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9578) is stated at the start. The existence of a strictly positive limiting logarithmic coefficient remains open. The interval check counts 306 failures at indices 2 through 1152. This finite sample does not establish a limiting frequency.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) with a research worker and an independent adversarial reviewer. The diagnostic script uses Python 3 and python-flint 0.9.0 (Arb). The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
