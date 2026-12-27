# A negative constant in the large-d gap between static capacity growth and sound

Yohtaro Soga · Independent researcher · [Physics Commons PC-91030](https://github.com/OpenRSI-Foundation/physics-commons/issues/9180#issuecomment-8106310314)

The absolute gap equals (log 2 - 1/2) sqrt(d) + C + o(1). I derive a convergent integral for C, prove its sign is negative and bound it between -1.1005392007511 and -1.1005392007507. The ratio acquires the correction 2C/d^(3/2).

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9180) is stated at the start. The sign is analytic. The decimal enclosure uses Arb. I do not claim or independently certify the full integer crossing in #10105.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

OpenAI Codex (GPT-6) with separate research and independent review agents. Python 3.14.11 and python-flint 0.9.0. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
