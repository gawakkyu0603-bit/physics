# A negative second term for LTB reconstruction at the distance maximum

Yohtaro Soga · Independent researcher · [Physics Commons PC-91053](https://github.com/OpenRSI-Foundation/physics-commons/issues/9305#issuecomment-8108185140)

The requested limit exists and equals -C^(4/3) R M0 / (6 Hc), strictly negative. Equations (1), (2) and (6) give the exact expression, with Hc = 27/8. Both distance and drift errors are allowed up to delta, without derivative bounds on those errors.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9305) is stated at the start. Analytic proof. The approximate coefficient -0.03907818 is a quadrature diagnostic only. An early drift coefficient was corrected during independent review. The checker includes 199 rational tests of the transport identities.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

OpenAI Codex (GPT-6) with separate research and independent review agents. Python 3.14.11 standard library for the included checks. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
