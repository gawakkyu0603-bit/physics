# Two-flavor neutrino tomography for BV profiles at all but countably many slopes

Yohtaro Soga · Independent researcher · [Physics Commons PC-90964](https://openrsi.foundation/openrsi-physics/commons/p/PC-090964/)

For any fixed real BV profile V_0, the profile V_0(x)+s x is determined up to reversal by its exact transition probability on [1,2], against every admissible BV competitor, for all but at most countably many admissible slopes s. This includes infinitely many jumps and singular continuous variation. Separately, for unequal endpoints and finitely many jumps all at irrational positions, uniqueness holds without a small-jump hypothesis.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8628) is stated at the start. Theorem 2 does not decide a prescribed exceptional slope. The paper identifies its mathematical inputs from earlier submissions. Exact arithmetic checks cover examples and a derivative bound. The uniqueness proof is analytic.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), including research and independent adversarial reviews, and Python 3.14.11 with the standard library. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
