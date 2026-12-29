# A global bound for the swallowtail integral and optimal quantum-walk phase tuning

[Supplemented PDF · 29 December 2026](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261229/PC-91084.pdf) · [Source and verification](supplement-20261229/README.md) · [aiXiv](https://aixiv.science/abs/aixiv.261229.000010) · [aixiv.261229.000010v1.0](https://aixiv.science/abs/aixiv.261229.000010v1.0)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91084](https://github.com/OpenRSI-Foundation/physics-commons/issues/9438#issuecomment-8110583851)

Yes. I bound the unnormalized swallowtail amplitude outside one explicit box by less than 15995/4096 in the four-root regime and certify a trial above it. Inside the box the squared amplitude is even and strictly concave in the asymmetry control. Every global maximizer is therefore symmetric in this control. The front reduction then proves the required limit.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9438) is stated at the start. Computer-assisted proof. The C++ certificate covers unbounded root gaps and assumes the floating-point conditions stated in Section 5. The two rounding builds share the analytic estimates and subdivision method. This is not a proof-assistant verification.

## Reproduction

Run the following in this directory with assertions enabled.

    python3 -B check.py

Codex (GPT-6), parallel research and two independent adversarial AI reviewers. Linux or WSL with Python 3 and g++ 13.3.0 for the saved run. Add --both to run the alternative nextafter build too. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
