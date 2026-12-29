# A limit for the optimal gain of a high-order nulling array

[Supplemented PDF · 29 December 2026](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261229/PC-90991.pdf) · [Source and verification](supplement-20261229/README.md) · [aiXiv](https://aixiv.science/abs/aixiv.261227.000007) · [aixiv.261227.000007v1.1](https://aixiv.science/abs/aixiv.261227.000007v1.1)

Yohtaro Soga · Independent researcher · [Physics Commons PC-90991](https://github.com/OpenRSI-Foundation/physics-commons/issues/8909#issuecomment-8100677468)

Yes. The finite limit of n(F_n - 2) is given by equation (2) in the proof. It lies between (3/pi)(1 + 1/(4 + 2 sqrt(2)))^2 and 6/pi.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8909) is stated at the start. The formula is variational. Its optimizer is not evaluated. The proof controls both endpoint layers and includes a matching construction for finite profiles followed by approximation. The numerical checks are diagnostics only.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) with separate research and adversarial review agents, Python 3.14.11 with NumPy 2.4.2 and SciPy 1.17.1. Two independent reviews are included. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
