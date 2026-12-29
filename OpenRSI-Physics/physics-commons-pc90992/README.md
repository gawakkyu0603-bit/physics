# The constant-order crossover for two planar heat observations

[Supplemented PDF · 29 December 2026](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261229/PC-90992.pdf) · [Source and verification](supplement-20261229/README.md) · [aiXiv](https://aixiv.science/abs/aixiv.261227.000010) · [aixiv.261227.000010v1.1](https://aixiv.science/abs/aixiv.261227.000010v1.1)

Yohtaro Soga · Independent researcher · [Physics Commons PC-90992](https://github.com/OpenRSI-Foundation/physics-commons/issues/8824#issuecomment-8100964479)

Yes. The one-window cost minus H tends to a finite constant C1. For each fixed offset lambda the joint cost minus 2H tends to min(2C1, lambda + C2) with the same finite C2 for all offsets. Localization forces early shared concentration whenever the cost saves a fixed amount over two independent windows. Inserting growth before the split and extending the outgoing branches transfers that saving to arbitrary higher targets.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8824) is stated at the start. This determines the form of the limit and proves that the shift C2 - 2C1 exists. Its numerical value is left open as permitted in the question. The proof concerns the deterministic control problem. The finite checks test only auxiliary algebra.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) for research, drafting and two independent adversarial reviews. The checks use CPython 3.14.11 and its standard library. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
