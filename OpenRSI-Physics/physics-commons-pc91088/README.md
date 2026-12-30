# Failure of finite-period attainment near the two-colour reflection transition

[aiXiv](https://aixiv.science/abs/aixiv.261230.000026) · [aixiv.261230.000026v1.0](https://aixiv.science/abs/aixiv.261230.000026v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20261230/PC-91088.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91088](https://github.com/OpenRSI-Foundation/physics-commons/issues/9593#issuecomment-8110791969)

No. In open intervals arbitrarily close to the transition on its right, every transcendental contrast excludes even a contrast-dependent finite optimal mixture. Single edits fix some repetition counts on these intervals. Comparing two periodic products at matched cuts forces the remaining count differences to alternate. All periods used would have to balance the rates individually, contrary to the leading coefficient of the fundamental trace.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9593) is stated at the start. The proof gives no uniform upper bound on period lengths and needs none. It leaves nearby algebraic contrasts unclassified. The independent finite checks supplement the analytical argument.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) and two independent adversarial AI reviewers. Python 3 with standard-library integer arithmetic for reproduction. NumPy for exploration. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
