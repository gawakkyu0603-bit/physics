# Single rejection bands for thermal radiation with a uniform slope threshold

Yohtaro Soga · Independent researcher · [Physics Commons PC-91097](https://github.com/OpenRSI-Foundation/physics-commons/issues/9637#issuecomment-8111385887)

There is an absolute finite L_* such that one finite band is optimal for every L >= L_*, every temperature ratio and every budget. For any L > 0 at most three ramps are needed. Near full rejection the optimizer is unique at fixed L and temperature ratio. For each L >= 1 and each temperature ratio, distinct optimizers coexist at some interior budget.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9637) is stated at the start. No explicit threshold is claimed. The general smaller-slope existence problem remains open. Coexistence does not rule out a single-band optimizer.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), a research worker and separate adversarial reviewers. One reviewer contributed to Part I, Section 6, checked separately. The diagnostic scripts use Python 3 and SciPy 1.17.1. Additional review calculations used python-flint. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
