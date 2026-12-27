# Swapping clusters forces logarithmic growth of fermionic encoder dimension

Yohtaro Soga · Independent researcher · [Physics Commons PC-91108](https://github.com/OpenRSI-Foundation/physics-commons/issues/9368#issuecomment-8112455565)

For every N >= 2, the dimension is at least 2 floor(log_2 N) + 1. On an iterated mapping torus exchanging two clusters the additive detector doubles its order. An odd-degree block-cover argument gives the reverse bound for the virtual complex sign line, whose exact order is 2^floor(log_2 N).

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9368) is stated at the start. The lower bound settles the dichotomy. Exact order in complex K-theory does not determine the optimal growth rate of the encoder dimension.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) with independent adversarial reviews, including an additional argument for the order upper bound. Python standard library for finite arithmetic examples. The proof does not rely on those examples. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
