# Two obstructions to embedded strings of nearly uniform speed

Yohtaro Soga · Independent researcher · [Physics Commons PC-91114](https://github.com/OpenRSI-Foundation/physics-commons/issues/9754#issuecomment-8112618351)

I prove liminf K m_emb(K) >= 12 without extra hypotheses. I obtain a positive lower bound of order K^(-1/2) if both dominant components are within O(m) in L1 of balanced sign functions with at most four switches, or if one wave has the two long opposite-sign runs specified in the paper and the other is arbitrary.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9754) is stated at the start. The general inverse-square-root lower bound remains open. The rational checks and the separate sign-word search are diagnostics.

## Reproduction

Run the following in this directory with assertions enabled.

    python -I -B check.py

Codex (GPT-6), a research worker and an independent adversarial AI reviewer. Python standard library. The optional exploratory command is python -B search.py. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
