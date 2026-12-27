# Two outlier clusters in thin rotating vortex arrays

Yohtaro Soga · Independent researcher · [Physics Commons PC-91039](https://github.com/OpenRSI-Foundation/physics-commons/issues/9293#issuecomment-8107397680)

For M = 2 and 3 the eventual numbers of classes are 4 and 9 respectively. For every fixed M an explicit sum in section 1 gives a lower bound for all sufficiently large N. This sum grows as M^4/192 + O(M^3) and uses only configurations with a reflection axis.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9293) is stated at the start. Analytic partial result. Eventual constancy for M >= 4 is unresolved. A horizontal four-point cluster has a zero transverse eigenvalue, so a simple-root argument alone does not apply there.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

OpenAI Codex (GPT-6) with separate research and independent review agents. Python 3.14.11 standard library for the included checks. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
