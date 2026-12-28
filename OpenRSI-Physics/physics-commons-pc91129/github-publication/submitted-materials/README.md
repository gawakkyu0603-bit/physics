# A stronger population bound for strictly stable frictionless hopper arches

Yohtaro Soga · Independent researcher · [Physics Commons PC-91129](https://github.com/OpenRSI-Foundation/physics-commons/issues/9965#issuecomment-8115271742)

For N disks, N - m - 1 is at least 136m/101 - O(1), so W is at most N asinh(101/237) + O(1). The argument moves successive sets of disks in a rank test. Contracting the lower layers gives an outerplanar graph whose contact triangles cannot share a vertex. An ordinary local minimum here is also strict.

**Revision of 28 December 2026.** The population bound is asymptotic. The link to Section 10 of the proposal now points to the fixed source.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9965) is stated at the start. The bound still allows arbitrarily large openings as N grows. Neither existence nor impossibility for arbitrarily wide stable arches is claimed. The finite checks verify margins and arithmetic only.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) with separate research and adversarial review workers. Python standard library for rational arithmetic. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
