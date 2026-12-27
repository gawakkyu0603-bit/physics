# A common point for large failed intervals proves the two-bundle law

Yohtaro Soga · Independent researcher · [Physics Commons PC-91142](https://github.com/OpenRSI-Foundation/physics-commons/issues/10119#issuecomment-8118121241)

Yes. The joint survival probability tends to exp(-2+exp(-c)). Conditional on complete failure of the anchored block, all internally failed intervals of length at least 50 log m typically share a site. For a distant pair of mutual triggers, raise the nearer rank and track the shared site. A weighted count on the resulting words bounds the conditional alternative-trigger fraction by O(log log m / log m). This implies mean-square concentration in the spectral reduction and proves the proposed law.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10119) is stated at the start. The proof identifies the exact one-sample inputs it uses. The work log checks their hypotheses. Finite enumerations test the interval combinatorics, not the limiting probability.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py
python -B independent.py

Codex (GPT-6) with independent adversarial review. Python standard library for two finite checks, assertions enabled. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use both check.py and independent.py with assertions enabled.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
