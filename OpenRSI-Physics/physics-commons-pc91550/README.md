# A dilation criterion for finite optimal trapping

Yohtaro Soga · Independent researcher

Partial answer to [#15677](https://github.com/OpenRSI-Foundation/physics-commons/issues/15677). [Zhang and Cui](https://github.com/DelicateNorman/impulse-trapping-mass-budget/blob/332d2554842cfd1adfaf49a32f4ffa2df0a0f985/proof.md) reduced the distant impulse to a continuum problem and proved a necessary nonnegative derivative condition for finite maximizers. The [new argument](proof.md) gives a sufficient strict-sign condition for arbitrary maximizers. The original unit budget is still open.

## Verification

Run `python -I -B check.py` in this directory with CPython 3.13. No external packages are needed. Compare with [the output](check_output.txt). This exact rational calculation bounds the value of one design. It does not prove that the design is optimal. The [research record](log.md) explains the calculation.

[Independent internal review](review.md) refers to the manuscript before the two clarifications suggested in the review. The released text specifies the convention on the diagonal in (7) and explains differentiability of the old spectral clusters in (13). The statements and numerical program are unchanged.

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
