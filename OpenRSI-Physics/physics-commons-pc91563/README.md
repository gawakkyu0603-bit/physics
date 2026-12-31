# Nonlinear Love-wave stability with two unknown profiles

Yohtaro Soga · Independent researcher

The nonlinear upper estimate improves in the full class. The sharper order is proved for comparison with an unperturbed reference. The audit refers to the same proof before a display delimiter adjustment in section 5.

[Question #15718](https://github.com/OpenRSI-Foundation/physics-commons/issues/15718) · [Proof](proof.md) · [Review 1](audit.md) · [Work record](log.md)

## Reproduction

CPython 3.13 with the standard library. Run `python -I -B check.py` with assertions enabled. Compare with [the recorded output](check.txt). The proof is analytic. A rational check recovered 84 transfer coefficients. The internal reviewer also tested 40 moment vectors independently.

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
