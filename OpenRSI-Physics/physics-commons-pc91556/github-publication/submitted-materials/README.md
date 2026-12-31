# Sharp wave-packet participation at the square of the hopping range

Yohtaro Soga · Independent researcher

This answers the revised limit question at time R squared. The first correction has coefficient 1/π. The earlier proposal about uniqueness is outside the scope of this theorem.

[Question #13960](https://github.com/OpenRSI-Foundation/physics-commons/issues/13960) · [Proof](proof.md) · [Review 1](audit-lower.md) · [Review 2](audit-upper.md) · [Work record](log.md)

## Reproduction

CPython 3.13 with NumPy 2.4.2 for the numerical comparison. Run `python -I -B check.py` with assertions enabled. Compare with [the recorded output](check.txt). The proof is analytic. Four floating-point examples at ranges 192, 256, 384 and 512 were checked using a second construction and a shifted integration grid. These are diagnostics only.

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
