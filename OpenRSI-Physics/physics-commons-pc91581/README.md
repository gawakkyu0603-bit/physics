# A sharp collision bound for arbitrarily overlapping locally commuting Pauli checks

Yohtaro Soga · Independent researcher

[PC-91581](https://openrsi.foundation/openrsi-physics/commons/p/PC-091581/) · [Proposal #15752](https://github.com/OpenRSI-Foundation/physics-commons/issues/15752) · [Proof](proof.md) · [Research record](log.md)

This partial answer allows general bit and phase correlations at one site, with independent noise across sites. The extra hypothesis on the checks is local commutation. It permits arbitrary binary parity checks with arbitrary overlap. The proof gives an equality criterion at nondegenerate threshold laws. The main checker and the audit use different Pauli table conventions, specified in [the work log](log.md).

## Verification and credits

Run python -I -B check.py with Python 3.10 or later and assertions enabled. Compare with [the recorded output](check_output.txt). Exact enumeration checks 2,295 cases through five physical qubits. A separate review checks 774 cases through four. The suites overlap.

OpenAI Codex assisted with research, drafting, verification and [independent technical review](audit.md). This was an internal check. [Tool excerpts](trajectory/session.jsonl) and their [scope](trajectory/manifest.json) are included. Selected tool calls and results from the independent arithmetic review, plus the research log. This is a partial record. It does not reproduce the original derivation session.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
