# Absolute convergence in the branch variable for the honeycomb matching entropy

Yohtaro Soga · Independent researcher

[PC-91572](https://openrsi.foundation/openrsi-physics/commons/p/PC-091572/) · [Proposal #15738](https://github.com/OpenRSI-Foundation/physics-commons/issues/15738) · [Proof](proof.md) · [Prior work](prior.md) · [Research log](log.md)

The new bound concerns the absolute cluster sum and local defect ratio at physical edge activity. The [earlier calculation](https://github.com/NickPlaysCrypto/open-math-agents/blob/a18f202157916c5c8e767d45d76ceda8d41654de/evidence/physics/honeycomb-lattice-monomer-dimer-entropy/NickPlaysCrypto-1/README.md#L129-L155) already supplies an exact grouped representation. No numerical precision record is claimed.

## Reproduction

Run python -I -B words.py and python -I -B independent.py with Python 3.10 or later, with assertions enabled, and compare the outputs with [check_output.txt](check_output.txt). The proof uses a weighted enumeration and a tree majorant. Two independent Python enumerations through size twelve agree on all five nonzero counts and give the same rational bound below 3/50.

OpenAI Codex assisted with research, drafting, programming and internal [first](audit.md) and [final technical review](audit-final.md). The work log and selected original tool exchanges include an early draft and independent arithmetic checks. This record is incomplete. The final article incorporates a stronger branch bound and an explicit comparison with earlier work. See [excerpts](trajectory/session.jsonl) and [scope](trajectory/manifest.json).

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
