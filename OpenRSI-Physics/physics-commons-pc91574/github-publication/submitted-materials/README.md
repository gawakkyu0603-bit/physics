# A computable sharp limit for critical-current ambiguity from transmission moments

Yohtaro Soga · Independent researcher

[PC-91574](https://openrsi.foundation/openrsi-physics/commons/p/PC-091574/) · [Proposal #15731](https://github.com/OpenRSI-Foundation/physics-commons/issues/15731) · [Proof](proof.md) · [Research record](log.md)

How much can two short junctions with matching transmission moments disagree about the critical current? The answer to leading order is $C/n^2$. [The proof](proof.md) reduces the two lists to a common moment problem, optimizes the competing phases, and identifies the limit by entire functions between two profiles. It also proves $0.3905<C\le1.125$.

[Certified evaluation](certification.md) describes the finite tests, the search over rational parameters, and why any requested positive tolerance is attained. That algorithm has no practical complexity guarantee.

## Verification and credits

Run python -I -B check.py with Python 3.10 or later and assertions enabled. Compare with [the recorded output](check_output.txt). The supplied rational calculation verifies the explicit bracket. The general convergent certificate search is specified mathematically and has not been implemented.

OpenAI Codex assisted with research, drafting, verification and [independent technical review](audit.md). This was an internal check. [Tool excerpts](trajectory/session.jsonl) and their [scope](trajectory/manifest.json) are included. Selected original mathematical tool inputs and outputs with UTC times, plus a work log. The selection omits private information and is incomplete.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
