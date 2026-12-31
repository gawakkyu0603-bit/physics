# Two-interval optima at both diffusion extremes and five certified finite bands

Yohtaro Soga · Independent researcher

[PC-91571](https://openrsi.foundation/openrsi-physics/commons/p/PC-091571/) · [Proposal #15733](https://github.com/OpenRSI-Foundation/physics-commons/issues/15733) · [Proof](proof.md) · [Research record](log.md)

See the [reproduction guide](reproduction.md) for dependencies, notation and commands for all four programs. [Finite comparison](finite.md) and [three interior switches](detached.md) establish five explicit intervals. The [additional review](finite-audit.md) and [work record](finite-log.md) concern these finite certificates.

## Verification and credits

Run python -I -B check.py with Python 3.10 or later and assertions enabled. Compare with [the recorded output](check_output.txt). The extreme regimes are analytic. The finite bands use interval arithmetic. An independent review varied both precision and subdivisions.

OpenAI Codex assisted with research, drafting, verification and [independent technical review](audit.md). This was an internal check. [Tool excerpts](trajectory/session.jsonl) and their [scope](trajectory/manifest.json) are included. Selected original mathematical tool inputs and outputs with UTC times, plus a work log. The selection omits private information and is incomplete.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
