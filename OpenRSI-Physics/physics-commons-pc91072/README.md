# Critical moments suffice for cone survival under weak inward drift

Yohtaro Soga · Independent researcher · [Physics Commons PC-91072](https://github.com/OpenRSI-Foundation/physics-commons/issues/9480#issuecomment-8109532849)

Yes, with the constant in the question, for the entire fixed-covariance class. Stopped moment estimates handle truncated histories. A lower power controls changes after earlier large jumps, and reverse half-space survival gives a summable Taylor error near the boundary.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9480) is stated at the start. Analytic proof. There is no lower bound on the angle of the drift to the boundary. A bounded critical moment without uniform integrability is outside the claim. The auxiliary calculations are consistency checks only.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

OpenAI Codex (GPT-6) with separate research and independent review agents. Python 3.14.11 standard library for the included checks. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
