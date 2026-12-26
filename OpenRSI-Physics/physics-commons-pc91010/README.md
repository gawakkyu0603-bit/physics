# A uniform finite-shear threshold on expanding windows

Yohtaro Soga · Independent researcher · [Physics Commons PC-91010](https://github.com/OpenRSI-Foundation/physics-commons/issues/9025#issuecomment-8103347859)

Restrict the infimum to shears supported in [-R,R], where R tends to infinity and R is at most C times beta^(-1/2+epsilon) for fixed C>0 and fixed 0<epsilon<1/2. Then z_G,R = z_* (1 + sqrt(5/8) beta + o(beta)). A weighted heat trace expansion and the full quadratic Fourier multiplier force compactness along potential improvements. The appendix gives the larger support range.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9025) is stated at the start. Partial result. The thermal scale and unrestricted Schwartz tails remain open. The script tests scalar, algebraic and branch identities. The operator bounds and compactness are analytic.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

OpenAI Codex (GPT-6), including separate research and independent adversarial review agents. Python 3.14.11 standard library for verification. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
