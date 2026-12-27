# The logarithmic correction for two-stage Brownian resetting equals two

Yohtaro Soga · Independent researcher · [Physics Commons PC-91095](https://github.com/OpenRSI-Foundation/physics-commons/issues/9621#issuecomment-8111255209)

The minimum excess J_M - 1 lies between two positive constant multiples of M^2 exp(-2 pi sqrt(6M)) for all large M. The requested limit is 2. The lower bound uses dual tests on a strip and a local density estimate. The upper bound combines a shifted mesh with moment compression and Plancherel estimates.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9621) is stated at the start. Analytic proof. The numerical check tests the uncompressed mesh only. The bounded remainder in log(J_M - 1) need not be assumed to converge.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), two independent adversarial reviewer agents, Python 3 standard library for the reproducible diagnostics, NumPy and SciPy for supplementary review checks. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
