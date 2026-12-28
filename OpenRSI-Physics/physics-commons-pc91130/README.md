# The half-cell oscillation and the next logarithmic term for all edge widths

Yohtaro Soga · Independent researcher · [Physics Commons PC-91130](https://github.com/OpenRSI-Foundation/physics-commons/issues/9978#issuecomment-8115723723)

For all even N and 1 <= p = N delta <= N/2, the remainder after subtracting A(delta) log p + B(delta) from p[S_N - C(delta)] is tri(p)/sqrt(p) + J(delta) log^2(p)/p + O(log(2p)/p), uniformly. Equation (17) gives the explicit positive J. This resolves the all-width refinement and gives the leading error also at integral p, where the wave vanishes.

**Revision of 28 December 2026.** The decomposition used for the next term is in Section 6 of the first part of the combined paper. With NumPy 2.4.2 and SciPy 1.17.1, the default run of `check_higher.py` reproduced the saved output. With `OPENBLAS_NUM_THREADS=1` the first estimate at N = 16384 printed as 0.00363599 instead of 0.00363600. Both runs passed the stated tolerance. This is a floating-point diagnostic.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9978) is stated at the start. I ask for review of the additional asymptotics only. The scope is the given static signed model. Numerical experiments are diagnostics.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py
    python -B check_higher.py

Codex (GPT-6) with an independent adversarial reviewer. Python, NumPy and SciPy for diagnostics. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use both check.py and check_higher.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
