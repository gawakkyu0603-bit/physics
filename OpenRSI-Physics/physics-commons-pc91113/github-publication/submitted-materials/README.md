# The logarithmic correction to diffusion in a cosine potential

Yohtaro Soga · Independent researcher · [Physics Commons PC-91113](https://github.com/OpenRSI-Foundation/physics-commons/issues/9752#issuecomment-8112616578)

The requested limit exists and equals alpha^2/64, about 0.0036396982. Comparison with the full kinetic solution and cancellation at the cut reduce the coefficient to trace integrals. A contour identity evaluates them. Section 8 bounds the remainder after the logarithmic term by O(gamma).

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9752) is stated at the start. The physical and frequency grid calculations are checks only. The argument is analytic and does not require extrapolation of the earlier simulation.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), a research worker and an independent adversarial AI reviewer. Python with NumPy and SciPy for numerical checks. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
