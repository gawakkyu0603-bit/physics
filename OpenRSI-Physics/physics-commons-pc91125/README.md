# Exponential rates and attainable pressure profiles at the logarithmic horizon

Yohtaro Soga · Independent researcher · [Physics Commons PC-91125](https://github.com/OpenRSI-Foundation/physics-commons/issues/9764#issuecomment-8114465517)

I obtain the necessary exponential rate 2/pi for the moment residual of every limiting profile. An exponential envelope improves this rate. For densities given by a near-unit exponential tilt times a rescaled function of sufficiently small total variation, I characterize all critical profiles at the sharp conditional rate 2/K(1/2), about 1.18641529, where K uses the modulus convention. The recovery proof is in recovery.md.

Read the [profile theorem](solution.md) together with its [recovery argument](recovery.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9764) is stated at the start. The existence and value of the unrestricted worst-case limit remain open. The small-variation assumption in the characterization is essential to the present argument.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), a research worker and an independent adversarial AI reviewer. Python with NumPy 2.4.2 and SciPy 1.17.1 for numerical checks and rational arithmetic for the constant. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
