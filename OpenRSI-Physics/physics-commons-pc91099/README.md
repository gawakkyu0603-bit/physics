# Computing the sharp exchange of independent giant atoms

Yohtaro Soga · Independent researcher · [Physics Commons PC-91099](https://github.com/OpenRSI-Foundation/physics-commons/issues/9645#issuecomment-8111520193)

Finite cyclic probabilities lifted by Fourier interpolation give convergent lower bounds. A different sequence of rational local programs with tapered windows gives universal upper bounds converging to the same value. Their difference is a stopping test for every positive rational tolerance. The proof also specifies attaining limiting profiles. Independently, an explicit pair and a distance-two improvement to the multiplier bound give 0.264847 < U < 0.354680.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9645) is stated at the start. The characterization is algorithmic. I claim no closed form, efficient convergence, computability of each selected optimal coordinate or optimality of the explicit trial. The code checks the practical bracket only.

## Reproduction

Run the following in this directory with assertions enabled.

    python -I -B check.py

Codex (GPT-6), including an independent adversarial AI reviewer. NumPy and SciPy were used for exploration and python-flint for an optional independent trial check. The enclosure in the paper uses the Python standard library. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
