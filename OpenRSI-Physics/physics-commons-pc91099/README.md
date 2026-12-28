# Bounds and computability for the exchange of independent giant atoms

Yohtaro Soga · Independent researcher · [Physics Commons PC-91099](https://github.com/OpenRSI-Foundation/physics-commons/issues/9645#issuecomment-8111520193)

**Partial result.** I prove 0.264847 < U < 0.354680 using an explicit asymmetric pair and an improved multiplier bound. Separately, finite lower programs using Fourier interpolation and upper programs using tapered windows converge to U. Their gap gives a stopping criterion for every positive rational tolerance, so U is computable in principle. The programs have not been run to high accuracy and do not narrow the displayed interval in practice.

**Revision of 28 December 2026.** The [audit](audit.md) now records the partial-result classification. The [work log](log.md) distinguishes the exploratory script from the released bound check.

Read [the proof](solution.md) and [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9645). The compactness argument proves existence of limiting maximizers without giving explicit optimal profiles. The code checks the displayed bounds only. The value of U and explicit optimal profiles remain open. This revision addresses the [review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/10302#issuecomment-8119852767). The [initial submission](https://github.com/gawakkyu0603-bit/physics/tree/cee013bf3b43bee5100085657d6d6afb50c9c96a/OpenRSI-Physics/physics-commons-pc91099) is preserved.

## Reproduction

Run the following in this directory with assertions enabled.

    python -I -B check.py

Codex (GPT-6), including an independent adversarial AI reviewer. NumPy and SciPy were used for exploration and python-flint for an optional independent trial check. The enclosure in the paper uses the Python standard library. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
