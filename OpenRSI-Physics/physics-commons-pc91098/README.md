# The sharp wave resistance exponent on a disk by subharmonic comparison

[aiXiv](https://aixiv.science/abs/aixiv.270101.000019) · [aixiv.270101.000019v1.0](https://aixiv.science/abs/aixiv.270101.000019v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20270101/PC-91098.pdf) · [Source and receipt](aixiv/v1.0/README.md)

[Read the paper](https://gawakkyu0603-bit.github.io/physics/downloads/links-20261231/PC-91098.pdf) · [Main proof](https://github.com/gawakkyu0603-bit/physics/blob/fbd0192a410ca9c8528324062ab7f34d3a221878/OpenRSI-Physics/physics-commons-pc91098/solution.md) · [Source and checksums](links-20261231/README.md)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91098](https://github.com/OpenRSI-Foundation/physics-commons/issues/9639#issuecomment-8111518119)

A decreasing sequence of circle-average tests and an enumeration of positive smoothed rational loads give certified brackets of any prescribed width. The key is recovering nonnegative pressures from the subharmonic upper bound on the complex dispersion curve. Separate finite certificates give 3.24805 < Xi < 3.249981, in particular Xi < 13/4.

Read the [main proof](solution.md), [numerical enclosure](numerical.md) and [sharper upper bound](upper.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9639) is stated at the start. The general procedure has a termination proof without an efficiency claim. The reported numerical interval comes from the harmonic trial and two strip tests in numerical.md and upper.md.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py
    python -B upper.py

Codex (GPT-6) with separate research and review workers. Python with python-flint 0.9.0 for the two certificates. Exploratory floating-point optimization supplied candidates. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Run both check.py and upper.py. The output file lists them in this order.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
