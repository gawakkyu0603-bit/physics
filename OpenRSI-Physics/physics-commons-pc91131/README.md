# Signed point probes have the same leading count as positive probes

[aiXiv](https://aixiv.science/abs/aixiv.261231.000038) · [aixiv.261231.000038v1.0](https://aixiv.science/abs/aixiv.261231.000038v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20261231/PC-91131.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91131](https://github.com/OpenRSI-Foundation/physics-commons/issues/9993#issuecomment-8116312283)

The limit of epsilon times the minimum number of probes is pi/(4 sinh 1). The new estimate controls the damped moment tail uniformly for every signed configuration. Reciprocal reflection gives an outer circle at a first passage. If no passage occurs, Jensen averaging offsets the constant part of every pole correction for a quotient of Blaschke products. The relative tail is then negligible below the threshold, so signed probes cannot improve the leading count.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9993) is stated at the start. This concerns the prescribed periodic strip and a strict reversal. There is no estimate of a minimum signal size.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) with independent adversarial review. Python standard library with exact rational arithmetic. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
