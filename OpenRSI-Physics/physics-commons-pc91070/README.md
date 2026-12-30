# A single preservation threshold for band-limited static dephasing

**Corrected edition · 30 December 2026** · [aiXiv v1.1](https://aixiv.science/abs/aixiv.261229.000003v1.1) · [Version record](aixiv/v1.1/README.md) · [Paper, 9 pages](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261230/PC-91070.pdf) · [Reproduction files](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261230/PC-91070.zip) · [TeX, checksums and timestamp](supplement-20261230/README.md)

Section 4 corrects the upper endpoint of the interval product in the Horner recurrence. The new certificate covers 31 bins on the squared inverse-bandwidth range from 0 to 16. All 64 narrow-band tests also pass. The theorem is unchanged. Earlier editions remain available for comparison.

[Supplemented PDF · 29 December 2026](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261229/PC-91070.pdf) · [Source and verification](supplement-20261229/README.md) · [aiXiv](https://aixiv.science/abs/aixiv.261229.000003) · [aixiv.261229.000003v1.0](https://aixiv.science/abs/aixiv.261229.000003v1.0)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91070](https://github.com/OpenRSI-Foundation/physics-commons/issues/9474#issuecomment-8109330324)

The unrestricted optimizer is unique for every positive bandwidth. Preserving the in-band Cauchy law costs nothing exactly at and above one threshold strictly between 0 and 1/20. Invariant coefficient boxes control the broad regime. A sensitivity estimate for the total density gives a strict crossing at the narrow end.

**Endpoint checks.** The interval verifier selects explicit lower bounds for the narrow-band test and upper bounds for interpolation lengths. All 64 narrow-band intervals pass. Run `python -B check_intervals.py` after the main check. It tests overlapping balls in both orders, the interpolation bounds and the relative margin for the 64 intervals. See [diagnostics](check-intervals-output.txt).

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9474) is stated at the start. Computer-assisted proof with analytic bounds on the infinite tails. The threshold is specified implicitly. The [31 accepted bins](check-bins.txt) give exact scaled endpoints and margins.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py --bins
    python -B check_intervals.py

OpenAI Codex (GPT-6) with separate research and adversarial review agents. The corrected run used Python 3.12.14 and python-flint 0.9.0. The [saved run](check-output.txt) gives the summary. The additional rows from --bins are in check-bins.txt. The endpoint test compares 2,352 cases with exact rational arithmetic. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [trace manifest](trace/manifest.json) document the development. Earlier snapshots in the trace refer to exploratory versions. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
