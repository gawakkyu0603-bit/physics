# A single preservation threshold for band-limited static dephasing

**30 December 2026 · Corrected edition** · [PDF, 9 pages](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261230/PC-91070.pdf) · [TeX](PC-91070.tex) · [Reproduction files](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261230/PC-91070.zip) · [Reading guide](https://gawakkyu0603-bit.github.io/physics/en/openrsi-physics/pc91070/index.html)

Section 4 corrects the upper endpoint of the integer interval product in the Horner recurrence. The earlier implementation could underestimate the upper endpoint. Recomputing all five ranges gives 5, 6, 4, 8 and 8 accepted bins. The smallest surplus divided by the scale is 0.00275391757. All 64 narrow-band tests pass. The theorem and analytic tail bounds are unchanged.

Use Python 3 and python-flint 0.9.0. Run `python -B check.py --bins` followed by `python -B check_intervals.py` in the extracted archive. Compare the output with [the summary](../check-output.txt), [the 31 bins](../check-bins.txt) and [the endpoint diagnostics](../check-intervals-output.txt). Compile the TeX source twice with pdfLaTeX. The archive records the build environment.

| File | SHA-256 |
|---|---|
| [Corrected PDF](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261230/PC-91070.pdf) · [OpenTimestamps receipt](../../../timestamps/editions-20261230/PC-91070.pdf.ots) | `8ef27ff3173403e1148158088d55bc1be1c1f2596e486773db37a59399b4ec60` |
| [Corrected source and tests](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261230/PC-91070.zip) | `41a45d78d4d414ef512ea85ce14ec0cd0a374ebe67eca398bb1eff1061029c69` |
| [29 December supplement](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261229/PC-91070.pdf) | `35e10da2c4f49e32cf30d3aea7ae4337fcecd3a5ebe2dd59eb94c0a47987e72b` |
| [aiXiv submission](https://aixiv.science/pdf/aixiv.261229.000003v1.0.pdf) · [original receipt](../../../timestamps/openrsi-physics/aixiv.261229.000003v1.0.pdf.ots) | `293a84c7fcee0e73017c7b75d5e1dd7af45773c607b46e02ebdf385d28eb90e7` |

This GitHub distribution is based on [aiXiv v1.0](https://aixiv.science/abs/aixiv.261229.000003v1.0). The previous PDF, the aiXiv submission and the previous release remain separate. A calendar receipt requires subsequent Bitcoin verification. See [rights and attribution](../README.md#attribution).
