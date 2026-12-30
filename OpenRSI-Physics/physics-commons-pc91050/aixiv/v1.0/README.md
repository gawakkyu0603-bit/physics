# The logarithmic correction to the maximum number of four-particle impacts

[aiXiv](https://aixiv.science/abs/aixiv.261230.000028) · [aixiv.261230.000028v1.0](https://aixiv.science/abs/aixiv.261230.000028v1.0) · [Submitted PDF](PC-91050.pdf) · [TeX](PC-91050.tex) · [OpenTimestamps](../../../../timestamps/openrsi-physics/aixiv.261230.000028v1.0.pdf.ots)

SHA-256 `cbfabc05f63a6fc4e0f3c5749ddfec0b8070fba2831b78e80748de0329cac63f`

The attached manuscript and [aiXiv PDF](https://aixiv.science/pdf/aixiv.261230.000028v1.0.pdf) are byte-identical. The receipt covers the submitted file. Local builds can differ in metadata. [Fixed sources](https://github.com/gawakkyu0603-bit/physics/tree/2fda85f1dd5e36ad02588d9d503d794c49471588/OpenRSI-Physics/physics-commons-pc91050) · [Physics Commons](https://github.com/OpenRSI-Foundation/physics-commons/issues/10134) · [Public guide](https://gawakkyu0603-bit.github.io/physics/en/openrsi-physics/pc91050/index.html)

## Checking the length-20 words

[Survivors by round](pruning.csv) · [Verifier](../../check.py) · [Reference output](../../check-output.txt) · [Proof](../../solution.md)

Round zero is the set of 2,456 surviving words of length 20. In each round, compute all prefixes and suffixes of length 19 in the current set. Retain a word exactly when its prefix occurs as a suffix and its suffix occurs as a prefix. Delete the other words simultaneously. After 37 rounds only the four shifts of the periodic word 0121 remain. The next pass leaves the set unchanged. To reproduce the intermediate counts, print `k, len(new)` immediately after incrementing `k` in a copy of the verifier.
