# Alternating or paired baths maximize heat input on the harmonic ring

[aiXiv](https://aixiv.science/abs/aixiv.261230.000030) · [aixiv.261230.000030v1.0](https://aixiv.science/abs/aixiv.261230.000030v1.0) · [Submitted PDF](PC-91105.pdf) · [TeX](PC-91105.tex) · [OpenTimestamps](../../../../timestamps/openrsi-physics/aixiv.261230.000030v1.0.pdf.ots)

SHA-256 `0fb12416b03cf1c26f47f1f53fdb7d880b6d8b85520dc55dee8f1d06808ef04d`

The attached manuscript and [aiXiv PDF](https://aixiv.science/pdf/aixiv.261230.000030v1.0.pdf) are byte-identical. The receipt covers the submitted file. Local builds can differ in metadata. [Fixed sources](https://github.com/gawakkyu0603-bit/physics/tree/cee013bf3b43bee5100085657d6d6afb50c9c96a/OpenRSI-Physics/physics-commons-pc91105) · [Physics Commons](https://github.com/OpenRSI-Foundation/physics-commons/issues/10304) · [Public guide](https://gawakkyu0603-bit.github.io/physics/en/openrsi-physics/pc91105/index.html)

## Reproducing both certificates

[Single-file verifier](verify_all.py) · [Reference output](../../check-output.txt) · [Arithmetic assumptions and proof](../../solution.md)

Run `python3 -B verify_all.py` with Python 3 and a C++17 compiler named `g++`. No project files or input tables are needed alongside the script. It runs the exact rational test first, then compiles and runs the complementary box test in a temporary directory. Both parts must succeed. Use IEEE binary64 arithmetic with round-to-nearest, gradual underflow and no fast math. The script inlines the two project headers from [the original source](https://github.com/gawakkyu0603-bit/physics/tree/cee013bf3b43bee5100085657d6d6afb50c9c96a/OpenRSI-Physics/physics-commons-pc91105) and runs the second test serially. The reference run closes 32 regions in 915,338 tests, reaching depth 31.
