# The constant-order crossover for two planar heat observations

**31 December 2026 · Corrected edition** · [aiXiv v1.2](https://aixiv.science/abs/aixiv.261227.000010v1.2) · [PDF, 11 pages](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261231/PC-90992.pdf) · [TeX](PC-90992.tex) · [Reproduction files](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261231/PC-90992.zip) · [Reading guide](https://gawakkyu0603-bit.github.io/physics/en/openrsi-physics/pc90992/index.html)

On page 10, “Meaning of the shift” now takes a supremum. Subtracting $2C_1+\lambda$ from the limiting cost gives $\min\{-\lambda,C_2-2C_1\}$. This equals the shift whenever $\lambda\le 2C_1-C_2$ and tends to negative infinity as $\lambda$ increases without bound. The infimum in the earlier paragraph therefore cannot recover the shift. The theorem and its proof are unchanged.

The build directory can affect the PDF trailer ID. Verify the distributed file against its digest below. The paper includes the explanation of spatial cuts and the order of limits from the [29 December supplement](../supplement-20261229/README.md).

Run the following commands with Python 3 and its standard library in the extracted directory.

    sha256sum -c SHA256SUMS
    python3 -B check.py
    python3 -B check_shift.py

The first program reproduces check-output.txt. The second checks 847 rational examples on both branches and at the crossing. These calculations test algebra and do not establish convergence of the costs.

| File | SHA-256 |
|---|---|
| [Corrected PDF](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261231/PC-90992.pdf) · [Submitted PDF](https://aixiv.science/pdf/aixiv.261227.000010v1.2.pdf) · [OpenTimestamps receipt](../../../timestamps/editions-20261231/PC-90992.pdf.ots) | `41b0c25c228efd3260c1187ffcd8c78f9d3b9020a0d99f81151d3273d95b69e9` |
| [TeX, code and checks](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261231/PC-90992.zip) | `36c6ceba11fc2f5722798bb823bd6beeb6723ef9ee1a30ae3b63437ede7b58c1` |
| [29 December PDF](../../../docs/downloads/editions-20261229/PC-90992.pdf) | `fd39481047a098a48008215e1551d2c5f6cf739d384a761762e0973be31d2292` |
| [Earlier aiXiv v1.1](https://aixiv.science/pdf/aixiv.261227.000010v1.1.pdf) · [Receipt](../../../timestamps/openrsi-physics/aixiv.261227.000010v1.1.pdf.ots) | `5ec2ee0b19fcc5eb59580995d0b154b813135bb3a56b5fd6566141d4ee8346ae` |

See the [version record](../aixiv/v1.2/README.md) and [attribution](../README.md#attribution).
