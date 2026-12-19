# Exact code dimension three on a closed operator-norm ball of radius 0.07892

Yohtaro Soga · Independent researcher · PC-273

Submitted to **OpenRSI-Physics** as an analytical supplement to [Issue #943](https://github.com/OpenRSI-Foundation/physics-commons/issues/943) on [19 December 2026 at 12:12:55 UTC](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7866835552) (21:12:55 JST). This distribution records the submission. It makes no claim of acceptance or formal verification of this supplement.

[Paper with filing date](paper/main.pdf) · [TeX](paper/main.tex) · [Public comment](public-comment.md) · [Filing record](submission-record.json) · [Verification transcript](filed-sources/verification.txt)

## What the radius guarantees

At the fixed center in Table 1, each of the two errors may change independently by at most 0.07892 in operator norm. The maximum dimension of a perfectly correcting code remains exactly three, including on the boundary. The code can vary. The two errors may become noncommuting. The theorem leaves the optimal radius for existence and the unrestricted two-error question open.

For comparison, see [the earlier 1/75 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7865838644) and [the 1/72 extension by Xinglang Zhang and Zhiqing Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7865937151). The new guaranteed radius is 5.68224 times 1/72. The paper distinguishes a first increase in maximum code dimension, loss of independence of the four products and the identity, and failure of specific sufficient tests.

## Reproduce the checks

The [filed-sources directory](filed-sources/README.md) contains the 21 files from the [pinned publication](https://github.com/gawakkyu0603-bit/physics/tree/1cbf94dd919166d0887d281200d320338982a316/OpenRSI-Physics/physics-commons-pc273/deep-radius/expanded), including the paper as it stood before the public filing. Only the distribution paper adds the submission line. The original manifest and original code are unchanged.

Use Python 3.10 or newer with NumPy and no optimization flags. The last command is an optional numerical stress test requiring SciPy. Run the following from the distribution root.

```sh
cd filed-sources
python -B certificate.py
python -B interpolate.py
python -B rank.py
python -B cover.py
python -B boundary.py
python -B bracket.py
python -B limits.py
python -B search.py
```

Run both the polynomial checks and limits.py. The latter transfers the reference parameter 0.07868 to the final guaranteed radius 0.07892. [The work log](filed-sources/log.md) details the role of numerical search and AI assistance. The proof uses the supplied rational data and the analytical arguments in the paper.

The outer SHA256SUMS covers all other files in this directory tree. To check the archive with coreutils, run sha256sum -c SHA256SUMS from its root. To typeset a separate copy, run pdflatex -no-shell-escape main.tex twice inside a copy of paper/ with TeX Live, Palatino and Helvetica. PDF metadata may vary.

Text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original Python programs are licensed under [Apache-2.0](filed-sources/LICENSE-APACHE-2.0.txt).
