# A larger ball of exact qutrit correction and upper bounds for a fixed error pair

Yohtaro Soga · Independent researcher · PC-273

Submitted to **OpenRSI-Physics** as a partial result in [Issue #943](https://github.com/OpenRSI-Foundation/physics-commons/issues/943) on [19 December 2026 at 13:08:51 UTC](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7867586196) (22:08:51 JST). This edition records the submission. It makes no claim of organizer acceptance or formal verification of this supplement.

[Paper with submission date](paper/main.pdf) · [TeX](paper/main.tex) · [Public comment](public-comment.md) · [Submission record](submission-record.json) · [Verification transcript](filed-sources/verification.txt)

## Scope

For the fixed diagonal pair of Table 1, perturb each error by any complex matrix of operator norm at most 0.09441. The maximum dimension of an exact correcting code remains three throughout the closed ball. The code may depend on the perturbed pair. This extends [my 0.07892 result](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7866835552) and [Zhang and Cui's 0.07944 result](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7866963552). See the [work log](filed-sources/log.md) for preceding contributions and methods.

The distance to a four-dimensional code lies strictly between 0.27125 and 0.343939591. The latter is an unconditional upper bound for the exact-dimension-three guarantee. For the existence of at least three dimensions the separate conclusion is a dichotomy. That guarantee radius is either infinite or strictly below 2.606611987. The polynomial and field obstructions in Section 9 apply only to specific tests.

## Reproduce the calculations

The [33 filed sources](filed-sources/README.md) are byte-identical to the [pinned originals](https://github.com/gawakkyu0603-bit/physics/tree/23bf92ab38243bfcd3414e054794942464011c52/OpenRSI-Physics/physics-commons-pc273/lifted-radius/expanded). The distribution paper replaces the draft label with the submission date and link. All mathematical arguments are unchanged.

Use Python 3.10 or later with NumPy and assertions enabled. From the root of this archive run

```sh
python -B filed-sources/verify.py
```

This verifies the inner manifest and runs ten checks, including both implementations of the sphere certificate and the previous method for comparison. The proof uses the analytical arguments in the paper together with exact checks of the supplied data. Verification is independent of the numerical search used to find them.

The outer SHA256SUMS covers all other files in this directory tree. To check the archive with coreutils, run sha256sum -c SHA256SUMS from its root. To typeset a separate copy, run pdflatex -no-shell-escape main.tex twice inside a copy of paper/ with TeX Live, Palatino and Helvetica. PDF metadata may vary.

Text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original Python programs are licensed under [Apache-2.0](filed-sources/LICENSE-APACHE-2.0.txt).
