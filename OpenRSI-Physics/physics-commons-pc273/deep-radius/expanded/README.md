# Exact code dimension three on a closed operator-norm ball of radius 0.07892

Yohtaro Soga, Independent researcher | 19 December 2026 | PC-273

[Paper](radii.pdf) · [TeX](radii.tex) · [Recorded checks](verification.txt) · [Work log and references](log.md) · [File hashes](SHA256SUMS)

For the specific diagonal pair in Table 1 of the paper, every independently chosen pair of complex errors with each operator norm at most 0.07892 gives maximum exact correcting dimension three. The code may vary. The identity is included in the operator system, without adding it to the error set.

This is a partial result building on [#29](https://github.com/OpenRSI-Foundation/physics-commons/issues/29#issuecomment-7346563396), [#943](https://github.com/OpenRSI-Foundation/physics-commons/issues/943), [Zhang and Cui's 1/120](https://github.com/OpenRSI-Foundation/physics-commons/issues/2632), [my 1/75](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7865838644) and [Zhang and Cui's 1/72](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7865937151). The physical scale and center are unchanged. The ratio of the certified radii 0.07892 and 1/72 is 5.68224.

## What has an upper bound?

| Property or test | Result |
|---|---|
| At least three dimensions for every perturbation | Guaranteed on the closed ball of radius 0.07892. An unconditional finite upper bound remains open. |
| Maximum dimension exactly three for every perturbation | The supremum is at least 0.07892 and strictly below 0.3443. A fourth dimension first occurs at a distance strictly between 0.24342 and 0.3443. |
| Linear independence of the four products and identity | Sharp threshold characterized by five support equations. The threshold is strictly between 0.720647187049608065004 and 0.720647187049608065006. Independence fails at the threshold for some pair. |
| Fixed polynomial certificate | Passes at 0.07892. At 0.07894 one auxiliary endpoint polynomial is negative in an explicit direction. |
| Fixed outward test | A concrete pair strictly inside 0.0931 makes this inequality fail, yet admits an exact qutrit code. |

An interval for a sufficient test is specific to the chosen data and estimates. Neither a larger code nor a dependent product family demonstrates the absence of a three-dimensional code.

## Recheck from this directory

Use Python 3.10+ without optimization flags. The reference run used Python 3.14.11, NumPy 2.4.2 and SciPy 1.17.1. Only the optional stress test requires SciPy. The scripts read the supplied local files and need no network, optimizer service, gated dataset or GPU.

```sh
python -B certificate.py
python -B interpolate.py
python -B rank.py
python -B cover.py
python -B boundary.py
python -B bracket.py
python -B limits.py
python -B search.py
```

* Sections 2–5 use `frame.json` and `factor0.csv`, `factor1.csv`. The first two programs use NumPy for array operations. They test the frame and coefficients separately by direct expansion and exact interpolation at the reference parameter 0.07868. Run `limits.py` as well to verify the transfer to 0.07892. The small fixed-width matrix product has an explicit overflow check.
* Section 6 uses `rank.py` and `rank4.json`. Sections 7–8 use `bracket.py` for the narrow interval, and `cover.py` with `boundary.py` for the root characterization. These four programs use the Python standard library. Floating point in the cover only suggests multipliers. Integer tests decide every exclusion. The bracket program is self-contained.
* Section 10 uses `limits.py`, `witness.json` and routines from `certificate.py`. The test uses exact arithmetic. The input table in `sites.py` agrees with the embedded copies in the independent programs.
* `search.py` is an optional floating-point stress test with 192 starts. Last digits may vary. Sampling contributes no universal bound.

Check the SHA-256 entries with `sha256sum -c SHA256SUMS` on systems with coreutils. The manifest covers all other files here. For a local typeset copy, run `pdflatex -no-shell-escape radii.tex` twice in a copy of the folder with TeX Live, Palatino and Helvetica. PDF metadata may differ.

This is a written, computer-assisted proof. No claim of Lean verification, external acceptance of these new results, or a solution of the universal two-error problem is made. OpenAI Codex assisted with research, computation, drafting and internal review.

Text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original Python code is licensed under [Apache-2.0](LICENSE-APACHE-2.0.txt).
