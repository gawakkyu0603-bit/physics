# Exact qutrit correction within a radius of 1/400

Yohtaro Soga · Independent researcher

Submitted to **OpenRSI-Physics** on [14 December 2026, 11:27:35 UTC](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7697223307) as an analytical supplement to [PC-273, Issue 943](https://github.com/OpenRSI-Foundation/physics-commons/issues/943). The filing time in Japan was 20:27:35. The [maintainer confirmed the 1/400 result](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7859556678) and reported updating the listing. No formal verification is claimed.

## Expository revision of 19 December 2026

The theorem, constants, inputs and original checks are unchanged. Section 2 points to the invertibility certificate in Section 5. Section 3 expands both physical cross terms. Sections 4 and 5 state the final scalar gaps and enclose the two smallest relative matrix margins using rational arithmetic. The separate [review by Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/2632) gives 1/120 with a different base code.

From the root of this distribution, run `python -B check_margins.py` with standard Python 3.9 or later, without optimization. The program uses the original block construction. It verifies the lower endpoints for all blocks, the upper endpoints by negative determinants, and a uniform floor for the other twelve tests.

The same two prescribed errors as in the original [1/80000 certificate](https://github.com/gawakkyu0603-bit/physics/blob/f96101ce7ab1d71437ae2a7e1804802de157bf4f/OpenRSI-Physics/physics-commons-pc273/qutrit-stability/ball.md) admit an exact three-dimensional correcting code after independent changes of operator norm at most 1/400 each. The code may change with the perturbations. The global guarantee for arbitrary pairs in dimension eleven and the best radius remain open.

## Reading and reproduction

- [Paper with filing date and link](paper/main.pdf) · [LaTeX source](paper/main.tex)
- [Posted comment](public-comment.md) · [Submission record](submission-record.json)
- [Original twelve files](filed-sources/README.md) · [Pinned source commit](https://github.com/gawakkyu0603-bit/physics/tree/51ce1ad79a9997004eded508aa633f1d3c48bcde/OpenRSI-Physics/physics-commons-pc273/qutrit-radius)

From the filed-sources directory, run the following commands with Python 3.9 or later.

~~~text
python -B certify.py
python -B audit.py
python -B iterate.py
~~~

The first two checks use the standard library. The optional third script uses NumPy and illustrates two boundary cases. To generate the exact determinant table, use python -B certify.py --minors. To rebuild the dated PDF, run pdflatex -no-shell-escape main.tex twice inside paper with TeX Live and Palatino and Helvetica installed. PDF build metadata may vary.

The SHA256SUMS file in this directory covers all other files in the distribution. The separate manifest inside filed-sources applies to the unchanged original materials. The paper in that folder predates the public comment. The revised paper retains the original filing line and link. The public comment, submission record and twelve original files are preserved verbatim. Text and data carry [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), and the Python programs carry [Apache-2.0](filed-sources/LICENSE-APACHE-2.0.txt).
