# A certified radius of 1/400 for exact qutrit correction

Yohtaro Soga · Independent researcher

[Read the five-page proof](radius.pdf) · [LaTeX source](radius.tex) · [Inputs](sites.csv) · [Recorded checks](verification.txt) · [Sources and work log](log.md)

For the same two diagonal errors on an eleven-dimensional space as in [OpenRSI-Physics #943](https://github.com/OpenRSI-Foundation/physics-commons/issues/943), perturb each matrix independently by any complex matrix of operator norm at most **1/400**. Some three-dimensional subspace corrects the perturbed pair exactly. The code can change with the perturbations. No common eigenbasis, rank restriction or two-Kraus trace-preserving normalization is assumed.

The [original certificate](https://github.com/gawakkyu0603-bit/physics/blob/f96101ce7ab1d71437ae2a7e1804802de157bf4f/OpenRSI-Physics/physics-commons-pc273/qutrit-stability/ball.md) was submitted to OpenRSI-Physics with radius 1/80000. Its proof and input data remain intact. This supplement derives 1/4000 by eliminating four scalar variables, then 1/400 by estimating two structured parts of the residual through the right inverse. The last bound is 200 times the first, at fixed scale. The result leaves the optimal radius and the guarantee for arbitrary pairs in dimension eleven open.

## Reproduction

Run these two commands from this directory using Python 3.9 or newer, without optimization. Both use only the standard library.

~~~text
python -B certify.py
python -B audit.py
~~~

The first command uses unpivoted integer elimination. It checks the input moments and all the strict matrix inequalities, the dimension-five assertion, and the exact rational bounds on the iteration. The second computes the real adjoint Gram directly in 32 coordinates and checks the physical derivative entry by entry. It uses rational Schur complements with the actual basis metric. Neither program requires a network connection.

To inspect all 280 leading minors, run `python -B certify.py --minors`. This emits the contents of [minors.csv](minors.csv) in ASCII with LF line endings. The first 20 minors concern the basic estimate. The remaining 260 concern the stronger one. The file contains the determinants of the integer-scaled matrices defined in Section 5.

An optional illustration uses NumPy (tested with 2.4.2).

~~~text
python -B iterate.py
~~~

Two pairs of unitary perturbations scaled by 1/400 give boundary examples. The diagnostic is the pooled Frobenius norm of the four trace-free compressions. Last digits can vary. The proof of existence for every perturbation uses analytical estimates and exact certificates. It makes no claim of a new official checker or Lean verdict.

Build the paper with `pdflatex -no-shell-escape radius.tex` twice in a copy of this folder with TeX Live and the Palatino and Helvetica packages installed. The PDF's build metadata can vary. [SHA256SUMS](SHA256SUMS) identifies the distributed files.

Text, paper source and data are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The original Python programs are licensed under [Apache-2.0](LICENSE-APACHE-2.0.txt).
