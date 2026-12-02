# An exact logical qutrit under arbitrary small changes in two errors

Yohtaro Soga · Independent researcher

This analytical supplement concerns the higher-rank part of [Physics Commons PC-273](https://openrsi.foundation/openrsi-physics/#commons/p/PC-273). Issue 29 treats the universal rank-two threshold. Here the rank is three and the guarantee is local in the two error matrices.

An explicit pair of diagonal errors acts on an eleven-dimensional space. Change each matrix independently by any complex matrix of operator norm at most 1/80000. Some three-dimensional code still corrects both perturbed errors exactly. The manuscript supplies the data and iteration for constructing that code. The error matrices need not commute. In the example the operator system has dimension five throughout the ball. It also has a trace-preserving physical realization using a third Kraus operator and a heralding flag in a doubled output space. A trace-preserving model with just two Kraus operators has a smaller product system, to which an earlier universal bound already applies.

The [general proof](transversality.md) establishes stability at generic diagonal critical-size configurations for higher ranks. The [quantitative example](ball.md) identifies the center, the norm, the guaranteed radius and a convergent iteration. Universality at rank three for every pair of errors in dimension eleven remains open. The official PC-273 V1 Lean proposition concerns rank two in dimension six. There is no request for a new official Lean verdict on this supplement.

## Reproduction

Use Python 3. The rational certificate uses only the standard library. The two floating-point demonstrations were tested with NumPy 2.4.2 and SciPy 1.17.1. Run each from this directory.

~~~text
python certify_radius.py
python check_local.py
python check_independent.py
~~~

[Recorded output](verification.txt) includes the fraction-only proof checks, a numerical example outside the guaranteed ball, and independent boundary examples. Floating-point residuals can vary slightly between installations. Definitions of the coordinates, norms and derivative appear in the quantitative example. See [work and attribution](log.md) for the literature comparison and internal review.

The text and recorded data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The Python code is licensed under [Apache-2.0](LICENSE-APACHE-2.0.txt).
