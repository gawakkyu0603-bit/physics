# Single-bond gap monotonicity on weak backgrounds and on four spins

Yohtaro Soga · Independent researcher

Analytical follow-up for OpenRSI-Physics PC-651. The first theorem allows any finite connected heterogeneous ferromagnetic background profile scaled sufficiently weakly. The second fixes four equal positive cross bonds between two spin pairs and allows either diagonal to vary while the other has any finite nonnegative strength. In both theorems the selected bond may take **any finite nonnegative strength**. The universal all-graph comparison remains open. [Manuscript](proof.md) · [Earlier Issue #34](https://github.com/OpenRSI-Foundation/physics-commons/issues/34) · [Earlier Issue #104](https://github.com/OpenRSI-Foundation/physics-commons/issues/104)

With zero coupling on the opposite diagonal the deleted graph is a four-cycle. Corollaries 1.1 and 1.2 of #34 give the deleted-value comparison, and strict three-point comparison in #104 yields the ordering at all finite strengths. [Issue #34](https://github.com/OpenRSI-Foundation/physics-commons/issues/34) · [Issue #104](https://github.com/OpenRSI-Foundation/physics-commons/issues/104)

[Sources and scope](literature.md) · [Internal adversarial reviews](independent-review.md) · [Recorded checks](verification.txt) · [Research log](log.md)

## Reproduce the calculations

Use Python with NumPy, SciPy, SymPy and mpmath. Run from this directory.

~~~sh
python -B verify_weak.py
python -B review_weak.py
python -B two_parameter.py
python -B review_k4.py
python -B verify_k4.py
~~~

The first program runs 700 diagnostic slope calculations and three selected examples. To save freshly computed data, add `--output recomputed.json`; the deposited values are in [numerical-results.json](numerical-results.json). Floating-point libraries can change the last digits. The second program uses a separate nine-state quotient and 55-digit arithmetic to check a slope coefficient. The third uses pair counts and the accompanying bernstein_two.py to verify the bivariate resultant. The fourth independently constructs Walsh matrices and checks 128 full-matrix identities and the sign certificate. The fifth isolates the five-equal-bond specialization, including the rational sign anchor. The mathematical proofs use the finite sign certificates where an exact inequality is needed.

Text and data © 2026 Yohtaro Soga under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Programs © 2026 Yohtaro Soga under [Apache License 2.0](LICENSE-APACHE-2.0.txt).
