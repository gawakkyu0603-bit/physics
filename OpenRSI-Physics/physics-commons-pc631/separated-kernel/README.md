# PC-631 · Sharp separated-point bounds

Yohtaro Soga, Independent researcher. Analytical supplement for the stationary energy covariance of the harmonic chain. Read [the paper](manuscript.md) for the normalized operator, sharp scalar bound, and sharp determinant inequalities. [Sources](sources.md) identify the preceding results. [A separate reviewer](review.md) derives the same kernel by an ordinary Neumann resolvent.

## Reproduce the numerical checks

Run from this directory with Python 3.10 or later. `python -B audit_631.py` uses only the Python standard library. It starts from the cosine series and tests three determinant orders at three scales and three physical-diagonal cases. `python -m pip install mpmath==1.3.0` supplies the dependency for `python -B verify.py`, which compares polylogarithms with quadrature at three exponents and includes coincident sites and a pinned endpoint. Sample outputs are in [verification.txt](verification.txt). These are numerical cross-checks of the proofs. No new full-target Lean certificate is claimed.

Text and numerical data © 2026 Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Python programs are licensed under [Apache-2.0](LICENSE-APACHE-2.0.txt). OpenAI Codex assisted with the derivation, software, independent audit and writing.
