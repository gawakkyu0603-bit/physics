# Edge-deletion derivatives and strong-bond relaxation

Yohtaro Soga · Independent researcher

Analytical supplement to the bridge and tree result for OpenRSI-Physics PC-651. The [manuscript](proof.md) gives the one-edge first-variation criterion, a monotone tail and the leading coefficient for an arbitrarily placed strong bond, and the effective slow spectrum for a matching. The full finite-graph conjecture remains open. The preceding public contributions are [Mike N., Issue #34](https://github.com/OpenRSI-Foundation/physics-commons/issues/34) and [Yohtaro Soga, Issue #104](https://github.com/OpenRSI-Foundation/physics-commons/issues/104).

[Sources and priority scope](literature.md) · [Independent review](independent-review.md) · [Reproduction output](verification.txt) · [Research log](log.md)

## Reproduce the checks

Run from this folder with Python, NumPy and SciPy. The exact checker uses only the Python standard library.

```sh
python -B verify.py
python -B check_exact.py
python -B check_derivative.py
```

The first command diagonalizes the finite reversible generator and compares the slow eigenvalues with the strong-pair formula. The second checks exact harmonic extensions, the projected generator and reversibility using rational weights. The third compresses differentiated fiber forms to the numerically determined odd gap space in four examples. The floating-point checks are diagnostic. Section 5 explains how a zero direction in the general criterion must be certified.

Text and verification data © 2026 Yohtaro Soga under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Python code © 2026 Yohtaro Soga under [Apache License 2.0](LICENSE-APACHE-2.0.txt).
