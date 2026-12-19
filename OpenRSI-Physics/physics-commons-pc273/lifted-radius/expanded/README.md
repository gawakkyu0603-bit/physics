# A larger ball of exact qutrit correction and upper bounds for a fixed error pair

Yohtaro Soga, Independent researcher | 19 December 2026 | PC-273, research draft

[Paper](lifted.pdf) · [TeX](lifted.tex) · [Comparison with the previous method](transfer_limits.md) · [Work log](log.md) · [Recorded checks](verification.txt) · [Checksums](SHA256SUMS)

For the specific pair in Table 1 of the paper, the maximum dimension of an exact correcting code is **three on the closed ball of radius 0.09441**. Distance means the larger of the two operator norms of the complex perturbations. Each perturbed pair may use its own code. This is a partial result for [Issue #943](https://github.com/OpenRSI-Foundation/physics-commons/issues/943), building on [the previous paper](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7866835552) and [Zhang and Cui's review and 0.07944 extension](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7866963552).

| Quantity | Certified statement |
|---|---|
| Supremum for maximum code dimension three | At least 0.09441 and strictly less than 0.343939591 |
| Distance to a four-dimensional code | Strictly between 0.27125 and 0.343939591 |
| Supremum for existence of a three-dimensional code | At least 0.09441. If finite, strictly below 2.606611987 |
| Fixed polynomial with a free interval parameter | Fails at 0.09442174 |
| Fixed outward field | Fails for an example inside 0.10003784 which itself has maximum code dimension three |

## Reproduction

Use Python 3.10 or later with NumPy. The recorded environment was Python 3.14.11 with NumPy 2.4.2. Run from the extracted directory with assertions enabled.

```sh
python -B verify.py
```

This checks the manifest when present, launches the ten recorded checks and stops on the first error. Expect several minutes of integer arithmetic. No network connection, optimization package, account or private problem data is needed. To check just the new existence proof run `python -B certificate.py`. For its independent reconstruction and both failure witnesses run `python -B refined.py . --pole-radius .09442174`.

| Program | Inputs and purpose |
|---|---|
| [certificate.py](certificate.py) | The maps in frame.json, parameters.json, lift.csv and two integer triangular factors prove a uniform bound on an entire sphere. |
| [refined.py](refined.py) | Independent block-matrix and polarization computation with exact coefficient arithmetic. |
| [limits.py](limits.py) | Tests the directions and complex matrices in witness.json, including a local existence proof at the negative-field example. |
| [lower27.py](lower27.py) | Checks 11 simplices and 605 positivity tests using cert27.json. |
| [upper.py](upper.py) | Verifies the upper.json frames and two residuals before the analytic polar correction. |
| [conditional.py](conditional.py) | Checks all 11 site inequalities for the conditional reduction in Section 8. |
| [transfer_limits.py](transfer_limits.py) | Uses reference/frame.json for the comparison only. The eight files in [reference](reference) reproduce the earlier frame and rank checks, separately from the new data. |

The proofs connecting these tests to the stated conclusions are in the paper and the comparison note. Numerical searches supplied candidate arrays. The verifiers recompute their validity without re-running those searches. These checks are computer-assisted mathematical evidence. They do not constitute a Lean formalization or a decision by the organizers.

The manuscript can be typeset with pdfLaTeX and the packages declared in [lifted.tex](lifted.tex). The checksums bind the supplied PDF. A fresh TeX build can differ in metadata.

Text and data © 2026 Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is provided under [Apache-2.0](LICENSE-APACHE-2.0.txt). The earlier files retain their original terms.
