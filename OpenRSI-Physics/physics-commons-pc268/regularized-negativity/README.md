# Relative entropy at fixed two-qubit negativity under regularization and measurement

**Yohtaro Soga · Independent researcher**

This analytical supplement to [OpenRSI-Physics PC-268](https://openrsi.foundation/openrsi-physics/#commons/p/PC-268) concerns two-qubit negativities and entanglement across a bipartition. The principal question is whether states lying above the sharp one-copy lower bound can reach it after using correlated comparison states across many copies. At positive negativity, only states locally equivalent to Bell-diagonal states attain that bound after regularization. A less restrictive class attains it when only one-copy measurements are used.

## Manuscript

1. [Marginal-negativity bound and attaining examples](proof.md). Any number of possibly correlated pairs can be considered. The same sharp lower sum holds for the Rains and two relative-entropy measures.
2. [All finite correlated equality states](finite-equality.md). This construction applies when each marginal negativity is strictly between its endpoints.
3. [Regularized minimizers and a quantitative two-copy gap](regularized-equality.md). This classification is for an individual two-qubit state repeated independently.
4. [One-copy measured minimizers](measured-equality.md). An explicit optimizer and a full-rank example distinguish one-copy and regularized behavior.

The [accepted contribution](https://github.com/OpenRSI-Foundation/physics-commons/issues/4#issuecomment-7379776037) concerned the earlier single-copy lower envelope. The companion [Issue #21](https://github.com/OpenRSI-Foundation/physics-commons/issues/21) studies its upper counterpart. The [literature comparison](literature.md) also explains the separate local boundary result in [Issue #83](https://github.com/OpenRSI-Foundation/physics-commons/issues/83). [Independent review](independent-review.md) · [Research log](log.md)

## Reproduce the numerical checks

Use Python 3 and NumPy. Run these commands from this directory. Each script asserts its checks. The first, second and fourth commands also regenerate their JSON records. Floating-point last digits can vary by platform.

```sh
python -B stress.py
python -B strictness.py
python -B rotated_two_copy.py
python -B verify_measured_equality.py
```

[Marginal stress test](stress-results.json) · [Explicit perturbations](strictness-results.json) · [Complex rotated frames](rotated-results.json) · [Measured optimizers](measured-equality-check.json)

Manuscript, prose and output data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](LICENSE-APACHE-2.0.txt).
