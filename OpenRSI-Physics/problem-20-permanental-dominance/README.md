# Three quantitative permanental-dominance margins beyond the squarefree certificate bound

Yohtaro Soga · Independent researcher

Five unit vectors in the real plane determine a Gram matrix of their scalar products. For each of three symmetries of the five indices we ask how small the permanent minus the corresponding symmetry-weighted sum can be. The intervals below enclose the three minima. Their upper endpoints have been rounded upward.

| Case | Lower endpoint | Upper endpoint |
|---|---:|---:|
| Cyclic group, trivial character | 6.54832276 | 6.548322786366 |
| Dihedral group, trivial character | 5.57252943 | 5.572529457881 |
| Affine group, quadratic character | 4.83566567 | 4.835665691036 |

Each lower bound uses a positive multiplier and a positive-definite rational matrix. For the original polynomial without a multiplier, a different rational matrix certifies that every polynomial sum-of-squares representation has a strictly lower attainable margin. An explicit set of five planar directions supplies each upper bound. The proof includes zero vectors and vertical chart directions and extends to arbitrary real positive-semidefinite matrices of rank at most two by rescaling. [Proof and exact fractions](proof.md) · [Independent audit](independent-review.md)

## Reproduce the mathematical results

From this folder with Python 3.10 or newer, run the following with assertions enabled. Each command uses the standard library. The first command accepts a different output location through its last argument.

~~~console
python -B certificates/audit_lifts.py certificates --output audit-local.json
python -B certificates/audit_negative_controls.py certificates
~~~

The first command regenerates all three polynomial identities, positivity tests, dual ceilings, physical upper bounds and seven input digests. Compare audit-local.json with [the recorded result](certificates/lift-audit.json). The second detects six intentionally altered inputs made in memory. [Execution record and numerical reconstruction procedure](log.md)

## Reproduce the benchmark score

The [six-case input](submission/proof.json) uses the official squarefree bases. Its local verdict is valid, level A, milestone L4, score 100. All 23 previously published runs for this problem already earned L4 and 100. The stronger three intervals require a separate exact audit. The benchmark score gives no assessment of these intervals. [Local checker output](check_output.txt) · [Public scalar comparison](public-run-comparison.json)

On Linux with the official Problem 20 package, replace TASK_PACKAGE and MATERIALS below by the respective directory paths. The checker in the public benchmark package requires access approval. No organizer source files are distributed in this folder. [Official task index and package instructions](https://github.com/OpenRSI-Foundation/openphysics-bench) · [Problem 20](https://openrsi.foundation/openrsi-physics/#task-lieb-permanental-dominance)

~~~console
python3 -I TASK_PACKAGE/tests/check.py MATERIALS/submission
~~~

The literature comparison includes earlier general zero-margin results and all published run margins at the specified revision. [Sources and priority](literature.md)

## License

Yohtaro Soga's manuscripts, work log and original numerical certificates are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The original Python verification code is licensed under [Apache License 2.0](LICENSE-APACHE-2.0.txt). Public comparison records identify their originating sources.
