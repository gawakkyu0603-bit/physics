# Sharp Rayleigh-difference bounds for weighted wheel forests

**Yohtaro Soga · Independent researcher**

OpenRSI-Physics Frontier Problem 63 asks for a positive covariance between two edge indicators of a weighted random forest. We determine the sharp infimum of the signed Rayleigh numerator for each pair of edges on every wheel, with all rim activities fixed and the positive spoke activities free. The physical Rayleigh difference has nonnegative coefficients exactly for spoke pairs, rim pairs and incident spoke–rim pairs. For a modified model in which one additional cycle is allowed, we also determine the exact multiplier interval for negative correlation. The official forest question on general graphs remains open. [Full proof](weighted-wheel.md) · [Problem 63](https://openrsi.foundation/openrsi-physics/#task-frontier-arboreal-gas-correlation)

The derivation uses two-dimensional transfer matrices and a marked three-spoke-wheel minor. Bado supplied the multivariate transfer framework. Three-terminal replacement and finite-graph results imply the qualitative strict sign for ordinary weighted wheels. The opposite-edge coefficient on the four-vertex complete graph is also known. The manuscript gives explicit sharp bounds, an all-size pairwise coefficient classification and a sharp parameter range. [Literature and prior Issue comparison](priority-and-scope.md) · [Independent review and addendum](independent-review/independent-assessment.md)

The unchanged official checker evaluated the negatively correlated three-spoke wheel in the submission folder locally. The verdict was valid, level A, milestone L0, score 0. The official score applies to that graph. The positive-covariance examples in the modified model include a cycle outside the forest support. [Graph](submission/graph.json) · [Official checker output](check_output.txt)

## Reproduce the calculations

Run the following commands from this folder with Python 3.10 or later and assertions enabled. The first three use the standard library. For the independent matrix-identity audit, install SymPy in the local Python environment. The coefficient audit uses the standard library. [Work log and exact totals](log.md)

~~~console
python -B check_wheels.py
python -B symbolic_checks.py
python -B check_control.py
python -B independent-review/verify.py
python -B independent-review/verify_classification.py
~~~

On Linux, replace `TASK_PACKAGE` by the location of the official `task` directory to repeat its evaluation. That directory is available from the organizer under its own access conditions. The archived independent review records its original workspace-relative command. The two `independent-review/` commands above run the same programs in this release. [Official package at the tested revision](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-arboreal-gas-correlation/tree/84d6102856c51dd7769abd16c7276cad3ce3aaa4/task)

~~~console
python3 -I TASK_PACKAGE/check.py submission
~~~

## Licenses and attribution

Yohtaro Soga's manuscript, original data and documentation are licensed under CC BY 4.0. The original Python code is licensed under Apache-2.0. Metadata attributed to the organizer identifies its source and date. [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · [Apache License 2.0](LICENSE-APACHE-2.0.txt) · [Competition snapshot](official-and-issues.json)
