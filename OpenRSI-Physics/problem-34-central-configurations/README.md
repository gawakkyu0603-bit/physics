# Five collinear bodies force a reflection in central configurations with two bodies off the line

**Yohtaro Soga, Independent researcher.** Analytical partial result for OpenPhysics-Bench Problem 34, *Central configurations of 8 equal masses in the plane*. The geometric theorem excludes six-on-a-line configurations from the asymmetric sector. The threshold is sharp for Newtonian gravity over positive, potentially unequal masses. [Paper](paper.md) · [Literature and previous Issues](related-work.md) · [Research record](log.md)

The supplied eight-equal-mass control gives one local certificate with A/L0 and score 1.5. Previous work certified twenty. A proof that the twenty exhaust the configuration space remains open. [Original task](https://openrsi.foundation/openrsi-physics/#task-central-configurations-n8) · [Public-record comparison](public-comparison.json)

## Reproduce

Run from this directory with Python 3.10 or newer. The first command uses the standard library and compares all three generated JSON files with their archived contents in a temporary directory. The second also verifies the SHA-256 and runs the unchanged official checker, obtained from the task authors under their access terms.

~~~sh
python -B reproduce.py
python -B reproduce.py --checker /path/to/tasks/central-configurations-n8/tests/check.py
~~~

The organizer's optional records file was absent in our run. The checker used its built-in records version 22c4aadc39e9. The official result refers to the equal-mass eight-body interval box only. [Pinned checker source](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/90e6a6c0e595e4e8cb59c2e56ba37af9d165b251/tasks/central-configurations-n8) · [Hashes and verdict](checker-metadata.json) · [Original result line](official-verdict.txt)

For the independently authored interval check, install mpmath in the Python environment you use, then run the following command. The script uses interval arithmetic, explicit partial derivatives and a separately generated rational preconditioner. The optional discovery script scans candidate equal-height shapes using floating point. It writes four-collinear-numeric.json beside the script. The certificate itself uses fixed rational input and does not require that scan. [Independent assessment](review.md)

~~~sh
python -B central34_interval_review.py
python -B four_collinear.py
~~~

| Item | Contents |
|---|---|
| [verify_transverse.py](verify_transverse.py) · [transverse-lemma-check.json](transverse-lemma-check.json) | Exact identities for the critical-point quartic, its transformed coefficients and reciprocal symmetry. |
| [certify_four_collinear.py](certify_four_collinear.py) · [four-collinear-certified.json](four-collinear-certified.json) | Standard-library rational intervals, integer square roots and automatic differentiation certify the six-body threshold example. |
| [central34_interval_review.py](central34_interval_review.py) | Independent calculation for the same six-body example. |
| [make_reference_box.py](make_reference_box.py) · [submission/ccs.json](submission/ccs.json) | Three-radius Newton solve and full-dimensional interval box in the organizer's input format. |
| [verification.txt](verification.txt) | Local execution results and interpreter versions. |

## Attribution and reuse

Original manuscript, notes and original data © 2026 Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The original Python code is available under [Apache License 2.0](LICENSE-APACHE-2.0.txt). Public benchmark facts and third-party references retain their original attribution and terms.
