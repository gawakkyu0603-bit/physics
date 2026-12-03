# Kochen–Specker configurations near the Conway–Kochen alphabet

Yohtaro Soga · Independent researcher · 3 December 2026

The [paper](proof.md) proves that a vertex-critical KS set with exactly two indispensable outside rays relative to the 49-ray height-two integer pool has at least 34 rays. The [witness](rays.json) attains 34 and has intrinsic distance two after optimizing over common rotations. This is a partial result for [PC-322](https://openrsi.foundation/openrsi-physics/#commons/p/PC-322).

## Reproduce the complete finite proof

With Python 3.10 or newer, run the following command from this directory. Only the Python standard library is required. The verifier reconstructs exact projective geometry, checks every coloring in both finite certificates, proves the cardinality constraints by branching on cuts, and tests the witness before and after every single-vertex deletion.

~~~sh
python -B check_result.py
~~~

[Expected output](verification.txt) · [Geometric and witness checks](check_result.py) · [Cardinality checker](validate_certificate.py) · [153 colorings for the 33-ray exclusion](irreducible-33.json) · [129 colorings for the 30-ray exclusion](pair-30.json)

## Reproduce the official construction check

Download the official [PC-322 task](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9/tasks/PC-000322). In an environment with Python and SymPy, run the official program with an absolute path to the directory containing this README and `rays.json` as its sole argument.

~~~sh
python -I /path/to/PC-000322/tests/verifier/check.py /path/to/physics-commons-pc322
~~~

The official Linux wrapper returned valid=true, level A, milestone L1 and objective 34. The unrestricted construction record is 31. The [verification record](verification.txt) distinguishes the two certificates for the restricted lower bounds from the official check of the 34-ray witness. [Research log and priority comparison](log.md)

OpenAI Codex assisted with derivation, literature searches, programming, drafting and review. Text and data use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The Python programs use the [Apache License, Version 2.0](LICENSE-APACHE-2.0.txt).

The [independent review](independent-review.md) records a second geometry enumeration, an independent SAT formulation, the 34 witness deletion checks and the quantifier clarification incorporated in the paper.
