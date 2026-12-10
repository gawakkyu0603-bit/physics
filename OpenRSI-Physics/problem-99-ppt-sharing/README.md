# Problem 99 · Finite sharing from a product kernel

Yohtaro Soga, Independent researcher.

The [paper](paper.md) proves a finite-receiver obstruction for an arbitrary unextendible family of product vectors in the kernel of a state. It gives exact two-qutrit sharing limits and an example with linearly dependent local vectors. The [source comparison](sources.md) identifies the previous OpenPhysics-Bench ten-output result. The [independent review](review.md) addresses the proof, numerical comparisons and earlier scientific claims.

## Reproduction

The following original programs use the Python 3 standard library and reproduce exact small-system checks using integers and rational numbers.

    python -B check_full_spark_bound.py
    python -B audit_99_tiles.py
    python -B audit_99_input_rank.py

The [verification log](verification.txt) records their outputs. A fourth original script independently evaluates the quantitative bound on the previous OpenPhysics-Bench reference pair. To repeat that check, obtain the original baseline certificate under the benchmark's terms and supply the local path.

    python -B verified_99_reference.py path/to/best_run/submission/certificate.json

The input belongs to the benchmark. The program reads it separately and uses no packaged copy. Its verification target is a ten-output bound, whereas Problem 99 requires a two-output witness. [Pinned OpenPhysics-Bench reference](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-ppt2-antidegradable/tree/a9152594ba724417e5c7598fbabfbe3b43401b8a).

## Official checker control

The [submitted checker input](submission/certificate.json) represents two copies of a two-dimensional dephasing channel. Its unnormalized Choi operator is the sum of the projectors onto the basis states 00 and 11. This is a fresh, elementary control. The official checker returned valid, level A, milestone L0, score 0. That verdict confirms the physical constraints on the control. The analytical sharing results are proved in the paper. The letter A is the checker's output field and does not express an expert rating of those theorems. [Control verdict](control-verdict.json).

To repeat the control with an authorized copy of the original checker on a POSIX system, run

    python3 path/to/task/check.py submission

A file-integrity list, a sanitized verification record and licenses accompany the paper. Text and original data are licensed under CC BY 4.0. Original programs are licensed under Apache-2.0. Sources cited in the paper retain their own licenses. [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · [Apache-2.0](LICENSE-APACHE-2.0.txt).
