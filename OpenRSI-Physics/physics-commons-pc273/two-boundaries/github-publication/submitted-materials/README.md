# Two boundaries for exact qutrit correction in dimension eleven

Yohtaro Soga · Independent researcher · [PC-273](https://openrsi.foundation/openrsi-physics/commons/p/PC-000273/)

For the unscaled pair in [#943](https://github.com/OpenRSI-Foundation/physics-commons/issues/943), every independent perturbation of operator norm at most 0.116621 per error leaves maximum code dimension exactly three. [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/8491) previously proved 0.09445. The least distance to any four-plane code lies strictly between 0.2740396030 and 0.342201610970707662612856074849. The optimal robustness radius and the exact worst-case dimension remain open.

## Reading order

[Overview and attribution](solution.md) · [Work record](log.md) · [Reviews](audit.md) · [Check output](check-output.txt)

1. [Closed ball and fixed-test limit](three/proof.md). Two regions, phase selection and a sheared metric.
2. [Structure](structure/structure.md). Support contacts, local curvature and continuous selection.
3. [Excluding a fourth dimension](exclusion/proof.md). A simplex and a finite cover.
4. [Closer four-plane codes](four/proof.md) and [analyticity](four/analytic.md). Disjoint supports and their relaxation.
5. [Arbitrary errors](defect/proof.md), [scalar-compression input](defect/input.md) and [prior work](defect/prior.md). A simultaneous rank-one defect.

## Reproduction

Use Python 3.14, NumPy 2.4 and python-flint 0.9.0, with assertions enabled. From this directory run

~~~text
python -B check.py
~~~

No network access, optimization solver, or exploratory data are needed after installing the dependencies. The driver runs the eleven commands listed in check-output.txt in their corresponding folders. For just the new three-dimensional guarantee run python -B shear.py in three/. The other Python files there supply imported routines. Legacy standalone entry points in those helper modules concern earlier tests and are not part of the reproduction procedure. The two large CSV files are integer factors for the final certificate. The optional check of the switch obstruction uses shear_upper.py. The analytic proofs and scope of each check are in the papers. No official Lean checker verdict is claimed.

For file integrity run sha256sum -c SHA256SUMS in this directory. Text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](LICENSE-APACHE-2.0.txt). Referenced work remains under its own terms.
