# Research record for the explicit gap appendix

All times below are UTC on 2026-12-31.

* 13:25–13:28. Compared the [question](https://github.com/OpenRSI-Foundation/physics-commons/issues/15879), [Cao's #16106 proof at commit 4dec2cc](https://github.com/gitchw/physics-commons-contributions/blob/4dec2cc3984589d2e5ebd0f03fb569eae4a77aa1/pc91621/proof.md) and [Umekawa, Ono and Wen](https://arxiv.org/pdf/2612.45218), especially Lemmas 4.6, 5.10 and §§5.5–5.6. Cao establishes the finite case and three infinite-dimensional sufficient conditions. The variable measured total in the curvature argument does not itself yield the prescribed unit for arbitrary systems.
* 13:29–13:35. Checked the bounded-asymmetry argument and constant-width examples. A Hilbert mass-zero norm alone does not ensure that the centers of maximal chords allow transfer of a disk. The stronger constant-width example excludes disk transfer, although another fixed finite body still works for that example.
* 13:36–13:39. Developed a separate fixed-dimension obstruction using orthogonal cubic terms and limiting angular measures. The uniform construction in the accompanying rigidity theorem is stronger. The present quantitative appendix uses that theorem's operators, support function and six-function idea.
* 13:39–13:43. Replaced the limiting six-function argument with exact interpolation of absolute values by trigonometric tents on an equally spaced angular grid. Estimated the errors in near-closure under coordinate absolute value, then in the two operator compressions. The resulting intrinsic base norm factor is $1+1/(2^{4096}-1)$, uniform over finite dimensions. No optimality claim is made.
* 13:43. Ran the standard-library scalar check in both ordinary and optimized Python. The results agreed. The program checks the rational inequalities in the quantitative appendix. It does not prove the analytic estimates or enumerate the angular grid.

To reproduce the numerical checks, run `python -B check.py` in the directory containing this record. The expected output appears in `check_output.txt`.

This is a quantitative distinction between hypotheses and approximation methods. It does not establish the unrestricted existence of steering.
