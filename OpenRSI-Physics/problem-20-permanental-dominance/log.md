# Work log and reproduction record

## 3 December 2026

Started from the six fixed subgroup characters and the organizer's definition of the real planar Gram problem. The preliminary BFGS search parametrized unit vectors by angles, fixed the first angle to zero, and summed the weighted cosine products over permutations. It used 55 starts per case, NumPy seed 228 and analytic gradients. This search suggested upper witnesses. We approximated the tangents by fractions with denominators at most 1200. Exact rational evaluation of every permutation produced the final physical upper bounds. A local minimum from the numerical search alone supplies no proof of a lower bound.

First solved for squarefree Gram matrices. That basis reproduced a valid six-case full score, but for C5, D5+ and F20_2 its best numerical margins lay visibly below the angle-search test values. Rational moment functionals later proved that the separation is intrinsic to this basis. Additional tests used a positive factor on one or two variables before the final three-factor calculation. The published 54-dimensional matrices use the same three factors in each case. Smaller exploratory matrices are unnecessary for the final proof.

## How to reconstruct the witnesses

1. Build the order-five permutation polynomial in the manuscript. Multiply it by the three indicated factors. Enumerate the basis in lexicographic exponent order with per-coordinate degrees (2,2,2,1).
2. Collect unordered Gram entries by the sum of their exponent vectors. A diagonal entry has multiplicity one and an off-diagonal entry multiplicity two. In each group reserve the first pair when ordered by increasing larger index, then increasing smaller index. Express that entry in terms of the polynomial coefficient and all other entries of the group. Split the linear matrix inequality into even and odd total-degree blocks. Cross-block entries vanish by the common sign symmetry.
3. Maximize the margin numerically by semidefinite programming. Discovery used NumPy 2.2.6 and CVXOPT 1.3.2. For the 54-dimensional search, round the free entries to multiples of 10^-12 and choose the rational margin two units of 10^-8 below the value truncated to eight decimal places. Recover the reserved entries by exact rational subtraction. Check every coefficient and pivot. Small variations of the floating solver can give equivalent rational certificates with different entries. The supplied matrices and hashes identify the precise proofs here.
4. For the squarefree dual, assemble the positive-semidefinite numerical dual blocks. Group their entries by the sum of exponents, average representatives in each group, round each moment to a multiple of 10^-9 and add 10^-7 to each all-even moment. This adds a multiple of the identity to the squarefree moment matrix. Recompute its definiteness, normalization and upper quotient over the rationals.
5. An independent Codex subagent implementing verification started from the subgroup definitions. It generated polynomial coefficients by choosing coordinate terms on permutation edges. Its verifier checks every matrix before applying the positive multiplier and reconstructs the physical upper examples as Gram matrices with integer or rational coordinates. The three final Gram matrices have 54 positive pivots apiece. The three moment matrices have 16 positive pivots apiece.

## Official program and independent local rerun

On Linux with CPython 3.12.3 the unchanged Problem 20 checker evaluated the six squarefree certificates. Its SHA-256 is 9fed5beab6180671a4eeb438227c2d927bcbb136d6572839f7c144aea6d6c24e, matching the checker hash in the 23 public verdicts. The input SHA-256 is 81a38427b33ad9fd309d280911d8761d5e4a6d6d46cb98bc740afbeb8df82667. The full output is [check_output.txt](check_output.txt). The program used its built-in records revision ea0477310eac.

~~~console
python3 -I TASK_PACKAGE/tests/check.py MATERIALS/submission
python -B certificates/audit_lifts.py certificates --output audit-local.json
python -B certificates/audit_negative_controls.py certificates
~~~

The two independent commands were run from the packaged materials with CPython 3.14.7. The newly generated JSON was byte-identical to [the audit record](certificates/lift-audit.json). Their stdout follows.

~~~text
C5 163708069/25000000 rank 54 dual rank 16 ceiling 6435824435/1000001601 physical upper 8601505265236519601388307/1313543260748543842332050
D5+ 557252943/100000000 rank 54 dual rank 16 ceiling 5360171226/1000001599 physical upper 92543129902605417123544585/16607023902175674387380473
F20_2 483566567/100000000 rank 54 dual rank 16 ceiling 22195565/5000008 physical upper 10940341706924848103194977/2262427224281767710589682
rejected wrong target coefficient
rejected indefinite Gram
rejected asymmetric Gram
rejected incorrect dual quotient
rejected indefinite moment matrix
rejected incorrect physical witness
~~~

The local archive check also compared all 23 published score-and-margin records against the public sources after witness construction. The benchmark comparison and the organizer Issue lookup are time-stamped in [public-run-comparison.json](public-run-comparison.json). The independently checked mathematical brackets and the official six-case score are reported separately in [the manuscript](proof.md) and [the checker output](check_output.txt).
