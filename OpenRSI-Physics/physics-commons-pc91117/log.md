# PC-91117 research and verification record

**27 December 2026, UTC.** The proposed result is a computer-assisted proof of both parts of [Issue 9834](https://github.com/OpenRSI-Foundation/physics-commons/issues/9834). The proof also gives uniqueness for each pair of parameters and the state at the transition itself. The only finite certificate is the integer comparison for Section 8. The original physical claim is about minimizers of the specified constrained energy, with slope and composition prescribed at infinity.

## Selected milestones

| UTC | Record |
|---|---|
| 06:37–06:39 | Read the accepted problem and [pinned source](https://github.com/DelicateNorman/membrane-sleeve/tree/688e33cfb566bdd72997f938273eac84ad0c3d87), including the full text, guide, constants and two numerical formulations. Changed independent variable to the composition and compared $Q/\dot u$ with the planar ratio. This gives strict exclusion at every finite radius for $\kappa\ge K$. |
| 06:39–06:42 | Consulted the live issue and related fixed-catenoid questions. Inverted both monotone fields in conformal time and derived the joint convexity formula (7). Checked the allowed interpolation, contact interval, endpoints, strictness and continuity under changes of parameters. |
| 06:42–06:48 | Developed the variation at fixed field levels. Wrote the initial comparison and uniqueness proof. Direct numerical continuation showed that a candidate ordering of the radius at fixed composition is unreliable on the far tail at small stiffness. The proof does not assume that ordering. |
| 06:48–06:54 | Replaced that comparison with the quadratic form (12). Rechecking against the first integral exposed the mixed term $2qRW$, which was missing in a preliminary form. Derived the corrected Riccati equations, the strictly positive lower residual and the upper-matrix inequality. Used truncated numerical solutions to explore plausible matrix bounds. |
| 06:54–06:58 | Completed the square in the upper residual. Introduced $\sigma=\sqrt v$, the bounded variable $h=\sigma/F$, and three parameter ranges. Numerically selected piecewise affine upper-matrix coefficients and implemented an independent integer certificate for the inequalities. The initial box touching $\sigma=h=0$ needed the admissible choice $k=1$ to remove a zero denominator. After that change all three ranges passed. |
| 06:58–07:01 | Established the compact-limit argument for the matrix, the one-sided sign near the waist and the bounded-tail uniqueness needed to identify the linearized solution. Wrote Sections 5–8 with the exact conditions on each box. |
| 07:01–07:03 | Added the normalized difference argument on the shifted free portions and the two endpoint estimates. The latter recover the proposers' earlier signs directly. Checked that an infinitesimal time translation cannot be a normalized limiting direction of distinct minimizers with the same limiting waist variation. |
| 07:03–07:04 | Reran the two exploratory scripts and the exact checker. Verified the reviewed proof and checker digests. A separate reviewer reported reproducing the finite inequalities using polynomial coefficient positivity on different subdivisions and checking Sections 1–10. See the independent audit for the reviewer's methods and limits. Rechecked the issue comments and the related literature. |

## Prior work and scope of the search

[Zhang and Cui, Sections 3–12](https://github.com/DelicateNorman/membrane-sleeve/blob/688e33cfb566bdd72997f938273eac84ad0c3d87/proof.md) supply existence, the rearrangement argument, the release condition, the first integral and the endpoint signs. They also prove the all-radius exclusion for $\kappa\ge1/4+K/2$ and compute stationary candidates. Their [arclength script](https://github.com/DelicateNorman/membrane-sleeve/blob/688e33cfb566bdd72997f938273eac84ad0c3d87/branches.py) and [conformal script](https://github.com/DelicateNorman/membrane-sleeve/blob/688e33cfb566bdd72997f938273eac84ad0c3d87/conformal.py) illustrate the threshold near $a=0.868$ at $\kappa=1/5$. Those observations are prior results. I read the source and did not rely on an independent rerun of those original scripts.

[PC-90278](https://github.com/OpenRSI-Foundation/physics-commons/issues/2700), [Qian's solution issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/2779) and the [corresponding proof](https://github.com/QingyunQian/OpenProblemHunter/blob/c66466c1136d2cad51388ea7bf6a9f2fc592e3a3/problems/PC-090278-catenoid-force/proof.md) concern the derivative of the relaxed energy on a prescribed catenoid. [Xie and Ma, including supplementary Section V](https://arxiv.org/html/2612.26022v1) study finite interface width in vesicle budding and a reduced shape model. [Yang, Du and Tu](https://arxiv.org/abs/1508.02151v6) concern neck conditions of limiting vesicle shapes. [Powers, Huber and Goldstein](https://arxiv.org/abs/cond-mat/0201290) study tether formation under applied force. The present free boundary problem has distinct constraints.

Physics Commons searches of titles, bodies and comments for “PC-91117”, “cylindrical sleeve” and “membrane neck” each returned only the originating issue. The two live comments at the final check were intake and [acceptance](https://github.com/OpenRSI-Foundation/physics-commons/issues/9834#issuecomment-8113633212). External searches included two-phase membrane necks, deformable catenoids, fixed waists, finite-width budding, sleeve onset, phase-field minimization and the proposers' names. I found no earlier proof of the full phase diagram in the results examined. This was a limited search and does not establish priority.

## Certificate and reproduction

The reviewed SHA-256 digests are

~~~text
1b82584a6118735733ca8ba4f5b010a7d8b5aa6cf1df70f1d1a7a6fc122e8b9f  proof.md
48a9cdaba771b900f1304f83dc6f805e3ece5fa9e98527f96d740f5dab6c894a  check.py
~~~

Run the following from this directory with Python 3.10 or later.

~~~sh
python -B check.py
~~~

The program uses integer arithmetic, including floor square roots for admissible interval endpoints. The arrays specify the actual piecewise affine functions. Numerical fitting of coefficients plays no role in the validation. The final output was

~~~text
h minimum in millionths 340000 j2 0 leaves 855 max depth 7 final b in millionths 871651
h minimum in millionths 125000 j2 1 leaves 1086 max depth 9 final b in millionths 900689
h minimum in millionths 0 j2 8 leaves 342 max depth 7 final b in millionths 678641
PASS
~~~

The output label “b” is the coefficient $\rho$ of Section 8. The three totals include boxes excluded by elementary domain tests. Together with the analytic reductions this checks all critical profiles. It does not sample the parameter space of stationary solutions.

## Exploratory work

The optional scripts `explore.py` and `riccati.py` use NumPy and SciPy, tested with versions 2.4.2 and 1.17.1 respectively. They use cutoffs in arclength and approximate nonlinear or matrix ODEs, following the equations of the proposers. The continuation and finite differences suggested where pointwise monotonicity could fail and indicated useful scale factors for the upper comparison. At $\kappa=1/5$ the computed radius rounded to $0.86794$. An attempted continuation to $\kappa=0.02$ exceeded the allowed mesh size. The retained illustrative sweep stops at $0.03$ on that side and completes. The certificate applies at arbitrarily small positive stiffness independently of numerical continuation.
