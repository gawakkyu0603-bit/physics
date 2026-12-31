# Research record for the uniform exponent theorem

All times are approximate UTC on 2026-12-31. This is a record of mathematical work and reproducible checks. It distinguishes the previously reported Newtonian result from the uniform extension.

## Work and checks

- **09:09–09:14.** Checked [PC-91573](https://openrsi.foundation/openrsi-physics/commons/p/PC-091573/) and [proposal 15739](https://github.com/OpenRSI-Foundation/physics-commons/issues/15739) against the problem snapshot. Read [Deng and Hampton](https://arxiv.org/pdf/2112.06755), in particular equation (4), the rational-exponent fixed-mass result and the symmetry discussion in §§4–5. Reordered by complementary edges. Established that no diagonal has length one and no three consecutive vertices in this order are collinear. Derived the mass ratios, the five-row linear constraint, and a compact two-branch parametrization covering crossings.
- **09:14–09:21.** Tested scaled determinants at the Newtonian exponent. A coarse calculation retained many convex configurations because of interval cancellation. Centering the residuals and using derivatives on each cell reduced the search to three small regions. An independent Newtonian calculation closed 36,290 boxes including subdivisions, at maximum depth 29. This calculation is historical and is not needed for the uniform theorem.
- **09:21–09:24.** Learned of [Qian's earlier submission 15862](https://github.com/OpenRSI-Foundation/physics-commons/issues/15862), which covers the Newtonian question. The project shifted to a continuous interval of powers. The relabeling exchanges the first two lengths. The single directional derivative along their joining segment allows a symmetric root to vary with the exponent. A separate fixed vortex-exponent test closed 17,978 boxes at maximum depth 16.
- **09:24–09:27.** Direct bisection in the exponent left many undecided cells in trial runs. Replaced independent interval evaluations of the power products with Taylor coefficients in the exponent, using a full-interval remainder. A trial for the interval $[2,3]$ closed 21,942 shape boxes at maximum depth 18. An exploratory extension through $3.1$ did not close at its chosen depth. This is not evidence for a counterexample.
- **09:27–09:30.** Chose the interval $[2,61/20]$ and remainder order eight. The final standalone run finished with 26,994 boxes including 6,748 subdivisions, greatest depth 19 and no undecided cell. See `band.txt` for the unedited output. A separate reviewer reproduced the final counts. The procedure is a computer-assisted proof relying on Arb enclosures and the algebra in `band.md`.
- **09:30–09:32.** Compared the [pinned Newtonian proof](https://github.com/QingyunQian/OpenProblemHunter/blob/c9b509981f06ab45e2eb730c25ad2125490ca6ea/problems/mathematical-physics/PC-091573-equilateral-five-body-reflection/submission/solution.md) with the uniform argument. Both order the vertices by complementary edges and use the reversal fixing vertex 1. The pinned proof certifies injectivity of two residuals near three surviving boxes. The uniform calculation here uses a different linear reduction, one transverse derivative and a Taylor enclosure covering all real exponents in the stated interval. Corrected display delimiters and clarified dummy variables after review.

## Reproduction

Use CPython with `python-flint==0.9.0`. From the directory holding `band.py` run

~~~text
python band.py
~~~

The script needs no data files, root guesses or network connections. It sets 80-bit precision. Exclusion is by strict comparisons of real ball enclosures. A failed covering or an undecided cell at depth 25 raises an exception. Standard output and successful termination are both required. The saved output `band.txt` is for comparison.

## Scope of the literature check

The cited prior results have different hypotheses or conclusions. [Alvarez-Ramírez, Gasull and Llibre](https://arxiv.org/pdf/2204.03808) impose an axis for the Newtonian classification. [Campa-Raymundo and Franco-Pérez](https://arxiv.org/abs/2505.16101) assume equal masses and equal angular spacing. [Chen and Tong](https://arxiv.org/abs/2610.16107) discuss finiteness at fixed positive masses. Searches of the problem repository and literature on equilateral pentagons and power-law central configurations did not identify another proof of the uniform statement during this check. This limited comparison makes no global claim of priority.


## Bifurcation and global enumeration

Times below are UTC, rounded to the minute. This part records the work before submission.

* By 09:23 the proposal, Qian's fixed submission, and the Deng–Hampton and Álvarez-Ramírez–Gasull–Llibre papers had been compared. The Newtonian reflection claim overlaps the prior submission. The numerical bifurcation prediction in Deng–Hampton for a variable exponent is a separate issue. A further search for the reported decimal and the homogeneous pentagon bifurcation did not identify another proof of the exact A4 count. This search does not establish priority.
* 09:24–09:29. Checked the mirror-section Taylor coefficients and the fourth-order angular term, isolated the critical exponent by rational logarithm bounds, and recorded the analytic local and large-exponent arguments.
* 09:30–09:32. Developed a standard-library interval verifier for the compact exponent interval. The first trial had an incorrect dyadic numerator shift, exposed by a failed derivative test. After correction, a wider central strip allowed the third-derivative test to replace fine subdivision near the regular root. The superseded narrow-strip run was interrupted.
* 09:33–09:34. Recorded the global count, completed the mathematical review of the continuous-exponent symmetry argument, and reran both standard-library proof checks. The exact Taylor and logarithm checks passed. The global checks visited 5,307 third-derivative boxes, 1,426 isolation boxes, 3,556 boxes on the $x$ chart and 447 on the $w$ chart.

Run the following from this directory with ordinary Python.

```text
python -I -B check.py
python -I -B global.py
```
 
## Three-shape classification and consolidation

- 09:30–09:32 UTC. Used the adjacent shortest complementary edges identified in the reflection argument to specify the mirror section. Kept both signs of the abscissa and vertical displacement. The exploratory scalar equation has a further root with a negative mass. The certificate tests mass positivity explicitly. The first interval run did not close at the upper endpoint, because extending the square-root argument below zero produced an indeterminate enclosure. Intersecting with the known nonnegative half-line fixed this. The endpoint itself would violate the zero-factor test.
- 09:33–09:35 UTC. Replayed the four main certificates. The exact coefficient check and all three finite covers passed. The independent count audit used another algebraic form of the residual, changed subdivisions, and a separate 128-bit run. The series audit recomputed the bifurcation coefficients from the physical residual. The global audit used ball arithmetic on a separate grid for the compact range. See review.md and audit.md.
- Consolidation. Retained the point of comparison at exponent three only for attribution and reproducibility. The extension beyond that exponent and the global bifurcation result are the claims submitted for review.
