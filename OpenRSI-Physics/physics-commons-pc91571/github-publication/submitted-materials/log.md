# Research record for PC-91571

Times are approximate, UTC on 2026-12-31. These notes record sources, mathematical results and checks. They do not claim an exhaustive literature search.

* 08:23. Compared the Physics Commons snapshot with [proposal 15733](https://github.com/OpenRSI-Foundation/physics-commons/issues/15733). The question requires an exact two-interval optimum at every positive thermal length. GitHub searches in the Commons repository for the identifier and for "shallow arch" in titles returned only the proposal. Read the proposers' [arch calculation](https://github.com/DelicateNorman/diffusive-arch-actuation/blob/fc35617b1c6598834aa960b95734f4aad4e425a4/proof.md), [local proof](https://github.com/DelicateNorman/diffusive-arch-actuation/blob/fc35617b1c6598834aa960b95734f4aad4e425a4/local.md) and [thermal proof](https://github.com/DelicateNorman/diffusive-arch-actuation/blob/fc35617b1c6598834aa960b95734f4aad4e425a4/thermal.md). Their local theorem and sharp strong-diffusion limit are inputs to the present work.
* 08:24–08:27. Checked [Zmyślony, Khan and Biggins](https://arxiv.org/html/2601.06598v2), especially supplemental §S2.9, Eqs. (S54)–(S55), and the [published article](https://doi.org/10.1103/56f8-8gsx). Its binary mode coupling problem motivates the geometry. The catalog's [buckling-column reference](https://arxiv.org/pdf/1010.5360) concerns optimal foundations and is background only.
* 08:24. Ran the exploratory iteration in screen.py at 65 thermal lengths from 0.005 to 1.3 with 1600 midpoint cells, 36 modes and ten starting angles. For each angle each iteration maximizes the linearized score on the box with a single discrete balance constraint by a sorted fractional-knapsack step. One cell may be fractional. The best observed configurations were consistent with three interior cuts at small lengths and two edge strips from about 0.135 onward. The program uses rounded display coordinates and may reverse them. It provides no proof of global optimality, no validated transition point and no continuously balanced counterexample.
* 08:25–08:27. Wrote proof.md. The new conclusions are exact finite-length geometry and uniqueness in the two asymptotic ranges and a weak-diffusion value correction. The key extra estimate at strong diffusion is the strict multiplier separation in (9). Its use controls patches with vanishing mass, which moment convergence alone cannot exclude.
* 08:28. Ran check.py independently of the midpoint iteration. Direct mode integration gave a weak value slope of about -0.02997720, with the rebalanced trial approaching that value. The limiting multiplier was about 0.11093254 compared with a bulk bound 0.04836749. The right root computed from the multiplier agreed with the moment width 0.02216310. These floating-point checks only test formulas. The proof does not rely on finite numerical sampling.

## Reproduction

From this directory run the following commands. The first uses only the Python standard library. The second exploratory program additionally uses NumPy and SciPy.

```text
python -I -B check.py
python -I -B screen.py
```
