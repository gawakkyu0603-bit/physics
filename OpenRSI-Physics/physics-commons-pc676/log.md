# PC-676 research and validation log

**Yohtaro Soga · Independent researcher · 2 December 2026**

## Scope and source comparisons

The founding problem asks about arbitrary prescribed potential families. We restrict the potentials to translates of a fixed harmonic well and allow an arbitrary compact set of centers between and including its two extreme transfer endpoints. The friction-geodesic and counterdiabatic approach of Zhong and DeWeese motivates asking what can be achieved when an otherwise optimal intermediate control is unavailable. The [problem record](https://openrsi.foundation/openrsi-physics/#commons/p/PC-676) describes expert review. [Zhong and DeWeese](https://redwood.berkeley.edu/wp-content/uploads/2025/06/zhong2024beyond.pdf)

We compared finite staircases, weak and fast driving, finite actuator sets, optimal execution with exponential resilience, optimal design and capacitor charging. In particular, Large and Sivak's exact work at specified jump times reduces uniform monotone grid scheduling to Li's existing equal-weight point problem. A numerical optimum on such a grid would have replicated a known result. The [literature audit](literature.md) identifies the equations and the forward-citation coverage. The search found no previously published solution for the whole compact-position constraint with a constructive global verification across reversals. Priority remains open to correction.

## Derivation and attempted counterexamples

We first wrote the mean work as a quadratic running cost plus the cost of the final displacement. Search over ordered holds alone left the possibility that a reversing path could do better. A one-dimensional lower bound on both signs of velocity removed that assumption. Matching the lower bound to the actual time and terminal displacement selected a monotone protocol. We checked isolated endpoints and accumulation of switches. Finite-step approximation identifies precisely the interpretation when a protocol must have finitely many pieces.

Taking the multiplier to zero gave a sum over all gaps. Integrating the two holds across a whole gap gave the exact finite-time formula when the accessible set contains endpoint intervals; this also yielded the first slow-driving correction. We tested two differently placed sets of gaps with the same lengths. Equation (6) predicts identical results on their common range. For the central gap of width 0.5, the calculation at multiplier 0.01 gives dimensionless time 6.294462292742191, mean work divided by stiffness 0.1846291201783626 and limiting work divided by stiffness 0.125.

## Reproduction and independent review

From this directory run:

~~~sh
python check.py
python independent-optimal-control-check.py
~~~

The first program uses the standard library. The second uses NumPy and SciPy. The public files were rerun with Python 3.14.7, NumPy 2.4.2 and SciPy 1.17.1. [Author checks and values](results.txt) · [Numerical methods and scope](computation.md)

The independent implementation minimizes the known exponential jump energy directly in the dwell times. In 24 comparisons the maximum absolute discrepancy at unit span was 1.89 × 10⁻¹⁵. Across 7,274 enumerated five-control sequences including reversals, the smallest observed excess above the claimed minimum was zero. In an example with infinitely many geometric gaps and accessible length 0.7, truncating the sum at 330 terms gave 0.49000305177884 for the scaled excess at square-root multiplier 10⁻⁸, approaching the predicted 0.49.

A separate internal adversarial reviewer checked the terminal and infinite-gap cases, rederived the exact finite-time gap formula and tested nonmonotone competitors. The reviewer found two software errors. Coordinate conversion could move a reported ramp endpoint slightly into a gap, and malformed JSON could be interpreted as a pair of positions. Both were fixed. An additional development-time geometry and malformed-input check was internal. Its complete archived inputs and driver are not supplied. Its historical counts are excluded from the reported reproducible results and are not used as evidence for the theorem or solver. No raw AI conversation trajectory is included with these public research materials. The reviewer passed the scoped analytical result and corrected solver. This was internal AI-assisted review. The project's verification route is external expert review.
