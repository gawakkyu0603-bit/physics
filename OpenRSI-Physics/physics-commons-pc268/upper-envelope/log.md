# Derivation and verification record

2 December 2026. The research question was whether one can prove parts of the **upper** fixed-negativity envelope proposed in Eq. (35) of Miranowicz et al. The [earlier Physics Commons contribution](https://github.com/OpenRSI-Foundation/physics-commons/issues/4) dealt with the lower side.

1. Fixing the negative eigenvector and eigenvalue of a two-qubit partial transpose exposed a convex face on which rank reduction preserves negativity exactly. A non-GH rank-two extreme point showed that this decomposition alone cannot reduce every instance to GH states.
2. After the rank reduction, a product vector in the kernel gave both a concurrence formula and control of the negative eigenvector's Schmidt product. A separable comparison state and the entanglement of formation yielded uniform estimates in complementary ranges. The standard Horodecki example matched their initial slope. Its expansion and the earlier pure-state candidate are credited in the [source comparison](literature.md).
3. For the Bell-side interval, the small weight outside the dominant eigenspace controls the entropy of a mixed state. Mixing a Schmidt-diagonal reference with a full-rank PPT reference gives a strict deficit from the pure-state curve. During the independent examination the full-rank reference was adjusted to the dominant vector, widening the proven interval to $15/16\le n\le1$.
4. Independent internal examiners checked conjugation conventions, reduction to singular supports, the one-sided derivative, the two-qubit separability test, natural-log/bit conversion and the numerical constants. The measured lower bound in the Horodecki argument is stated as a classical relative entropy, including the input entropy term.

### Checks supplied with this contribution

- The [first program](check_asymptotic.py) tests 655 PPT repairs with complex Schmidt bases, 1,200 product-kernel cases and 295 explicit fixed-face rank reductions. It checks the Horodecki expansion with 100-decimal-digit arithmetic.
- A [separate implementation](independent_stress.py) forms complex supports, repeats the fixed-face decompositions, checks 3,498 product-kernel states and performs a 180-digit endpoint calculation. Its worst concurrence identity error is below $3.4\times10^{-16}$.
- The [Bell-side check](check_bell_end.py) constructs mixed spectral inputs of ranks two, three and four. In 8,468 cases with $n\ge15/16$ it verifies the trial's PPT condition, the allowed mixing weight and the claimed upper inequality. It evaluates the final constant at $-0.0225777109363$ in natural units.

The [verification output](verification.txt) comes from running the included programs. The proofs establish the statements for the continuum of admissible states.
