# Reading the phase-response comparison

[Paper](https://aixiv.science/abs/aixiv.261227.000002) · [Zhang and Cui, fixed analysis](https://github.com/DelicateNorman/opposite-drift/blob/ad4e4c68a332b43e5897903a12412956f1a4ee78/proof.md)

| Physical time t | Reference time s |
|---|---|
| h, p are the field and qubit amplitudes | f and its survival function set the mass clock |
| z is the driven vector and Z its cavity component | g is the phase cost per field amplitude |
| B combines the two time orientations | G is the weighted tail and W the excess tail mean |
| D and E resolve z across and along the resonant vector | d and a normalize the reference convolutions in §5 |

The reduction uses Zhang and Cui §§4–6, (3)–(7) for the emissions and uniform expansion, §7 (8)–(9) for angle comparison, §§11–12 (12)–(13) for localization and §14 for recovery. Retain the Gaussian clock factors for tightness. Expand only the rotated response uniformly in duration. On each compact interval a real resonant mismatch cannot cancel the imaginary first-order term.

Let X have density f². By (1), T(X)=X+Δ(X) with Δ nondecreasing even in the presence of gaps. The covariance of X and Δ(X) is nonnegative by averaging the product of differences for two independent copies. Thus Var T ≥ Var X = ∫₀^∞ s²(s+4)² exp(−s/2) ds /80 = 112/5. The global phase comparison uses the clock itself.

## Independent moment estimates

For k=0,1 integrate u^k exp(−u/2) q(u) with q=u(u+4)/(u²+(u+4)²). This q increases to 1/2 since q′=8(u+2)/(u²+4u+8)². On each [a,b] of width 1/32 up to 32 multiply q(b) by Fk(a)−Fk(b), with F0(x)=2 exp(−x/2) and F1(x)=2(x+2)exp(−x/2). Add Fk(32)/2 for the tail. The included moments.py bounds exp(−1/64) by Taylor sums of degrees 7 and 8. The upper sums are below 0.479 and 1.413.

For the other orientation integrate u^k exp(−u/4) times √2 u/4 up to 2 and 3/4 thereafter. The two results are 4√2+(3−6√2)exp(−1/2) and 32√2+(18−52√2)exp(−1/2), below 2.330 and 11.569.

Whole-cell propagation loses correlations between factors. That explains the width of the independent interval for J compared with the specialized 200-bit calculation in Zhang and Cui §16. Strict margins for (5), (6) and J<29.7 are sufficient.

## Coupling cap

A smaller cap excludes this reference pulse. At a larger cap the constant-control eigenvalues −1/4 ± √(1/16−w²) cease to coincide at the maximum, and the angle comparison and response bounds would need a new analysis. The result is asymptotic as σ tends to zero under the stated constraints. No uniform finite-noise tolerance or prediction of total experimental infidelity follows.
