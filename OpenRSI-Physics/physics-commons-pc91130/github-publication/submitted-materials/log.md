The labels proof.md and higher.md refer to the two parts of [solution.md](solution.md), combined after review.

# PC-91130 source comparison, derivation and numerical checks

Selected UTC milestones on 2026-12-27. The analytical files are `proof.md` for the uniform oscillation and `higher.md` for the further coefficient. Read them in that order.

## Public sources and scope

- [Proposed problem #9978](https://github.com/OpenRSI-Foundation/physics-commons/issues/9978) and [acceptance as PC-91130](https://github.com/OpenRSI-Foundation/physics-commons/issues/9978#issuecomment-8115723723). The public thread at inspection contained the automatic acknowledgment and the problem decision.
- [X. Zhang and Z. Cui, fixed source](https://github.com/DelicateNorman/wire-mass/blob/d8bc100fab9cece64972b9ace10b72da4da7e2b8/proof.md), Git blob `8af4b2dc3ae2e4ac495f5588a9a8ccf0066de99d`. Their §§5–10 give the response vector, odd polynomial moments, Legendre comparison and signed ramp extraction. Their §§12–13 sharpen the unweighted comparison. Their [numerical implementation](https://github.com/DelicateNorman/wire-mass/blob/d8bc100fab9cece64972b9ace10b72da4da7e2b8/wires.py) uses the staggered Cauchy inverse in §§14–15.
- [Y. Sultan Abylkairov, solution submission #10542](https://github.com/OpenRSI-Foundation/physics-commons/issues/10542), created at 08:21:26 UTC, predates this work. The [fixed manuscript](https://github.com/sultan11th/physics-commons-research/blob/0439ad0fb14da44b09384fef632b7f9176e17e02/pc-91130/proof.md) has Git blob `db7ce246ddad59b7f72a916a59eed9f3de67d5de`. This is the source of the affirmative answer to the original question, the explicit constant and function B, the triangle wave, the half-line factorization and the first composite trial. In particular we invoke its Lemmas 3.2–3.5, 4.2 and 6.2 and §6.1(c). The new work resolves the additional all-width error estimate proposed in its §8, remark 2, and identifies the next positive coefficient. At 08:39 the [intake notice](https://github.com/OpenRSI-Foundation/physics-commons/issues/10542#issuecomment-8115921574) cited delayed listing of the problem. The notice was unrelated to mathematical validity.
- The [Chiang–Goldreich model](https://arxiv.org/pdf/astro-ph/0004193) motivates the pressure forcing and the dependence on resolution. [Costabel, Proposition 2.1](https://arxiv.org/pdf/2303.13693) studies stability of a finite Hilbert discretization at spectral parameters outside its instability interval. The present scalar estimate uses a weighted coefficient norm restricted to odd response vectors.
- Public issue searches for the exact PC number, wire-mass and the two model authors with ring, and literature searches for zero-parameter finite Hilbert discretizations, Toeplitz edge asymptotics and wire resolution were checked. The exact PC query at 08:39 returned #9978 and #10542. This is a scoped search with no global priority assertion.

## Mathematical milestones

- 08:27–08:28. Reviewed the proposal and the earlier submission. The displayed theorem in #10542 yields a uniform limit and identifies the oscillation when the width fraction goes to zero sufficiently rapidly. At fixed fraction its additional error can dominate the wave.
- 08:29. Used centered partial sums of the half-line weights. Their generating function cancels the pole at minus one. Subtracting the square-root growth gives an exact regularized half-line identity whose additive constant is fixed by taking the observation index to infinity.
- 08:30–08:31. Derived a weighted column bound from the nonnegative Legendre coefficients of powers. Applied it to a signed ramp, using first differences of the alternating ramp sums. This gives equation (2) of the main proof without a logarithmic factor.
- 08:32–08:35. Matched the additional square-root and logarithm over square-root profiles. Integrated the two corner sums by counting pairs at each lag and bounded the remaining midpoint errors. Used the trapezoidal primitive of the centered sequence to handle real values of p, including either side of the half-cell.
- 08:36. Compared the original and corrected trial residuals. Computed the quadratic-logarithm terms of three generating functions. The resulting exterior discrepancy has proportional coefficients 6 and −5, suggesting the analytic completion in (20).
- 08:37–08:38. Matched that exterior discrepancy by a continuous zero-transform function and verified the integrated sampling error. The leading singular finite part must keep the logarithm of p even for very thin layers. The smoother terms permit exchanging the logarithms of N and p at the required precision.
- 08:39. Evaluated the explicit next coefficient at four fixed width fractions and compared with second differences of independent grid solves. Rechecked prior coverage.

## Reproduction and limits

Use Python 3 with NumPy and SciPy installed. The local checks used Python 3.14.11, NumPy 2.4.2 and SciPy 1.17.1. Run in this directory with assertions enabled.

```
python check.py
python check_higher.py
```

The first file solves the original dense systems for both primal and dual vectors at six sizes and four width fractions per size. It also computes the half-line coefficients using Laguerre quadrature for the moments of the analytic factor and a power-series recurrence. At N = 2050 and 2054 with width fraction 1/4, the scaled remainders were −0.237180512 and 0.263105976, approaching the two predicted extrema −0.25 and 0.25. The integrated absolute residual over the first half at N = 8192 fell from 0.021205462 for the earlier trial to 0.0000047244513 for (10).

The second file imports the first, tests the additional completion and implements the staggered Cauchy iteration of Zhang and Cui. At N = 8192 the further corrected residual was about 0.00000397034. At integral p the triangle wave vanishes. We take second differences in log p of the remainder multiplied by p, dividing by twice the squared log of 2. This is a diagnostic for the quadratic coefficient if the lower-order terms have small second differences. Such smoothness of the error does not follow from the bound alone.

| Width fraction | Estimate using grids through 16384 | Formula J |
|---|---:|---:|
| 1/2 | 0.00363599 | 0.00362957 |
| 1/4 | 0.00266218 | 0.00265432 |
| 1/8 | 0.00215420 | 0.00214502 |
| 1/16 | 0.00190193 | 0.00188938 |

Both scripts are floating-point consistency checks. They give no certified error constants and no input to the analytical proof. No external data files or external solver programs are needed for these scripts.
