# PC-91124 technical record

All entries are UTC on 2026-12-27. This is a summary of mathematical milestones and verification scope.

| Time | Work |
| --- | --- |
| 07:26 | Checked [Issue 9731](https://github.com/OpenRSI-Foundation/physics-commons/issues/9731). Identified the need for a real field, pointwise floor on the closed band, finite length and simultaneous bounds with a common asymptotic scale. |
| 07:27 | Retrieved the [pinned paper source](https://github.com/DelicateNorman/axion-magnet-edge/blob/afc068073f0e0ff7e82eb42cfd788183aa5c93cc/proof.tex), checked the issue thread and repository history. Designed a conjugate pair of quadratic spectral phases with smooth edge compensation before one-sided Fourier truncation. |
| 07:28 | Derived the positive jump reconstruction and the sign-dependent factorization. The estimate for the nonlinear term pairs a diagonal Hardy error with a second opposite-sign projection. |
| 07:30 | Wrote the profile construction, endpoint matrices and exact trace identity. The Fourier commutator fixes the factor $1/(2\pi)$ in this convention. |
| 07:31 | Completed the peak proof. The integration-by-parts estimate uses reciprocal distances to the band edge and stationary point without requiring a lower bound on their separation. |
| 07:32 | Ran the NumPy checks at four lattice lengths. Searched issues again using the problem ID, title phrases and source repository name. |
| 07:33 | Added references and distinguished the analytic continuous proof from the discrete numerical tests. |

## Prior work checked

- GitHub searches in OpenRSI-Foundation/physics-commons for “PC-91124”, “broadband axion”, “weak long magnet” and “axion-magnet-edge” in titles, bodies and comments returned no separate solution. The [thread](https://github.com/OpenRSI-Foundation/physics-commons/issues/9731) had an intake reply and acceptance. The single result of the proposer repository commit search was the [pinned revision](https://github.com/DelicateNorman/axion-magnet-edge/commit/afc068073f0e0ff7e82eb42cfd788183aa5c93cc). The TeX source was retrieved and the comparisons used the results and methods on pages 2–9. No independent verification of their edge coefficient or finite certificate is assumed.
- Web searches included “axion broadband static magnet optimal conversion”, “inverse scattering quadratic phase RF pulse design low peak power”, “b modulation time limited signals” and “nonlinear stationary phase Hardy projection”. I checked the abstracts for [Schulte et al.](https://pubmed.ncbi.nlm.nih.gov/17331765/), [Epstein](https://pubmed.ncbi.nlm.nih.gov/15040975/) and [Magland](https://arxiv.org/abs/0903.4363v1). These give precedents for spectral phase design and minimum-energy inverse pulse methods. [Balchandani et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC2975518/) was inspected via indexed excerpts on quadratic phase and truncation.
- I checked the statements and relevant proof passages of [Shepelsky et al., Theorem 2.6](https://arxiv.org/pdf/1907.01331v2) on time support and [Do, Sections 3–6](https://arxiv.org/pdf/0910.2533v2) on oscillatory jumps, Hardy decompositions and scalar conjugation, plus the abstract of [Deift and Zhou](https://arxiv.org/abs/math/9201261). I did not find the joint estimate for this real-field flat-band problem in those sources. This is a bounded search and does not establish priority.

## Replay

Run `python check.py` in this directory. The original run used Python 3.14.11 and NumPy 2.4.2. The tests check both jump endpoint formulas, symmetry and the two triangular orders. A discrete analogue then uses periodic Fourier coefficients and rotation stripping, with an independent forward product at 1001 points on the closed positive band. Its energy diagnostic is the lattice sum $-2\sum_j\log\cos\theta_j$, its peak diagnostic is $\sqrt L\max_j|\theta_j|$, and the comparison is against the prescribed lattice amplitude.

| L | Sampled minimum power | Scaled angles | Scaled log excess | Maximum forward discrepancy |
| ---: | ---: | ---: | ---: | ---: |
| 1024 | 0.5039254 | 1.497817 | 29.62483 | 6.12e-14 |
| 2048 | 0.5012583 | 1.509420 | 29.81441 | 1.03e-13 |
| 4096 | 0.5004388 | 1.521210 | 29.91555 | 2.36e-13 |
| 8192 | 0.5001709 | 1.540267 | 29.96768 | 4.64e-13 |

The trial parameters $M=128$ and $R=1$ are numerical choices only. The analytic proof chooses sufficiently large constants in sequence. No sampled value certifies the continuum floor or an explicit peak constant.
