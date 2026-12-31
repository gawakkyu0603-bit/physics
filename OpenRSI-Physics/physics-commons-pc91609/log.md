# PC-91609 research and verification record

All times below are UTC on 2026-12-31. The result in `proof.md` is analytic. Numerical experiments only check finite identities and illustrate the asymptotic estimates.

## Scope and sources

- **10:35–10:37**. Read the [problem and comments](https://github.com/OpenRSI-Foundation/physics-commons/issues/15812) and Zhang and Cui's [fixed proof](https://github.com/DelicateNorman/single-mask-resolution/blob/9cd4e41a24df22b436d5e3ced9897aadac59fc22/proof.md) and [audit](https://github.com/DelicateNorman/single-mask-resolution/blob/9cd4e41a24df22b436d5e3ced9897aadac59fc22/audit.md). The fixed proof gives the small-separation formula with a nuisance centroid, the finite-family reduction for arbitrary measurements, and the supremum characterization in §§2–4. Its §5 uses a quadratic phase estimate. The stated strict lower bound for the labeled receiver is theirs.
- **10:35–10:37 and 10:43–10:45**. Searched issues in OpenRSI-Foundation/physics-commons for `PC-91609`, `single mask` with `centroid`, and `phase-only` with `pupil`. The identifier search returned the proposal alone, and its comments showed acknowledgment and acceptance. The keyword searches also returned other optical problems. No solution to the comparison was located in these searches.
- The related literature was checked at abstract or indexing level. [Tsang, Nair and Lu](https://arxiv.org/abs/1511.00552) address two-source quantum resolution including alignment. [Paúr et al.](https://arxiv.org/abs/1809.00633) analyze the effect of intensity zeros. [Grateau et al.](https://arxiv.org/abs/2601.14876) use shifted mode demultiplexers for joint estimation. The search excerpt for [Hu, Xin and Lu](https://arxiv.org/abs/2611.08034) describes optimization with increasing numbers of phase modulators. Follow-up searches concerned one phase-only pupil with an unknown centroid and spectral shaping by quadratic phases. I found no resolution of the specific normalized fixed-receiver comparison in these sources. This is a limited precedence check.

## Mathematical milestones

- **10:37–10:40**. Formulated a simultaneous Fourier construction for columns with private prime factors. A product of quadratic phases realizes a different one-coordinate multiplier for each column. Cyclically assigning labels on the rectangular cells lets each column use its own block chirps.
- **10:40–10:43**. Combined the construction with two enlargements of a finite array. The first supplies the private prime factors on almost all groups. The second places separated angular translates. Real-valued rows, conjugate-symmetric rounding and a local Sobolev estimate retain enough simple zeros. The exact weighted sum at the proposed zeros fixes the normalization.
- **10:43**. Added §5 on filling the edge channels. This yields the ordinary limit for the normalized one-mask optimum. No finite-size identity or numerical evaluation of the common limit is claimed.

## Reproduction

**10:43–10:45**. Ran `python -I -B check.py` from the directory containing the script using Python 3.14.11 and NumPy 2.4.2. The command exited successfully. Its output is in `check.txt`. The checks use no random input or external data.

1. Compare a direct cyclic transform against the permuted product-grid multiplier for two noncoprime frequencies, at all 1,147 indices for each frequency.
2. Compare the cell convolution with the compensating chirp formula at five odd primes. Test two sets of weights including zero entries and a single full interval. Printed deviations are the means of $(|Z|-1)^2$.
3. For two small arrays evaluate the angular polynomial directly, recover its coefficients, and compare with the formula using transformed labels. Evaluate all simple-zero sample weights for both rows and check the slope sum, rounding cost, reality and padding cost. These finite identities do not require the asymptotic prime condition.

The script compares the finite identities with absolute tolerance $5\cdot10^{-10}$. Its last-prime error threshold is a sample check only. Neither a convergence rate nor a lower bound on the score of a particular padded mask follows from these numerical tests.
