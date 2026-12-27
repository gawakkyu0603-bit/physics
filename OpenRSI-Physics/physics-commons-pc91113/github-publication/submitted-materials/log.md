# PC-91113 research and validation log

All times are UTC on 2026-12-27, rounded to the minute. This is a selected technical record.

## Sources and scope

- [Problem and links, issue 9752](https://github.com/OpenRSI-Foundation/physics-commons/issues/9752) and [acceptance as PC-91113](https://github.com/OpenRSI-Foundation/physics-commons/issues/9752#issuecomment-8112616578). The acceptance concerns the posed problem.
- Xinglang Zhang and Zhiqing Cui, [pinned paper source](https://github.com/DelicateNorman/cosine-lattice-friction/blob/48b052635a2b7874d0963d04db349a9c72d11983/proof.tex), [audit](https://github.com/DelicateNorman/cosine-lattice-friction/blob/48b052635a2b7874d0963d04db349a9c72d11983/audit.md) and [figure source](https://github.com/DelicateNorman/cosine-lattice-friction/blob/48b052635a2b7874d0963d04db349a9c72d11983/figure.py). The primitive, leading variational limit and half-plane factors are due to the proposers. Their fixed paper source has Git blob ID `3817eb71787b13e6cde4d33619ff8e717dbda9bc`.
- M. Hairer and G. A. Pavliotis, [From ballistic to diffusive behavior in periodic potentials](https://arxiv.org/pdf/0707.2352), equation (2.8), Theorem 3.1, Proposition 3.3, Proposition 6.5 and Theorem 6.7. The cell problem and weighted estimates supply the equilibrium input.
- G. A. Pavliotis and T. Vogiannou, [Diffusive transport in periodic potentials, underdamped dynamics](https://arxiv.org/pdf/0805.0112), §3.1 following (3.11) and §4. The singular correction for the corrector and finite Fourier–Hermite calculations motivate this question.
- Searches of Physics Commons issues for the exact PC number and combinations of weak friction, cosine, separatrix and square-root correction found the proposal under this number. Related results on [fourth cumulants](https://github.com/OpenRSI-Foundation/physics-commons/issues/7247), [odd velocity powers](https://github.com/OpenRSI-Foundation/physics-commons/issues/2507) and [escape times](https://github.com/OpenRSI-Foundation/physics-commons/issues/5716) concern other observables. Web searches for weak damping, Langevin diffusivity, periodic potentials, separatrix, logarithmic corrections and Kramers turnover also surfaced [Li et al.](https://doi.org/10.1063/1.4881836), whose abstract describes a weak-friction formula and an empirical interpolation. Only the abstract was checked there. These searches did not identify a determination of this precise logarithmic coefficient. They do not establish global priority.

## Selected milestones

- 07:49–07:51. Read the issue and pinned argument. Separated the mean forcing before integrating by parts. Identified the common Gaussian in the two derivatives and the ordinary one-sided traces left after removing the point masses. Derived the candidate coefficient by a principal-value symmetrization.
- 07:52. Tested the phase convention and weighted energies with finite frequency grids. Checked the supplied graph labels. The plotted remainder in panel B is divided by friction, so the slope against the logarithm is the relevant comparison.
- 07:53–07:54. Wrote the exact cell identities, improved forcing bound, factor expansions, trace formulas and estimates. Used analytic expressions for the spatially summed Green function to isolate the end of the cut.
- 07:55. Derived the Green pairing with the actual primitive by exhausting in the spatial coordinate. Estimated the trial residual in the narrow region and its complement. Its square costs order square root of friction in the scaled functional.
- 07:56. Completed the two-sided comparison and the continuum evaluation. The two trace energies add to three quarters of the square of the leading unit coefficient. The endpoint trace at zero contributes half the square before its factor of two.
- 07:57. Reproduced the trace calculation in physical and frequency variables. Added §8 using weighted translation bounds to obtain an order-friction error after the logarithmic term. Rechecked the issue search and literature scope.

## Reproduction

The argument in `proof.md` is analytic. To run the optional numerical diagnostics, execute `python check.py` in this directory with NumPy and SciPy installed. Tested on Python 3.14.11, NumPy 2.4.2 and SciPy 1.17.1.

The zeta and hyperbolic formulas both gave 0.48263928843672 for the unit coefficient. On the largest midpoint grid the two positive-side physical moments were 0.01489067 and 0.15981619. Frequency differentiation gave 0.01489067 and 0.15981473. Including the leading inverse-square tail of the trace at zero yielded 0.116470295 there. The recovered coefficient moved from 0.0036347683 to 0.0036393552 to 0.0036396082, compared with the exact expression evaluated as 0.00363969816785.

The finite-system slope from two values printed in Zhang and Cui §12 was 0.00370304. Their kinetic solver was not rerun. This comparison and the FFT checks have no certified error bounds and supply no premise of the proof.
