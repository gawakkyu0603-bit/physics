# Research record for PC-91563

All times are approximate UTC on 2026-12-31.

- **09:57–09:59.** Read the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15718) and [fixed proof by Zhang and Cui](https://github.com/DelicateNorman/love-wave-two-profile-stability/blob/1dfaba4d5052cb1f1632daf720f9b3401dbedb8f/proof.md). The existing argument continues two branches and uses a weighted Fourier norm. The recorded general upper bound is $O(\sqrt{\log D/D})$ for $D=\log(1/\delta)$. A repository search for the identifier and title found the proposal and different questions on finite-layer coincidences. The related literature on [semiclassical data](https://doi.org/10.1088/1361-6420/ab8446) and [piecewise constant media](https://arxiv.org/abs/2302.08173) has different hypotheses.
- **09:59–10:01.** Applied a Cauchy integral on a punctured half-plane after dividing by a power of a Blaschke factor. The boundary norm is controlled by the unknown model distance, yielding absorption at frequencies of order $\sqrt D$. For the unperturbed reference the branches are analytic at infinity, allowing an annular argument to reach frequencies of order $D/\log D$.
- **10:01–10:03.** Used the Miura representation and an ordered-integral map to match many moments relative to the exact unperturbed model. Checked the relationship to the classical scattering representation in [Frayer, Hryniv, Mykytyuk and Perry, §3](https://arxiv.org/pdf/0910.0636). The compactly supported local inverse and reference-model lower bound are derived in the proof. Inserting the perturbation in the homogeneous tail gives the lower bound at every reference strictly inside the ball.

## Check

Run `python -I -B check.py` with Python 3.9 or later. The script compares formal coefficients for $v$ multiplied by a scalar parameter, to order five in that parameter and through order six in the reflection transform's $\kappa$ expansion. It solves the scalar terminal-value equation coefficient by coefficient, then compares with ordered integrals using exact rational polynomial arithmetic. It also checks the zeroth moments of the ordered terms. The two test polynomials on the unit interval have vanishing endpoint values, and one has nonzero integral. They are tests of the transfer identities only. They are not the smooth interior-supported profiles in the existence proof. The 84 coefficient checks passed, as recorded in `check.txt`.

The general improvement remains weaker than the proposed order. The calculations check identities only and do not establish the analytic estimates by themselves.
