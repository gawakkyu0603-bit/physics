# Technical record for PC-91119

All times are UTC on 2026-12-27, rounded to minutes. This is a selected record of the proof, source checks and diagnostics. OpenAI Codex assisted with research, writing and verification. No upstream issue or external repository was changed.

## Scope and sources

- **07:00.** Read [Issue 9874](https://github.com/OpenRSI-Foundation/physics-commons/issues/9874) and [Zhang and Cui's pinned note, revision e93c4ac478274581e89e40b2734f017c8857ff41](https://github.com/DelicateNorman/dipole-gap/blob/e93c4ac478274581e89e40b2734f017c8857ff41/proof.md). Their Sections 4–9 provide the classical isolation, lift coefficients and nearest-hop sector structure. Their finite-volume estimates leave repeated excursions uncontrolled at unrestricted lengths. We require the full estimate uniformly over all even sizes at least twelve.
- **07:09–07:11.** GitHub issue searches in OpenRSI-Foundation/physics-commons for `"PC-91119"` and `"thin torus" "dipole" Coulomb` returned the proposal. Literature searches included `Kirkwood Thomas expansion Bravyi DiVincenzo Loss quantum spin algorithms ground state perturbation`, `Kirkwood Thomas Yarotsky weak perturbations quantum spins gaps` and `uniform gap thin torus Coulomb Hamiltonian half filling Shi Xue neutral excitation`. The searches were targeted and do not certify exhaustive research priority.
- **07:09–07:11.** Checked the model context and the original expressions in [Shi and Xue, Appendix B, (B.7)–(B.11)](https://arxiv.org/html/2611.02429v1#A2) and the scope of [Bergholtz and Karlhede](https://arxiv.org/abs/0712.1927v2) and [Lemm et al.](https://arxiv.org/abs/2612.19449v1). The one-third pseudopotential theorem has different hypotheses. For related methods see [Bravyi, DiVincenzo and Loss, Section 2](https://arxiv.org/pdf/0707.1894#page=6) on the Kirkwood–Thomas ansatz and [Yarotsky](https://arxiv.org/abs/math-ph/0411042) on excitations near noninteracting systems. In our problem the diagonal has two alternating reference words with a long-range interaction. Our creation operators require matching the bits and immediate neighbors of the changed sites, can fail to commute, and increase the number of bad bonds. The proof develops the estimates for those operators directly.

## Derivation and checks

- **07:01–07:03.** Formulated elimination of the two alternating columns by similarities that are triangular in defect number. Included the marked relative perturbation in the inverse defining the generator. Expressed every displacement by a sum of elementary second differences. The centered linear Coulomb fields have a translation sum controlled by the number of defects. Their change at a disjoint transition is an interaction of two second differences and has a summable first distance moment.
- **07:03–07:05.** Established the weighted path estimate (10) using one power of the diameter plus the total step budget. The old diameter contribution uses the relative column bound. When the support grows, overlapping translates are counted by cardinalities and distant additions use (4). This permits inversion without decreasing the exponential weight. Commutators consume a controlled amount of that weight in each quadratic step.
- **07:05–07:08.** Wrote `proof.md`. The compression is centered before the relative bounds are applied, so the extensive scalar does not enter the estimate. Charge and two-site translation give one-dimensional subspaces of the dipole band, allowing scalar Schur equations and induced column norms even after the nonunitary similarities.
- **07:09.** Corrected the adjoint label in Section 1 to $(i+m,-m,t)$ and clarified the symmetry convention in Section 3. A separate review checked the field estimates, the weighted inverse and the spectral argument.
- **07:10–07:11.** Ran `python -B check.py` with Python 3.14.11 and NumPy 2.4.2. All 5,040 allowed directed moves tested across all 924 half-filled words at $L=12$ obeyed charge, adjoint, complement and translated seam identities. The program builds the full collection of charge blocks for a periodic logarithmic test diagonal and selected four-site terms. It verifies the strict increase of the defect number for the canonical creations, performs the similarity steps and compares the resulting eigenvalues with the original spectrum.

The main numerical results are below. The residual is the maximum absolute off-diagonal column sum on the two reference words.

| Test $w$ | Test $r$ | Initial residual | Final residual | Gap discrepancy divided by $r^2$ | Centered compression change divided by $r^2$ |
|---|---|---|---|---|---|
| 0.004 | 0.001 | 0.015 | $2.47\times10^{-29}$ | 24.885156 | 35.340833 |
| 0.004 | 0.0005 | 0.0075 | $8.24\times10^{-16}$ | 24.854451 | 35.310361 |
| 0.004 | 0.00025 | 0.00375 | $1.16\times10^{-17}$ | 24.838676 | 35.294640 |

These are algebra diagnostics for a deliberately modified small example. They are not spectra of the physical Coulomb operator. The proof itself includes all lifts and uses no numerical approximation of the eigenvalues. The code is reproducible offline from the indicated directory with `python -B check.py`.

## Reviewed main files

- `proof.md` SHA-256 `8eec3541a2be2d92112dc95e572827af6fe7c47fae0da7ba55940bdc5e4326c6`
- `check.py` SHA-256 `662113a5c10d7de2d90198e4f9c6a4a853e14038d5ae73bd5ee2d3b838e245e5`
