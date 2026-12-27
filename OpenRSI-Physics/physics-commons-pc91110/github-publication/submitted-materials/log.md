# Technical record for PC-91110

All times are UTC on 2026-12-27, rounded to minutes. This is a selected record of source checks, mathematical results and tests. The proof and scripts were prepared with OpenAI Codex assistance. No posting or upstream change was made.

## Sources and scope

- **06:22–06:24.** Read the [problem and acceptance, Issue 9750](https://github.com/OpenRSI-Foundation/physics-commons/issues/9750) and the [proposer's TeX source at revision 31f0ff2330e13a5419d71ecfe5d34b3502d1742b](https://github.com/DelicateNorman/neutrino-matter-ambiguity/blob/31f0ff2330e13a5419d71ecfe5d34b3502d1742b/proof.tex). Identified the normalized amplitudes, phase-recovery lemma, entrance-phase constraint and earlier bound for columns up to $\pi$. The target concerns arbitrarily large fixed bounds on the column as positive tilt tends to zero.
- **06:24–06:25.** GitHub issue searches in OpenRSI-Foundation/physics-commons for `"PC-91110"` and `"mass-to-flavor" neutrino` returned the proposal. Read the result statements of [9188](https://github.com/OpenRSI-Foundation/physics-commons/issues/9188), [9361](https://github.com/OpenRSI-Foundation/physics-commons/issues/9361) and [9572](https://github.com/OpenRSI-Foundation/physics-commons/issues/9572). Each addresses PC-90964 with flavor incidence. None of these statements gives the desired bound for mass incidence.
- **06:25, 06:28 and 06:33.** Checked related literature using searches including `neutrino tomography mass eigenstate flavor unique potential recovery exact profile inverse Zakharov Shabat` and `inverse Dirac system one coefficient uniqueness phaseless spectral parameter tilted Zakharov Shabat inverse spectral one spectrum`. Checked the records of [Akhmedov, Tórtola and Valle](https://arxiv.org/abs/hep-ph/0502154v2), [Ilmavirta](https://arxiv.org/abs/1507.00558v2), [Jaming, Kellay and Perez](https://arxiv.org/abs/2103.05937v1), and [Aktosun and van der Mee](https://arxiv.org/abs/0905.0520v2). A targeted search in the first paper's [PDF](https://arxiv.org/pdf/hep-ph/0502154) checked the asymmetric-profile setting. These are checks of context and related methods. They do not certify exhaustive priority.

## Mathematical and computational record

- **06:25–06:27.** Derived the scalar equation with Dirichlet entrance and a Robin exit at a detector zero. For two zeros at conjugate parameters, the imaginary-part identities put opposite signs on the term involving the imaginary part of the spectral parameter. This bounds the height of a candidate reflected zero and its inverse real part. This step counts a common divisor of two functions rather than all upper zeros.
- **06:27–06:29.** Added a quantitative energy estimate near the imaginary axis, the only region where the small signed tilt can reverse the sign in the height bound. Used the average of the two raw amplitudes to obtain comparison with a single cosine. The estimate applies on the segment joining any two common zeros. A signed derivative bound also excludes a multiple common factor at a single point.
- **06:29–06:32.** Wrote `proof.md`. The theorem is injectivity on columns bounded by $L\ge5/3$ under $0<cL^2\exp(6\sqrt L)\le10^{-6}$. It implies $\liminf D(c)/\log^2(1/c)\ge1/36$. The proof uses elementary estimates for small columns and requires no numerical zero count.
- **06:33.** Ran `python -B check.py` with Python 3.14.11. The rational checks passed for both rows in Section 4, the large-column span and all other tested margins. The two rational span bounds displayed as decimals are approximately 2.715981 and 5.117353. The lower bound for the unperturbed signed derivative on the segment is 0.187895. Computation checks inequalities in the paper. It does not verify the analytic argument mechanically.
- **06:33.** Ran `python -B check_ode.py` with NumPy 2.4.2 and SciPy 1.17.1. Integrated the original two-component evolution to find a detector zero near the given starting parameter. Independently solved the second-order scalar equation, with the integral in (5) as a third variable. Nine cases with varying slopes, column and both tilt signs gave maximum residual below $1.8\times10^{-13}$ over the component, derivative, Robin and integral tests. These floating-point diagnostics include tilts outside the theorem and check the algebra of the reduction. They play no role in proving injectivity.

## Reproduction

Run from this directory in a terminal with Python 3.

```text
python -B check.py
python -B check_ode.py
```

Only the optional second command needs NumPy and SciPy. No external data, service credentials, graphics or network requests are used by the scripts.
