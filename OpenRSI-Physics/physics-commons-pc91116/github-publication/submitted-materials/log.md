# Technical record for PC-91116

All times below are UTC on 2026-12-27, rounded to minutes. This is a selected record of source checks, derived results and validation. OpenAI Codex assisted with research, writing and checks. No upstream comment or submission was made.

## Source checks

- **06:38.** Read [Issue 9818](https://github.com/OpenRSI-Foundation/physics-commons/issues/9818) and [Zhang and Cui's pinned text](https://github.com/DelicateNorman/capillary-gaps/blob/8a48c33bc42ca0ffeffb2b169abd19dbe7e02bc5/proof.md). Checked the orientation and opposite common twists, the pair change of variables in Sections 4–6, the prior void bounds in Section 7, the weighted correction and the finite-size demonstration. GitHub issue searches in OpenRSI-Foundation/physics-commons for `"PC-91116"`, `"capillary" "detuning"` and `"randomly translated"` returned only the proposal.
- **06:38–06:39.** Read [Schlie, Section 4.2](https://arxiv.org/html/2611.16769v1#S4.SS2) directly from arXiv HTML after the web index did not serve that record. Checked the abstract and grid context of [Kochurin and Korotkevich](https://arxiv.org/abs/2612.18493v1) and the scope of [Colzani, Gariboldi and Gigante](https://arxiv.org/abs/1807.06889). The nearby translated-annulus problem also distinguishes two moments from a Poisson law. The capillary patch need not be homothetic to a level annulus.
- **06:39–06:41.** Searched for invariant free-particle processes and incidence estimates, including `stationary ballistic gas point process rigidity` and `thickened Szemeredi Trotter tubes well spaced`. The proof uses a direct second-moment estimate after translation and subdivision. It needs no conjecture on thick incidences.
- **06:44 and 06:51–06:52.** Checked the thin-set sieve against [Serre, Topics in Galois Theory, Sections 3.3 and 3.6](https://www.math.mcgill.ca/~darmon/pub/Articles/Serre/c.pdf#page=38), especially [Theorem 3.6.2](https://www.math.mcgill.ca/~darmon/pub/Articles/Serre/c.pdf#page=46) and the finite-model discussion. Checked the [Chebotarev theorem](https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_lec28.pdf) and the classical [exponent-three Fermat input](https://www.afjarvis.org.uk/maths/jarvismeekin08-fermat-jnt3079.pdf#page=3). The common denominator is handled explicitly by sieving the numerator box away from primes dividing the denominator.
- **06:55–06:57.** Checked related lattice mean-value formulas, including [Skenderi's survey of the notation and formulas](https://arxiv.org/abs/1909.05205) and [affine lattice transforms](https://arxiv.org/pdf/1911.04739#page=14). The example includes a direct planar unfolding argument. Repeated the first two GitHub searches at 06:57 with the same result. The searches do not establish exhaustive research priority.

## Results and limits

- **06:39–06:43.** Developed the large-count estimate via a family of microscopic twist translations. A separated pair constrains both translation coordinates. Concentrated counts pass to shorter angular intervals. A lattice triangle-area argument bounds the number of active scales. The resulting uniform tail is of order at most $w^2/k^3$, with finite-size errors included.
- **06:44–06:46.** Wrote `proof.md`, including the subsequential random line representation. Its mark formula gives a quadratic expansion at zero for each limiting void function. Strict loss in the quadratic coefficient is equivalent to the existence of concurrent triples with positive probability. The two-point intensity is retained under passage to the limit because the large-count estimate prevents losses in second moments.
- **06:52–06:54.** Wrote `arithmetic.md`, with a separate theorem for widths $0<w\le N^{-A}$, for an explicit but extremely large $A$. A transitivity argument and a translation identity on the projective normalization exclude exact triple incidences for most rational displacement vectors. Algebraic separation carries this over only to very small widths. In this range the Poisson quadratic coefficient follows and the actual count never exceeds 380 for sufficiently large sizes.
- **06:56–06:57.** Wrote `stationary-example.md`. A comparison process with the same first two intensities and shear symmetry has an order-three tail and a quadratic deficit. Small independent vertical perturbations give another comparison process with the full quadratic coefficient and a void discrepancy at some positive width. These processes are examples for the abstract properties established in `proof.md`. They have not been obtained as limits of the particular capillary grids, so they do not disprove the original fixed-width claim.
- **06:58–06:59.** Adopted two improvements proposed during independent review. An auxiliary squared-sinc distribution on the integer numerators gives exact independence of reduction tests at two distinct primes in each dyadic shell. This improves the normalized error to $O(N^{-1/2}\log(2N))$. A perturbed homogeneous determinant bounds the separation exponent by $d^3=8000$, replacing the much larger elementary norm exponent of the first draft. Updated the arithmetic checks to count the rows by their chosen powers. The deterministic cap and the limitation to shrinking widths are unchanged.

## Reproduction

At 06:55 and 06:57 ran `python -B check.py` with Python 3.14.11, using only the standard library. Repeated the revised script at 06:59. The exact checks of the subdivision exponents, the multiplication determinant over the integer polynomial ring and its leading form, the reflection symmetry, the homogeneous row counts, the height exponent and the intersection cap all passed. The final output was

```text
recursion: ratio 1/7776 error exponent -1/21 PASS
integer resultant: degree 20 terms 109 top and symmetries PASS
homogeneous rows 1770 height power 8000 intersection cap 380
floating midpoint: lambda=0.35760510851  mark intensity=0.04010523083
floating circular gaps: N=16 w=3 void=0.2870372114
```

The last two lines are floating-point diagnostics. The final line uses a direct circular gap calculation and lies within the proposers' finite-size certificate. The scripts do not prove the analytic estimates or convergence of the original fixed-width void probability. A separate review of the main text is recorded in `audit.md`. The status of the requested fixed-width exponential law remains open.
