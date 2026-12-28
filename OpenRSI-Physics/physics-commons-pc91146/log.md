# PC-91146 results and mathematical work record

The partial bounds here are
$$
 0.1182441220 < \liminf_{\gamma\downarrow0}\frac{\mathcal E(\gamma)}{\gamma\log(1/\gamma)}
 \ \le\ \limsup_{\gamma\downarrow0}\frac{\mathcal E(\gamma)}{\gamma\log(1/\gamma)}
 \ <\ 0.299 .
$$
The [lower argument](lower.md) and the [analytic sweep improvement](upper.md) are independent of numerical certification. The [first explicit upper bound](certified.md) uses the [interval certificate](certify.py) and §§2, 4 and 5 of the analytic sweep argument. The [strongest bound](polynomial.md) uses the same analytic arguments and a [separate certificate](polynomial.py). Both limits and their equality are still undetermined. All times below are UTC on 2026-12-27.

## Public inputs

* 11:06. Checked [the issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/10140), its comments and the [fixed proposal by Zhang and Cui](https://github.com/DelicateNorman/one-photon-band/blob/c11022e3ec9f119cd34a196a478d3e5c1db57c72/proof.md). The full text has Git blob ID 0c3a1a308457558423bc92e324ad665a40256584. Searches in the Physics Commons repository for “PC-91146” and “single-photon error” returned the proposal. A further search for “PC-91146” at 11:25 gave the same result. This is a dated check, without an exhaustive priority claim.
* 11:06–11:07. Looked for related ensemble inversion, pulse synthesis and single-photon counting results. [Epstein's inverse-scattering energy work](https://www.sciencedirect.com/science/article/abs/pii/S1090780703004439) and [Magland's pulse synthesis](https://arxiv.org/abs/0903.4363) discuss energy and magnetization. The quantity here is a count error including re-excitation after any first emission. The allowed protocols include arbitrary finite dark waits.
* 11:23–11:25. Cross-checked [Fischer et al.](https://arxiv.org/abs/1708.05444) on re-excitation and the short-pulse approximation and [Miao and Zheng](https://www.nature.com/articles/srep32827) on rapid adiabatic passage and spectral diffusion. For background on exponentially small transitions see [Joye and Pfister](https://arxiv.org/abs/math-ph/9807031) and [Hagedorn and Joye](https://arxiv.org/abs/math-ph/0309012). The strip estimate for the present sweep follows directly from its coherent equations. The asymptotic minimax coefficient over all allowed controls was not determined by the related results inspected.

## Mathematical milestones

* 11:06–11:08. Compared the exact first-emission formula and the resonance cut of Zhang and Cui §§5–6. Rewrote the multiple-emission probability with both a forward column and a backward row. The overlap error is the product of their two norm deficits, which is small at some cut by logarithmic averaging. This replaces the factor 2 plus twice the square root of 2 in the earlier integrated coherence bound by 1 plus a vanishing term. The harmonic-measure observation is from Zhang and Cui §8.
* 11:08–11:10. Compared the two normalized Bloch vectors at physical resonance and at a purely imaginary detuning. The drive rotation cancels in their dot product. A quadratic form estimate with a total derivative gives the lower coefficient. The remaining terms are integrable in squared coherence or attenuation, preserving validity for arbitrarily long protocols.
* 11:10–11:15. Examined changes to both the amplitude and the clock in the hyperbolic secant sweep of Zhang and Cui §§10–15. The amplitude and clock perturbations cancel the first variation of the action's Laurent coefficient, and a small extra change in sweep range separates the turning points uniformly at the edges. Inverting the action in a horizontal strip and shifting the ordered integrals gives the exponential estimate. The comparison with the exact count equations follows the coherent-to-count strategy of Zhang and Cui §12.
* 11:16–11:21. For fixed independent amplitude, clock and sweep-range parameters, investigated the imaginary action on a bounded disk. Real and complex interval bounds were chosen for a single transverse crossing of its critical height on each lift of the arc. The six arms from the branch point exhaust the boundary ends and supply a slit through which a vertical lift below that height cannot escape.
* 11:21–11:24. Verified the angular mean, the crossing condition and the integrated cost over the whole detuning band. The argument uses no assumption that the largest cost occurs at an endpoint for the explicit parameters. Both the large-clock limit at fixed strip height and the later increase in strip height are analytic.
* 11:24–11:26. Examined alternative quadratic comparisons. The pointwise inequality of the lower proof has equality states at the limiting polar angle. Sharpness of that individual inequality does not settle the joint requirements at other detunings. No matching lower and upper construction or reduction of arbitrary controls to sweeps is asserted.

## Reproduction

The recorded runs used Python 3.14.11. The two checks have different purposes.

* `python -I check.py` uses the standard library. The determinant identity, Laurent first variation and edge-integral derivative polynomial agree at eight exact rational substitutions, enough for polynomial identities of the indicated degrees. The lower coefficient is approximately 0.11824412200127 and the right derivative of the upper family is approximately −0.73277828381171. Three finite examples with dark waits of 0, 30 and 300 gave errors below 8 times 10 to the power −10 for the splice identity and below 10 to the power −5 for the logarithmic attenuation identity. The finite comparisons are diagnostics.
* `python -B certify.py` uses python-flint 0.9.0, with assertions enabled. The 100-bit interval proof passed. Mean and cost error allowances are bounded by 0.00014957 and 0.00010756 respectively. The certified upper ratio is enclosed at 0.32384375416974208533269973958. The [independent review](audit.md) covers both analytic arguments and a [separate review](audit.md#independent-audit-of-the-explicit-pulse) includes a second enclosure using different meshes and real formulas for the square root.

## SHA256 identifiers

* `lower.md` 918CEADFF659B0440EED19339615083938489163EA2268E22E836AEE91A1E7BD
* `upper.md` 14BF1C8F6EFD73E28256DA7601F573CCBAA631D323DA37E11DDDCBB1B42B0B45
* `certified.md` 0D73B5654442B93669D83AFD2C4451643F6173DF70B4666C67B6C4F8F1D04B5F
* `check.py` 3AF1F17733A07D1A4D48FC68F905FA9B67F61901FEFDEA440C7A775A9B82F4AD
* `certify.py` 61F283B146115DF364DD44A2564C69A1F5CC797C823F88E5326C4B22E86205B8
* `polynomial.md` 841E6C4E345361C7C5B365A5DE7AF6A50EF7DB791EAEE6C4498C039AA5ABB218
* `polynomial.py` CC6920835D0789BA57695F14CD65708046381A34664212EEDE02EF1EB5B9AF1A

## Polynomial improvement

11:27–11:34. Searched for polynomial amplitudes and clocks by constrained optimization of the circle mean and the integrated cost. Fixed the resulting degree-seven coefficients as rationals and checked the conditions on the full band using `python -B polynomial.py` with python-flint 0.9.0. The annular calculation enclosed the mean's second derivative in absolute value below 80. The mean and cost error allowances were respectively below 0.000464 and 0.000461. The certified upper ratio is 0.29897999876371963147504092265 up to the displayed rounding. The optimization process only produces a candidate. The proof uses the fixed coefficients and the interval check.
