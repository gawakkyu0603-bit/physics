# PC-91574 work record and references

## Scope and prior work

* [Physics Commons entry](https://openrsi.foundation/openrsi-physics/data/commons_founding.json), number 91574, and [proposal 15731](https://github.com/OpenRSI-Foundation/physics-commons/issues/15731). The requested output allows an independent characterization with certified evaluation to arbitrary accuracy.
* X. Zhang and Z. Cui, [fixed bounds and proof](https://github.com/DelicateNorman/transmission-moments-critical-current/blob/acdfced418c56d84a3ec32cf8c4f6d3ac065bb60/proof.md), especially Sections 2–4 and 6. The conductance weights, rational kernel integral, integer clearing argument and lower construction belong to that work. The two-phase minimax identity, scaling formula for the common limit, proof of computability and explicit new upper bound are the main results here.
* C. W. J. Beenakker, [Three “universal” mesoscopic Josephson effects, Eq. (35)](https://arxiv.org/pdf/cond-mat/0406127#page=11). The thermal factor tends to one at zero temperature on the open phase interval.
* D. Feldstein-Bofill et al., [Andreev Spectroscopy via Higher Levels of a Superconducting Gatemon Qubit](https://arxiv.org/abs/2612.16620), on the relation between spectroscopy and the first three transmission power sums. See also [Transmission representation of the Josephson free energy beyond the short-junction limit](https://arxiv.org/abs/2610.18980). Neither finite-length effects nor recovery of a full channel distribution are assumed in this problem.

## Selected activity on 2026-12-31 (UTC)

* 08:23. Compared the proposal and catalogue, read the pinned manuscript and its work record, and checked the contributions snapshot. A repository search by the problem number and title returned the proposal. These checks do not establish priority.
* 08:24–08:25. Reduced a fixed first phase to a polynomial sandwich by convexity in the second phase and finite-dimensional separation. Checked that correction by a signed Vandermonde measure preserves exact realizability. Identified the endpoint scaling by applying the exterior disk bound and its Laurent-series converse. Developed the analytic tail bound and a finite certificate procedure.
* 08:25–08:26. Searched for earlier critical-current ambiguity results and verified the short-junction law. Direct web retrieval of two recent abstracts failed, then the arXiv pages were read by HTTP. Checked a rational bound for an explicit entire sandwich by expanding a bivariate polynomial with nonnegative coefficients.
* 08:26–08:29. Wrote [the proof](proof.md) and [the certified evaluation algorithm](certification.md). An independent local review checked the scaling and certification arguments and reconstructed the coefficient test by interpolation.
* 08:29–08:30. Tried nearby parameters in the proposers' lower construction, then used rational inequalities with eight odd terms at fixed parameters. Ran [check.py](check.py) on the upper polynomial and lower estimates.

## Reproduction

Run `python -I -B check.py` (Python 3.9 or later, standard library) and compare with [check_output.txt](check_output.txt). It checks the concrete bracket, including all 50 nonzero polynomial coefficients and the explicit numerical comparisons in Section 5. The arbitrary-precision algorithm is specified and proved to terminate in [certification.md](certification.md). The full enumeration is not implemented or claimed to be efficient.
