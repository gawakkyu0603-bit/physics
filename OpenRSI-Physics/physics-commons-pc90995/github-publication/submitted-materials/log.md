# PC-90995 research and verification record

## Scope and sources

27 December 2026 JST. The [accepted proposal #8955](https://github.com/OpenRSI-Foundation/physics-commons/issues/8955) was read from the issue record. I checked all fourteen sections of Xinglang Zhang and Zhiqing Cui's [fixed supporting note](https://github.com/DelicateNorman/peakless-fit/blob/ffe00fdcf80f7bbbaabb76045141819f18651ca3/proof.md) and their [research log](https://github.com/DelicateNorman/peakless-fit/blob/ffe00fdcf80f7bbbaabb76045141819f18651ca3/log.md). The exact metric, pair-sum representation, separated equal-strength construction, three-mode example at one target and narrow-band theorem are prior results. Their example supplies the first material in the certificate table.

GitHub searches in OpenRSI-Foundation/physics-commons for “PC-90995” and “peakless” each returned only #8955. The other title and body matches for “Kovacs” concerned different problems by title. A web search on variation diminution, derivatives of exponential ratios and Bernstein bases supplied general background. These limited searches do not establish priority.

I checked [Mandal et al., Section II.3 and the text discussing Fig. 3](https://arxiv.org/html/2612.05461v1) on step normalization, the 3% and 0.6% same-direction steps and the finite sum of squared errors. The all-time logarithmic objective and calibrated Maxwell spectrum are the proposers' mathematical specification. [Prados and Brey, Section 4.2](https://arxiv.org/html/0911.4015v2) study stationarity in the readout time. Abstract-level checks covered [Mandal et al. on non-affinity](https://arxiv.org/html/2501.02343v1), [Degro and Dzubiella on response times](https://arxiv.org/html/2612.11231v1) and [Degro et al. on optimal preparation](https://arxiv.org/html/2612.26056v1). No experimental count is inferred from the mathematical fit.

## Analytic work

The investigation addressed three questions.

1. Can separated transitions be counted without assumptions on the signs of endpoint projections? Multiplication of the trial derivative by the squared normalization yields strictly positive diagonal partials. On each intervening gap the rescaled derivative in (5) has a positive second derivative. The estimates use a lower bound on every coordinate of the active displacement in absolute value. They do not require comparable logarithmic gap sizes.
2. For a fixed trial time, how many targets can make it stationary? Ordered signs of the cumulative velocities and positive two-by-two minors of the metric give a bound on sign changes in the exponential polynomial in the target. This gives one additional target exactly when the derivative of the baseline distance is nonzero.
3. Can pair-sum elimination certify all the true waits of a fixed material? The successive endpoint differences in (8) become sparse polynomials in the target survival after a common positive scaling. Positivity of the physical target displacement fixes both end signs.

Exploratory sign tests included three to ten modes. Raw pair-sum coefficient differences can exhibit seven changes already for three modes. The boundary test is more useful on the positive trial axis. These exploratory observations supply no general root bound. A separate numerical search in three to six modes found no verified violation of the conjecture. Neither the search nor any fitted numerical root location is used as proof.

## Reproduction

Run `python -X utf8 check.py` with assertions enabled. The recorded run used CPython 3.14.11 on Windows with only the standard library. The script checks rational inequalities for the analytic estimates, computes rigorous logarithm enclosures using the odd-power series, eliminates the largest remaining pair sum at each stage, and covers the entire target-survival interval by closed dyadic boxes. In a box it rounds coefficient bounds outward and maximizes possible sign changes by tracking the two possible terminal signs. The upper endpoint of each monomial uses the larger argument for a nonnegative upper coefficient and the smaller argument for a negative one.

A development version used the wrong endpoint in the upper monomial bound. It contradicted the known three-mode example and was corrected before recording results. The current check asserts lower/upper ordering and reproduces a five-change upper bound in that case. The five covers use 7, 11, 17, 24 and 25 terminal boxes in the order printed in `check-output.txt`. This proves at most three strict minima in each listed material, including every positive target wait. It does not assert existence of three in every row.

The program checks constants and finite certificates. The general separated-spectrum and second-target proofs are analytic. No formal proof-assistant verification is claimed. The general count at intermediate spacings remains unresolved.
