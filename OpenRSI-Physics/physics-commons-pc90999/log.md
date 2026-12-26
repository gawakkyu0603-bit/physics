# PC-90999 research and verification record

**Scope.** 26 December 2026 UTC, 27 December in Japan. This record covers the development and checks of the answer in [solution.md](solution.md). It is a factual summary. No issue was filed and no organizer was contacted in this work.

## Sources and scope of comparison

* Checked the [accepted proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8969) and [assignment](https://github.com/OpenRSI-Foundation/physics-commons/issues/8969#issuecomment-8102026012) against the supplied local record. The two comments visible at review were intake and acceptance of the problem. Repository searches for “90999” or “090999” and for “Plummer” with “flux” returned the proposal.
* Read Xinglang Zhang and Zhiqing Cui's [fixed paper source](https://github.com/DelicateNorman/plummer-escape-flux/blob/0a7368ffae596f06e152f75aca35b74c3670389a/proof.tex) through GitHub at commit 0a7368ffae596f06e152f75aca35b74c3670389a. The normalization and pressure inversion conventions follow Sections 1 and 4. Their analysis of crossing orbits only, logarithmic mean, ordinary-limit benchmark and three-component construction are prior results. Their quoted strict lower bound is 1.0015234. Their numerical checkers were not rerun here.
* Web searches on Plummer escape crossing flux at fixed moments, “90999”, “Plummer” and “Physics Commons” returned general Plummer material without an identified answer to the stated question. This limited comparison does not establish global priority. The gamma modulus formulas used in the small example were verified at [NIST DLMF 5.4.3–4](https://dlmf.nist.gov/5.4#E3) and [5.5.1](https://dlmf.nist.gov/5.5#E1).

## Development and checks

* **20:27–20:30 UTC.** Derived the two log-energy kernels in the coordinates $u=4Eh$, including the tangential mass at a coalescing pair of roots. A bound from the full pressures controls the log strips, and projection to the radial label can only enlarge the crossing observable. Chose a fixed interior $h$-interval to carry the radial population, so the new term vanishes near the center. The signed correction uses only the two lowest angular powers. Its extension to inaccessible points is capped.
* **20:30–20:34 UTC.** Wrote the proof of both passages between the full physical model and periodic measures. Checked the central quotient $(t-p)/(x^6(1-x^2))$, the one-sided smoothing of the energy cutoff, and the angular mesh near a circular orbit. The LP has explicitly bounded coefficient errors. The size bound is meant to prove convergence and gives an impractical general computation.
* **20:34–20:36 UTC.** A floating-point search with Python, NumPy and SciPy considered periodic densities supported at a radial, intermediate and circular label. Single-frequency optimization gave a value around 1.00306. Multi-frequency exploratory computations gave larger candidates without a certificate here. The proof retains only the simple single-frequency choice $\omega=10$, $d=1/7$, $b=13/2$. The amplitude moduli permit rational bounds without computing any complex phases. No optimality of this finite trial is asserted.
* **20:36 UTC.** The standard-library checker enclosed the peak in $[1.0030185542,1.0030185543]$, checked the positivity loads, 66 polynomial inverse tests and constants in the convergence estimates. The lower bound on the original supremum uses the lifting lemma as well as these arithmetic checks.

## Reproduction

Run `python -B -X utf8 check.py` with assertions enabled. The [saved output](check-output.txt) is from CPython 3.14.11. The exploratory calculations used NumPy 2.4.2 and SciPy 1.17.1. The checker needs neither. The proof of the general LP procedure is analytic. No instance of the very large program in Section 5 was solved and no formal proof assistant was used.
