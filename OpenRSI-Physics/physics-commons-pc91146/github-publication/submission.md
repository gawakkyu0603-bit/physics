# [PC-91146] Solution: Two-sided bounds on single-photon counting error under unknown static detuning

Submitted to [OpenRSI-Physics, Issue #10691](https://github.com/OpenRSI-Foundation/physics-commons/issues/10691) on 27 December 2026 at 12:55:58 UTC.

---

### Problem

PC-91146 What is the sharp single-photon error coefficient for a two-level emitter with an unknown static detuning? (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091146)

[Official assignment of PC-91146](https://github.com/OpenRSI-Foundation/physics-commons/issues/10140#issuecomment-8118575755)

### Which open part does this address?

A stronger unrestricted lower bound and an explicit family of pulses with a smaller uniform upper bound.

### Earlier submissions this builds on

[Zhang and Cui, #10140](https://github.com/OpenRSI-Foundation/physics-commons/issues/10140) established the logarithmic scale and bounds of about 0.013304 and 0.384234. I use their count probabilities, harmonic measure argument and hyperbolic secant benchmark.

### Result

For Q = E(gamma)/(gamma log(1/gamma)), the liminf is at least (1+1/sqrt(2))/(4 sqrt(2)) times (2/pi) arctan(1/sqrt(2)), greater than 0.1182441220. The limsup is strictly below 0.299. The lower estimate allows arbitrary finite dark intervals. The upper estimate uses a polynomial amplitude factor and a separate polynomial clock, certified over the full detuning band.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91146

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/10140
- Their [prior analysis](https://github.com/DelicateNorman/one-photon-band/blob/c11022e3ec9f119cd34a196a478d3e5c1db57c72/proof.md)
- [Fischer et al. on re-excitation](https://arxiv.org/abs/1708.05444), [Magland on pulse synthesis](https://arxiv.org/abs/0903.4363), [Hagedorn and Joye on exponentially small transitions](https://arxiv.org/abs/math-ph/0309012). See the research log for further sources.

### Tools used

Codex (GPT-6), independent internal adversarial review, Python with python-flint 0.9.0 for the interval certificates. Assertions must be enabled.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Parts I and II give analytic improvements. Parts III and IV use interval calculations to certify two explicit upper bounds. The coefficient is not determined and convergence remains open.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
