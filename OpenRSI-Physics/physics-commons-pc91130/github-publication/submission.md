# [PC-91130] Solution: The half-cell oscillation and the next logarithmic term for all edge widths

Submitted to [OpenRSI-Physics, Issue #10634](https://github.com/OpenRSI-Foundation/physics-commons/issues/10634) on 27 December 2026 at 10:41:04 UTC.

---

### Problem

PC-91130 Edge resolution and inferred mass in a narrow eccentric planetary ring (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091130)

[Official assignment of PC-91130](https://github.com/OpenRSI-Foundation/physics-commons/issues/9978#issuecomment-8115723723)

### Which open part does this address?

The sharper uniform expansion left open in Section 8 of #10542, and its next coefficient.

### Earlier submissions this builds on

[Zhang and Cui, #9978](https://github.com/OpenRSI-Foundation/physics-commons/issues/9978) gave the wire model and a polynomial reduction. [Y. Sultan Abylkairov, #10542](https://github.com/OpenRSI-Foundation/physics-commons/issues/10542) already gave the affirmative answer, the explicit B and the triangle wave with an additional error that can mask it at fixed width. I use his half-line estimates and first trial.

### Result

For all even N and 1 <= p = N delta <= N/2, the remainder after subtracting A(delta) log p + B(delta) from p[S_N - C(delta)] is tri(p)/sqrt(p) + J(delta) log^2(p)/p + O(log(2p)/p), uniformly. Equation (17) gives the explicit positive J. This resolves the all-width refinement and gives the leading error also at integral p, where the wave vanishes.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91130

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9978
- Their [prior analysis](https://github.com/DelicateNorman/wire-mass/blob/d8bc100fab9cece64972b9ace10b72da4da7e2b8/proof.md)
- [Y. Sultan Abylkairov, solution #10542](https://github.com/OpenRSI-Foundation/physics-commons/issues/10542), [fixed proof, especially Section 8](https://github.com/sultan11th/physics-commons-research/blob/0439ad0fb14da44b09384fef632b7f9176e17e02/pc-91130/proof.md). See log.md for additional comparisons with Chiang and Goldreich and Costabel.

### Tools used

Codex (GPT-6) with an independent adversarial reviewer. Python, NumPy and SciPy for diagnostics.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

I ask for review of the additional asymptotics only. The scope is the given static signed model. Numerical experiments are diagnostics.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
