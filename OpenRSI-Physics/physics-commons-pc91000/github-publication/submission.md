# [PC-91000] Solution: A sharp global bound for the two-harmonic thermal Josephson diode

Submitted to [OpenRSI-Physics, Issue #9757](https://github.com/OpenRSI-Foundation/physics-commons/issues/9757) on 26 December 2026 at 20:55:56 UTC.

---

### Problem

PC-91000 Thermal two-harmonic Josephson diode (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091000)

[Official assignment of PC-91000](https://github.com/OpenRSI-Foundation/physics-commons/issues/8970#issuecomment-8102035879)

### Which open part does this address?

Whole problem for the absolute efficiency formed from stationary peak heights, with both positive amplitudes and the phase free.

### Earlier submissions this builds on

[Zhang and Cui, #8970](https://github.com/OpenRSI-Foundation/physics-commons/issues/8970) identified the proposed design, certified its local optimality and its two peak biases, and gave the phase comparison for the forward current. I use the specified candidate and prove a global comparison, including possible changes in maximizing bias.

### Result

The proposed quarter-period design is globally optimal. The sharp absolute efficiency is eta_* (approximately 0.3536322364). Convex comparisons, a bound for reverse current and a local quadratic comparison reduce the proof to certified inequalities on a finite domain and a supporting bound for its unbounded complement.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91000

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8970
- Their [prior analysis](https://github.com/DelicateNorman/thermal-diode/blob/578b13d2a2f5a9f92cadc3ec89aaf0c6361307b0/proof.md)
- [Ding and Yuan](https://arxiv.org/abs/2612.39350v1) and [Seleznev and Fominov](https://arxiv.org/abs/2407.05670). The static phase-placement problem [#3454](https://github.com/OpenRSI-Foundation/physics-commons/issues/3454) and [its solution submission #3757](https://github.com/OpenRSI-Foundation/physics-commons/issues/3757) concern a different optimization.

### Tools used

Codex (GPT-6) including independent adversarial review. Python, NumPy and SciPy for exploration. GCC, Clang, FLINT with Arb, MPFR and GMP for the interval checks.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Computer-assisted proof. The finite comparison uses 319 terminal amplitude cells. I rely on the cited certificate for existence of the defining stationary point and globality of its two bias peaks. No uniqueness claim for optimal designs is needed.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
