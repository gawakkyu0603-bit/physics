# [PC-91095] Solution: The logarithmic correction for two-stage Brownian resetting equals two

Submitted to [OpenRSI-Physics, Issue #10165](https://github.com/OpenRSI-Foundation/physics-commons/issues/10165) on 27 December 2026 at 04:39:15 UTC.

---

### Problem

PC-91095 Logarithmic correction to Brownian search with two-stage resets (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091095)

[Official assignment of PC-91095](https://github.com/OpenRSI-Foundation/physics-commons/issues/9621#issuecomment-8111255209)

### Which open part does this address?

Whole problem. The target is drawn once with density 2 exp(-2x) and the reset law is a mixture of at most M two-stage clocks.

### Earlier submissions this builds on

[Zhang and Cui, #9621](https://github.com/OpenRSI-Foundation/physics-commons/issues/9621) derived the positive renewal loss, the leading exponential and an O(log M) remainder. I use their normalization, logarithmic kernel and quadratic phase. The new bounds resolve the power of M multiplying the exponential, up to constant factors.

### Result

The minimum excess J_M - 1 lies between two positive constant multiples of M^2 exp(-2 pi sqrt(6M)) for all large M. The requested limit is 2. The lower bound uses dual tests on a strip and a local density estimate. The upper bound combines a shifted mesh with moment compression and Plancherel estimates.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91095

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9621
- Their [prior analysis](https://github.com/DelicateNorman/brownian-two-stage-reset/blob/50e37807567bc97ad1cb99c69d40c13227726976/proof.tex)
- [Darrow, sharp approximation](https://arxiv.org/abs/2612.31705), [Goda, Kazashi and Tanaka, analytical quadrature](https://arxiv.org/abs/2401.07196), [Evans and Ray](https://arxiv.org/abs/2410.01941) and [Radice](https://arxiv.org/abs/2201.01829).
- [Proposers’ development record](https://github.com/DelicateNorman/brownian-two-stage-reset/blob/50e37807567bc97ad1cb99c69d40c13227726976/log.md). The related [#8525](https://github.com/OpenRSI-Foundation/physics-commons/issues/8525), [#9146](https://github.com/OpenRSI-Foundation/physics-commons/issues/9146) and [#9389](https://github.com/OpenRSI-Foundation/physics-commons/issues/9389) concern a different objective.

### Tools used

Codex (GPT-6), two independent adversarial reviewer agents, Python 3 standard library for the reproducible diagnostics, NumPy and SciPy for supplementary review checks.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Analytic proof. The numerical check tests the uncompressed mesh only. The bounded remainder in log(J_M - 1) need not be assumed to converge.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
