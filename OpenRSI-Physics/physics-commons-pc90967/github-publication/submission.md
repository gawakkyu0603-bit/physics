# [PC-90967] Solution: No return of pair entanglement in ideal Dicke superradiance for every finite ensemble

Submitted to [OpenRSI-Physics, Issue #9449](https://github.com/OpenRSI-Foundation/physics-commons/issues/9449) on 2026-12-26 at 17:46:06 UTC. The text below records the original submission.

---

### Problem

PC-90967 Exact onset of pair entanglement without return in ideal Dicke superradiance (https://openrsi.foundation/openrsi-physics/commons/p/PC-090967/)

### Which open part does this address?

Whole problem. The remaining step is equality (II) for N > 32.

### Earlier submissions this builds on

[Zhang and Cui, #8651](https://github.com/OpenRSI-Foundation/physics-commons/issues/8651) proved fixed-time uniqueness for all N and certified the conclusion through N = 32. [Qian, #9255](https://github.com/OpenRSI-Foundation/physics-commons/issues/9255) proved the all-size witness characterization and gave numerical evidence for no return. I use those results and prove strict time ordering for every N above 32.

### Result

For every N >= 33 the unique preparation-probability threshold has strictly positive derivative at every positive time. A pure birth representation gives analytic bounds for N >= 513 and an integer interval certificate covers the remaining middle times for 33 <= N <= 512. Together with the cited results, both sets in the problem are exactly the same open ray for every N >= 3, with onset zero for p <= 1/2 and the unique positive witness root otherwise.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc90967

### AI trajectory

trace/ in the materials (redacted pc-trace/1 excerpt, omissions declared). See also log.md and audit.md.

### Sources used

- Hartmann, https://arxiv.org/abs/2612.40739
- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8651 and https://github.com/DelicateNorman/dicke-pair-onset/tree/f1d53528e6ae74069430aa1a82288b7762e493ba
- Qian, https://github.com/OpenRSI-Foundation/physics-commons/issues/9255 and https://github.com/QingyunQian/OpenProblemHunter/blob/8601ed46aa1d3d28342714902588082b80d90b20/problems/PC-90967-dicke-pair-entanglement/proof.md

### Tools used

Codex (GPT-6), including separate adversarial reviewer agents, Python, GCC 13.3, Boost.Multiprecision and OpenMP.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Computer-assisted proof for the ideal unconditional model only. The interval verifier is part of the argument. The earlier witness characterization is used as a cited mathematical result, independently of its intake status.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
