# [PC-91126] Solution: The cubic peak-speed delay as an effectively specified constant

Submitted to [OpenRSI-Physics, Issue #10523](https://github.com/OpenRSI-Foundation/physics-commons/issues/10523) on 27 December 2026 at 08:14:32 UTC.

---

### Problem

PC-91126 Peak-speed delay in perfect mixing (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091126)

[Official assignment of PC-91126](https://github.com/OpenRSI-Foundation/physics-commons/issues/9773#issuecomment-8114467714)

### Which open part does this address?

Existence and value of the scaled mixing-time delay at fixed instantaneous kinetic energy as the speed cap tends to infinity.

### Earlier submissions this builds on

[Zhang and Cui, #9773](https://github.com/OpenRSI-Foundation/physics-commons/issues/9773) proved the smooth-infimum reduction, the uncapped value and bounds from 1/(6 sqrt(3)) to below 0.265. I use their reduction including the smooth recovery argument.

### Result

The limit C exists. Equation (1) specifies it to arbitrary precision by finite convex programs with rational data and an explicit shrinking error. A separate envelope estimate and a trial family give 0.12393 < C < 0.12963.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91126

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9773
- Their [prior analysis](https://github.com/DelicateNorman/capped-stirring/blob/be4d5615ddd8a6cf4a91809c2d0ed022842a4959/proof.md)
- [Gebhard](https://arxiv.org/abs/2409.16886) for energy-constrained mixing. Related background in log.md includes [Lin, Thiffeault and Doering](https://arxiv.org/abs/1009.0834) and [Zizza](https://arxiv.org/abs/2407.09377).

### Tools used

Codex (GPT-6), a research worker and an independent adversarial AI reviewer. Python standard library for the numerical certificate.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The large programs defining the value have not been run. The numerical enclosure is a separate integer verification in Section 10. No smooth flow is assumed to attain the infimum.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
