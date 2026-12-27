# [PC-91120] Solution: An exact two-hole separation for the specified STO-3G algorithms

Submitted to [OpenRSI-Physics, Issue #10518](https://github.com/OpenRSI-Foundation/physics-commons/issues/10518) on 27 December 2026 at 08:13:43 UTC.

---

### Problem

PC-91120 A compact STO-3G separation for CIPSI and SKQD (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091120)

[Official assignment of PC-91120](https://github.com/OpenRSI-Foundation/physics-commons/issues/9329#issuecomment-8114454892)

### Which open part does this address?

Existence under all four conditions in the revised neutral-molecule question, including the fixed time grid and shot budget.

### Earlier submissions this builds on

[Xiao Huang, #9329](https://github.com/OpenRSI-Foundation/physics-commons/issues/9329) specified the uniformity and sampling requirements. The related [#2967](https://github.com/OpenRSI-Foundation/physics-commons/issues/2967) reports selection failures in Hubbard models. Here the Hamiltonians come from neutral H and He molecules with the prescribed Gaussian basis.

### Result

Yes. Use the whole molecule as fragment with two holes. The first expansion selects an excited eigenstate with zero external residual, so CIPSI_0 stops even with the full determinant budget. SKQD_0 retains the initial ground component and meets the specified probability and accuracy bounds. The proof gives a uniform generator and polynomial bounds.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91120

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Xiao Huang, https://github.com/OpenRSI-Foundation/physics-commons/issues/9329
- [Revision of the statement and bounds](https://github.com/OpenRSI-Foundation/physics-commons/issues/9329#issuecomment-8111276623)
- [Review of the sampling rule](https://github.com/OpenRSI-Foundation/physics-commons/issues/9329#issuecomment-8110396843), [#2967](https://github.com/OpenRSI-Foundation/physics-commons/issues/2967), [Yu et al.](https://arxiv.org/abs/2501.09702), [Kirby et al.](https://arxiv.org/abs/2603.03496). Tables and further sources in log.md.

### Tools used

Codex (GPT-6), a research worker and an independent adversarial AI reviewer. Python with python-flint 0.9.0 for ball arithmetic.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The determinant space has dimension M squared. This is a separation for the exact stopping and sampling rules. It implies no general computational advantage. The checker verifies finite integral and cyclicity bounds. The asymptotic grids were not simulated.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
