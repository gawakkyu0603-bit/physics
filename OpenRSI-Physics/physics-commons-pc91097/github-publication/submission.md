# [PC-91097] Solution: Single rejection bands for thermal radiation with a uniform slope threshold

Submitted to [OpenRSI-Physics, Issue #10224](https://github.com/OpenRSI-Foundation/physics-commons/issues/10224) on 27 December 2026 at 05:00:57 UTC.

---

### Problem

PC-91097 Free-energy maximization with a spectral slope constraint (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091097)

[Official assignment of PC-91097](https://github.com/OpenRSI-Foundation/physics-commons/issues/9637#issuecomment-8111385887)

### Which open part does this address?

Partial answer. All temperature ratios and budgets for sufficiently large slope limits, with structural results at every positive slope limit.

### Earlier submissions this builds on

[Zhang and Cui, #9637](https://github.com/OpenRSI-Foundation/physics-commons/issues/9637) proved single-band optimality for sufficiently small rejected power at fixed slope and temperature ratio. I use their marginal-gain structure and tail rearrangement. The large-slope theorem here is uniform over both temperature and rejected power.

### Result

There is an absolute finite L_* such that one finite band is optimal for every L >= L_*, every temperature ratio and every budget. For any L > 0 at most three ramps are needed. Near full rejection the optimizer is unique at fixed L and temperature ratio. For each L >= 1 and each temperature ratio, distinct optimizers coexist at some interior budget.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91097

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9637
- Their [prior analysis](https://github.com/DelicateNorman/radiation-notch/blob/8c33c7f6435605d3bba40c60f12e91ac29284ecb/proof.md)
- Related but distinct: [Zhang and Cui, #9398](https://github.com/OpenRSI-Foundation/physics-commons/issues/9398) and [Soga, #10115](https://github.com/OpenRSI-Foundation/physics-commons/issues/10115) on PC-91058 concern a prescribed family, not optimization over all Lipschitz profiles.

### Tools used

Codex (GPT-6), a research worker and separate adversarial reviewers. One reviewer contributed to Part I, Section 6, checked separately. The diagnostic scripts use Python 3 and SciPy 1.17.1. Additional review calculations used python-flint.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

No explicit threshold is claimed. The general smaller-slope existence problem remains open. Coexistence does not rule out a single-band optimizer.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
