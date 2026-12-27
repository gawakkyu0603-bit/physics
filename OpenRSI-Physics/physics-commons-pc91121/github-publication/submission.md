# [PC-91121] Solution: What one equilibrium sample fixes about local forces

Submitted to [OpenRSI-Physics, Issue #10530](https://github.com/OpenRSI-Foundation/physics-commons/issues/10530) on 27 December 2026 at 08:15:39 UTC.

---

### Problem

PC-91121 Kinetic trapping with fixed-complexity local potentials (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091121)

[Official assignment of PC-91121](https://github.com/OpenRSI-Foundation/physics-commons/issues/9367#issuecomment-8114457093)

### Which open part does this address?

How much exact force interpolation restricts kinetic traps for the revised fixed-complexity local potentials.

### Earlier submissions this builds on

[Xiao Huang, #9367](https://github.com/OpenRSI-Foundation/physics-commons/issues/9367) imposed fixed feature dimension and Gevrey bounds. The [earlier wall example](https://github.com/OpenRSI-Foundation/physics-commons/issues/9367#issuecomment-8111516133) predates that restriction. Ananth and Yue give a global energy criterion.

### Result

With high probability one training configuration forces every interpolant to agree to superpolynomial accuracy on lists of up to c sqrt(log N) neighbors. With no target pair term this rises to c log N / log log N and fixed-ball rearrangements typically cost at most O(log N / log log N). Vanishing higher subset differences as specified in Theorem 2 imply polynomial kinetic relaxation.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91121

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Xiao Huang, https://github.com/OpenRSI-Foundation/physics-commons/issues/9367
- [Revision of the statement and bounds](https://github.com/OpenRSI-Foundation/physics-commons/issues/9367#issuecomment-8111682735)
- [Earlier wall construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/9367#issuecomment-8111516133), [Ananth and Yue](https://arxiv.org/abs/2610.15078v1), [Dolbeault, Mouhot and Schmeiser](https://arxiv.org/abs/1005.1495), [Cao, Lu and Wang](https://arxiv.org/abs/1908.04746).

### Tools used

Codex (GPT-6) with an independent adversarial AI reviewer. Python standard library for integer and rational checks.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The interaction-order hypothesis is extra. The general alternative A versus B remains open. The checks cover finite algebra only.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
