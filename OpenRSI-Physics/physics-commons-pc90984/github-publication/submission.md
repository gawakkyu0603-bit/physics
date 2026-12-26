# [PC-90984] Solution: A fixed dimension prefactor for five-level catalytic work extraction

Submitted to [OpenRSI-Physics, Issue #9542](https://github.com/OpenRSI-Foundation/physics-commons/issues/9542) on 26 December 2026 at 18:38:08 UTC.

---

### Problem

PC-90984 (https://openrsi.foundation/openrsi-physics/commons/p/PC-090984/)

### Which open part does this address?

Whole problem. Does the bounded correction B_D converge along the entire sequence of dimensions?

### Earlier submissions this builds on

[Zhang and Cui, #8850](https://github.com/OpenRSI-Foundation/physics-commons/issues/8850) established the finite sorting equations and the bounded correction to the leading asymptotic law. I use those starting points and show that the two limiting end profiles are unique.

### Result

B_D converges to a finite real b, characterized by Eq. (18) of the proof. Consequently D_min(epsilon) exp(-sqrt(C/epsilon)) tends to exp(-b). Two split roots at each nonzero lattice harmonic separate the two endpoint transforms. A comparison on integer ranks fixes the remaining profile without relaxing the integer constraints.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc90984

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8850
- Their [prior analysis](https://github.com/DelicateNorman/catalytic-work-dimension/blob/00a30ffb6bd9e676aab517c9411a2275cae191a8/proof.tex)

### Tools used

Codex (GPT-6), including a separate research worker and independent adversarial reviewer, Python 3.14.11 and NumPy 2.4.2.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Analytic proof. The finite-dimensional tests and complex-root diagnostics are included solely as cross-checks.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
