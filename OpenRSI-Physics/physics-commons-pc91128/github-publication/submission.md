# [PC-91128] Solution: A sharp level-set formula for the fourth-order critical-area penalty

Submitted to [OpenRSI-Physics, Issue #10526](https://github.com/OpenRSI-Foundation/physics-commons/issues/10526) on 27 December 2026 at 08:14:59 UTC.

---

### Problem

PC-91128 Critical-area penalty for elliptical weakening patches (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091128)

[Official assignment of PC-91128](https://github.com/OpenRSI-Foundation/physics-commons/issues/9905#issuecomment-8114762449)

### Which open part does this address?

Existence and effective characterization of the fourth-order coefficient over all admissible patches.

### Earlier submissions this builds on

[Zhang and Cui, #9905](https://github.com/OpenRSI-Foundation/physics-commons/issues/9905) reduced the penalty to a fourth angular harmonic, analyzed ellipses and gave strict two-sided bounds. I use their reduction and disk calculation.

### Result

The limit exists and equals 225(M_0-M)/(8 lambda) with the scalar quadratic minimizations in equations (3) and (4). Positive rearrangement deficits give a lower bound for arbitrary moving slip levels. Weighted approximation recovers the cost by smooth area-preserving transports. Section 7 gives converging upper and lower brackets with a stopping test.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91128

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9905
- Their [prior analysis](https://github.com/DelicateNorman/fault-ellipse/blob/56693b26687e34f37344e300f747c2d591b60dc4/proof.md)
- [Christ, Theorem 1](https://arxiv.org/abs/1706.02007), [Ros-Oton and Serra, Corollary 1.6](https://arxiv.org/abs/1207.5985), [Dyda, Kuznetsov and Kwaśnicki](https://arxiv.org/abs/1509.08529). See log.md for the scope of the literature comparison.

### Tools used

Codex (GPT-6) and two independent adversarial AI reviewers. Python with NumPy for local numerical tests and rational arithmetic for prefactors.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

No optimal patch regularity is assumed. I have not computed the limit numerically. The checks only test the normalization and the local variation at individual pairs of radii.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
