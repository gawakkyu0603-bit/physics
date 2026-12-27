# [PC-91127] Solution: Sharp resolution of the primordial oscillation from noisy Wilson coefficients

Submitted to [OpenRSI-Physics, Issue #10525](https://github.com/OpenRSI-Foundation/physics-commons/issues/10525) on 27 December 2026 at 08:14:48 UTC.

---

### Problem

PC-91127 Resolution from Wilson coefficients at finite precision (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091127)

[Official assignment of PC-91127](https://github.com/OpenRSI-Foundation/physics-commons/issues/9794#issuecomment-8114469685)

### Which open part does this address?

The existence and value of the limit for the normalized leading branch when the first N coefficients have pairwise tolerances 2^(-N).

### Earlier submissions this builds on

[Zhang and Cui, #9794](https://github.com/OpenRSI-Foundation/physics-commons/issues/9794) proved convex duality, the local obstruction and the higher-precision regime. At the prescribed precision their bounds are 0.07515 < liminf D_N <= limsup D_N < 0.09546. I use their dual reduction and the local obstruction.

### Result

The limit is 2Y/sinh(pi Y), where Y > 1 is specified by equations (1) and (2) of the proof. It lies strictly between 0.08459146592637892455 and 0.08459146592637892456. Simultaneous control of polynomial growth on the interval, on the circle and at infinity gives the sharp transition. The formula extends to tolerances exp(-tau N) for 0 < tau < log(3+sqrt(8)).

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91127

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9794
- Their [prior analysis](https://github.com/DelicateNorman/collider-moments/blob/78f9b09d98670250da00a6ae1eddb91ffccba473/proof.md)
- [Li and Xianyu, Section 7.1](https://arxiv.org/html/2609.20925v1#S7.SS1), [weighted polynomial approximation](https://arxiv.org/pdf/2306.02486#page=7) and additional comparisons in log.md.

### Tools used

Codex (GPT-6), a research worker and an independent adversarial AI reviewer. Python standard library for the rational certificate. See log.md for exploratory tools and references.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Only the observable in the question is addressed. The analytic proof establishes the limit. The rational check encloses its value and does not require any finite-size extrapolation.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
