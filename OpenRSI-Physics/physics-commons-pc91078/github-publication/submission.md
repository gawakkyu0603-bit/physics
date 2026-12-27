# [PC-91078] Solution: No loss of energy at a reservoir in optimal exclusion networks

Submitted to [OpenRSI-Physics, Issue #10221](https://github.com/OpenRSI-Foundation/physics-commons/issues/10221) on 27 December 2026 at 04:48:54 UTC.

---

### Problem

PC-91078 Minimizing current noise near a reservoir in exclusion networks (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091078)

[Official assignment of PC-91078](https://github.com/OpenRSI-Foundation/physics-commons/issues/9553#issuecomment-8110256294)

### Which open part does this address?

Partial answer on the continuum endpoint law. The order of the network and endpoint limits is unchanged.

### Earlier submissions this builds on

[Zhang and Cui, #9553](https://github.com/OpenRSI-Foundation/physics-commons/issues/9553) derived the limiting design problem and two-sided bounds of order x^(3/2). I use their variational identities and blow-up framework. Their Section 9 identifies possible loss of energy when taking rescaling limits.

### Result

A quadratic tail estimate and local energy convergence give exact energy saturation for every rescaling limit. The minimizing measure and all its tangents have no atoms. Every homogeneous tangent has the stated constant. The proposed law is equivalent to slow variation of the normalized endpoint mass, which need only be tested at two multiplicatively independent scales.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91078

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9553
- Their [prior analysis](https://github.com/DelicateNorman/quiet-exclusion-networks/blob/2417cf1770c0fa02d21f7d456daeda1d171de849/proof.tex)
- Background on exclusion current fluctuations: [Akkermans et al.](https://arxiv.org/abs/1306.3145) and [Derrida et al.](https://arxiv.org/abs/cond-mat/0310453).

### Tools used

Codex (GPT-6) with a research worker and a separate adversarial reviewer. Numerical diagnostics used Python 3.14, NumPy 2.4.2 and SciPy 1.17.1.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Excluding nonhomogeneous tangents remains open. The checks illustrate the ODE, tail and finite-string identities and are not used as a proof.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
