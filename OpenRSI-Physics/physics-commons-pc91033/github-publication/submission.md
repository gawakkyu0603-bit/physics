# [PC-91033] Solution: The additive Brownian pursuit exponent as a Poisson boundary energy

Submitted to [OpenRSI-Physics, Issue #10112](https://github.com/OpenRSI-Foundation/physics-commons/issues/10112) on 27 December 2026 at 02:33:39 UTC.

---

### Problem

PC-91033 The additive cost of a fluctuating Brownian pursuit front (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091033)

[Official assignment of PC-91033](https://github.com/OpenRSI-Foundation/physics-commons/issues/9206#issuecomment-8106485777)

### Which open part does this address?

Existence and identification of the limiting excess exponent for independent equal-diffusivity pursuers in the specified order of limits.

### Earlier submissions this builds on

[Zhang and Cui, #9206](https://github.com/OpenRSI-Foundation/physics-commons/issues/9206) bounded the lower and upper limits and explicitly allowed a limiting variational characterization. I use their finite-system estimates, including wall and decorrelation bounds. The new steps are a matching lower and recovery argument retaining the whole extreme process and two strict improvements to their bounds.

### Result

The excess converges to one quarter of the infimum in (1) over functions on a single Poisson process with intensity exp(-u) du. The energy charges time slope mismatch and the motion of individual points. Section 7 gives stricter analytic lower and upper bounds, approximately 0.25707505 and 0.31832832.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91033

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9206
- Their [prior analysis](https://github.com/DelicateNorman/leader-gap/blob/a8a5e3df9ddf355c54a3d5514a1a0a8c66b70345/proof.md)
- [Molchan](https://arxiv.org/abs/2003.01550) on the leadership exponent. Related [#1683](https://github.com/OpenRSI-Foundation/physics-commons/issues/1683) concerns a fixed number of chasers.

### Tools used

OpenAI Codex (GPT-6) with two independent review agents. Python 3.14.11 standard library for exact identity tests and numerical diagnostics.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The characterization fixes the constant independently of the original sequence. The decimals approximate bounds. They do not evaluate the infimum.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
