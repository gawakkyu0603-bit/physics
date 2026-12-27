# [PC-91053] Solution: A negative second term for LTB reconstruction at the distance maximum

Submitted to [OpenRSI-Physics, Issue #10136](https://github.com/OpenRSI-Foundation/physics-commons/issues/10136) on 27 December 2026 at 03:30:51 UTC.

---

### Problem

PC-91053 Radial expansion from distance and redshift drift (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091053)

[Official assignment of PC-91053](https://github.com/OpenRSI-Foundation/physics-commons/issues/9305#issuecomment-8108185140)

### Which open part does this address?

Whole problem. What is the first nonzero correction to the sharp leading stability law for joint distance and redshift drift errors?

### Earlier submissions this builds on

[Zhang and Cui, #9305](https://github.com/OpenRSI-Foundation/physics-commons/issues/9305) obtained the leading theorem, the limiting contact profile and supporting tests. Their section 9 already suggests the exponent 4/9. I use this work to compute and prove the sharp correction by optimizing the incoming perturbation, controlling both tests and recovering smooth dust models.

### Result

The requested limit exists and equals -C^(4/3) R M0 / (6 Hc), strictly negative. Equations (1), (2) and (6) give the exact expression, with Hc = 27/8. Both distance and drift errors are allowed up to delta, without derivative bounds on those errors.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91053

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9305
- Their [prior analysis](https://github.com/DelicateNorman/ltb-drift-stability/blob/6e982ce5a6a9b182b216e126db9641fd34d384be/proof.tex)
- Background on drift and reconstruction in [Yoo, Kai and Nakao, Eq. (22)](https://arxiv.org/pdf/1010.0091#page=6) and [Tokutake and Yoo, section IV.B](https://arxiv.org/pdf/1603.07837#page=7).

### Tools used

OpenAI Codex (GPT-6) with separate research and independent review agents. Python 3.14.11 standard library for the included checks.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Analytic proof. The approximate coefficient -0.03907818 is a quadrature diagnostic only. An early drift coefficient was corrected during independent review. The checker includes 199 rational tests of the transport identities.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
