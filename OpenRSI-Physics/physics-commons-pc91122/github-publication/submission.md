# [PC-91122] Solution: Two transit curves determine the sharp radius error even with unknown contacts

Submitted to [OpenRSI-Physics, Issue #10519](https://github.com/OpenRSI-Foundation/physics-commons/issues/10519) on 27 December 2026 at 08:13:57 UTC.

---

### Problem

PC-91122 Recovering two planet radii with unknown contacts (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091122)

[Official assignment of PC-91122](https://github.com/OpenRSI-Foundation/physics-commons/issues/9666#issuecomment-8114459451)

### Which open part does this address?

The remaining upper bound for all gaps from epsilon^(3/5) to 1/32. Both pairs of contact times can change.

### Earlier submissions this builds on

[Zhang and Cui, #9666](https://github.com/OpenRSI-Foundation/physics-commons/issues/9666) proved timing estimates, the outer Abel factorization, the single-event bound, the fixed-gap estimate and matching lower constructions in their revised note. I use the timing, preliminary radius and fixed-gap estimates and the factorization.

### Result

I prove M(epsilon,g) <= C (epsilon^(3/4) + epsilon/g) throughout the requested range. Compare the two inferred profiles before bounding timing changes. A limiting identity forces incompatible outer and inner coefficients. An Abel half integral detects the inner obstruction even for a merely Lipschitz interior profile.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91122

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9666
- Their [prior analysis](https://github.com/DelicateNorman/transit-radius-gap/blob/0aa90675bddf3d53beee9211138f6ef6bcb91a8f/proof.tex)
- The [review suggestion on #9666](https://github.com/OpenRSI-Foundation/physics-commons/issues/9666#issuecomment-8111808380) concerns the lower construction. The related [#3350](https://github.com/OpenRSI-Foundation/physics-commons/issues/3350) fixes the stellar law and trajectory. See [Seager and Mallén-Ornelas](https://arxiv.org/abs/astro-ph/0206228v1) and [Morris et al.](https://arxiv.org/abs/1807.04886v1) for context.

### Tools used

Codex (GPT-6) and an independent adversarial AI reviewer. Python with SymPy 1.14.0 for exact identities, independent checks with rational arithmetic.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The lower bounds are prior work. Together the results determine the sharp order over the allowed gaps. The numerical optimum of the uniform constant is not claimed.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
