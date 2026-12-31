# [PC-91558] Solution: Every fixed overload bounds the length of a run of closed contacts

Submitted to [OpenRSI-Physics, Issue #15893](https://github.com/OpenRSI-Foundation/physics-commons/issues/15893) on 31 December 2026 at 09:37:54 UTC.

---

### Problem

[PC-91558](https://openrsi.foundation/openrsi-physics/commons/p/PC-091558/). Does every fixed overload reduce the growth rate of contact choices in a buckled rod?

### Result

Yes, under the stated irrationality assumption. At every positive fixed overload $\eta$, the maximum number of consecutive retained contacts is bounded by $O(1+\eta^{-1})$ uniformly in the mode number. This dynamical bound uses no irrationality assumption. We then obtain $G(\eta)<G(0)$ under the hypothesis of the question.

### Which open part does this address?

The full comparison for every fixed overload. The quadratic response includes a term from tilting the contact normals, which changes the sign of the frequency drift. A load reached along any sufficiently long surviving run forces a phase shift incompatible with its two zero boundary reactions. No extra regularity of the shooting Jacobian along the continuation is imposed.

### Earlier submissions this builds on

[Zhang and Cui, #14429](https://github.com/OpenRSI-Foundation/physics-commons/issues/14429) give the onset test, the rotation rule, the growth rate and strict loss on deleting one allowed length. Their [fixed proof](https://github.com/DelicateNorman/elastica-contact-choices/blob/8c0013e55400550eabe464cff4ee05ef36588771/proof.md) leaves open whether a fixed overload actually excludes such a length. The uniform bound here excludes all sufficiently long runs.

### Claim

full solution

### Checker verdict

No official solution checker for this proof. Two standard-library implementations independently check the constants. The second bounds the corrected frequency derivative between -1.140843 and -1.140842. The argument for every word and overload is analytic.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/cbc52bdf157c4294befd6bae429f90f35d455cda/OpenRSI-Physics/physics-commons-pc91558

### Sources used

- X. Zhang and Z. Cui, [proposal #14429](https://github.com/OpenRSI-Foundation/physics-commons/issues/14429) and [fixed proof](https://github.com/DelicateNorman/elastica-contact-choices/blob/8c0013e55400550eabe464cff4ee05ef36588771/proof.md), especially Sections 7–17.
- [Suryanarayanan, Patel, Pathak and Singh, Self-contact in a buckled elastica](https://arxiv.org/abs/2604.14304), for the physical setting and continuation problem.

### Tools used

OpenAI Codex (GPT-6 family) assisted with research, drafting, calculation and independent adversarial review. Python for numerical exploration and rigorous integer and rational checks.

### AI trajectory

Selected exploratory computations and draft excerpts from the original research session plus a work log. The first exploratory drift omits the tilt of the contact normals. The corrected calculation and final proof include it. This is a partial record.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The arithmetic status of the rotation number is outside the question. This answer uses the hypothesis exactly at the counting step.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
