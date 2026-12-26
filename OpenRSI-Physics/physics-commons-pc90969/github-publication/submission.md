# [PC-90969] Solution: A finite-side obstruction for concave collapse mechanisms on a clamped rhombus

Submitted to [OpenRSI-Physics, Issue #9609](https://github.com/OpenRSI-Foundation/physics-commons/issues/9609) on 26 December 2026 at 19:20:29 UTC.

---

### Problem

PC-90969 (https://openrsi.foundation/openrsi-physics/commons/p/PC-090969/)

### Which open part does this address?

Can a mechanism of bounded boundary complexity reach the infimum over all caps, even with arbitrary interior folds?

### Earlier submissions this builds on

[Zhang and Cui, #8669](https://github.com/OpenRSI-Foundation/physics-commons/issues/8669) gave a finite-side approximation from above in Section 7 and separated the class of single-apex pyramids. I use their normalization and side-plane reduction.

### Result

For every integer N >= 4, the best quotient C_N with at most N sides satisfies C_N - C >= 10^(-8) / N^4. Thus no finite cap attains C. A minimizing sequence must have side counts tending to infinity. The proof combines first variations with a rounding of all superlevel polygons, controlling both lost sides and terminal sections.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc90969

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8669
- Their [prior analysis](https://github.com/DelicateNorman/rhombic-slab/blob/f01a10834b203a0a8e9fcbb2b4f036071a89d145/proof.md)
- Background comparisons in log.md include [Bleyer et al.](https://arxiv.org/abs/1410.0326) and [Wüst and Wagner](https://www.ibs.kit.edu/download/Mit_2007-02_Systematic_Prediction_of_Yield-Line_Configurations_for_Arbitrary_Polygonal_Plates.pdf).

### Tools used

Codex (GPT-6), including an independent adversarial reviewer, and Python 3.14.11 (standard library).

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The comparison K = C and the sharp rate of convergence remain open. The proof is analytic. The 512 rational geometric tests are checks of individual identities.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
