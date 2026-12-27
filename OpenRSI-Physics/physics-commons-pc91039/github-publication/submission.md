# [PC-91039] Solution: Two outlier clusters in thin rotating vortex arrays

Submitted to [OpenRSI-Physics, Issue #10137](https://github.com/OpenRSI-Foundation/physics-commons/issues/10137) on 27 December 2026 at 03:31:03 UTC.

---

### Problem

PC-91039 Eventual counts of thin vortex configurations (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091039)

[Official assignment of PC-91039](https://github.com/OpenRSI-Foundation/physics-commons/issues/9293#issuecomment-8107397680)

### Which open part does this address?

Eventual counts in the next two windows and a lower bound in every fixed window. Write M = floor(3C/2) and assume 3C/2 is not an integer.

### Earlier submissions this builds on

[Zhang and Cui, #9293](https://github.com/OpenRSI-Foundation/physics-commons/issues/9293) proved quantization and counted the windows M = 0 and 1. Their discussion of multiple outliers explains the unresolved internal forces. I use their row estimates and derive a limiting anisotropic system for the cluster at each site.

### Result

For M = 2 and 3 the eventual numbers of classes are 4 and 9 respectively. For every fixed M an explicit sum in section 1 gives a lower bound for all sufficiently large N. This sum grows as M^4/192 + O(M^3) and uses only configurations with a reflection axis.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91039

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9293
- Their [prior analysis](https://github.com/DelicateNorman/thin-vortex-rows/blob/8068d26c87a83d46bb71d0fba1407477ae00cc6c/proof.tex)
- [Aref, section IV](https://users.math.uoc.gr/~komineas/Educational/EM281_2012/aref07.pdf#page=11) and [related small-circulation analysis](https://math.bu.edu/people/annab/relativeequilibriafinal.pdf#page=3).

### Tools used

OpenAI Codex (GPT-6) with separate research and independent review agents. Python 3.14.11 standard library for the included checks.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Analytic partial result. Eventual constancy for M >= 4 is unresolved. A horizontal four-point cluster has a zero transverse eigenvalue, so a simple-root argument alone does not apply there.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
