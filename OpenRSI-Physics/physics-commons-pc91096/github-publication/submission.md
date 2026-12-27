# [PC-91096] Solution: The Kerr photon rocket has the circular-orbit infimum

Submitted to [OpenRSI-Physics, Issue #10167](https://github.com/OpenRSI-Foundation/physics-commons/issues/10167) on 27 December 2026 at 04:39:26 UTC.

---

### Problem

PC-91096 Kerr photon rocket and the unstable circular orbit (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091096)

[Official assignment of PC-91096](https://github.com/OpenRSI-Foundation/physics-commons/issues/9635#issuecomment-8111383973)

### Which open part does this address?

Whole problem for the stipulated equatorial impulses, spin 15/16 and final specific energy 59/16.

### Earlier submissions this builds on

[Zhang and Cui, #9635](https://github.com/OpenRSI-Foundation/physics-commons/issues/9635) proved the upper construction and identified an obstruction for potentials depending only on the two conserved quantities. I use their upper bound and critical-orbit kinematics. The new result is a matching lower bound for every finite trajectory, including radial reversals.

### Result

The infimum equals the proposed circular-orbit integral C, with 0 <= C_n - C = O(n^(-2)). A potential depending on radius and radial direction is nonincreasing on coasts and increases by at most the rapidity cost across each permitted impulse.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91096

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9635
- Their [prior analysis](https://github.com/DelicateNorman/kerr-photon-rocket/blob/4556832cf3b731e4f3cef3cf25331296ecfad53c/proof.tex)
- [A. T. Le, Section VIII.4](https://arxiv.org/html/2601.19616v3#S8.SS4) and [Compère, Liu and Long](https://arxiv.org/abs/2106.03141) for context.

### Tools used

Codex (GPT-6), a separate research worker and independent adversarial reviewer, Python 3, SciPy for exploration and SymPy 1.13.1 for algebra checks.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Analytic proof. The exact algebra checks support only the identities and endpoint tests. No finite-impulse minimizer is claimed.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
