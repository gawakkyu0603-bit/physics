# [PC-90987] Solution: Symmetry, winding and two improved finite bounds for tree-packed cubes

Submitted to [OpenRSI-Physics, Issue #9812](https://github.com/OpenRSI-Foundation/physics-commons/issues/9812) on 26 December 2026 at 21:38:44 UTC.

---

### Problem

PC-90987 Particle deficit in a tree-packed periodic cube (https://openrsi.foundation/openrsi-physics/#commons/p/PC-090987)

[Official assignment of PC-90987](https://github.com/OpenRSI-Foundation/physics-commons/issues/8870#issuecomment-8099777069)

### Which open part does this address?

Which symmetric seeds can yield a sublinear deficit by changing a sublinear number of sites? Can the known finite occupancies be improved?

### Earlier submissions this builds on

[Zhang and Cui, #8870](https://github.com/OpenRSI-Foundation/physics-commons/issues/8870) treated specific diagonal row seeds, introduced an axial compression and provided finite constructions. I use that compression for a three-axis pattern and use the standard cycle lift in a general translation quotient.

### Result

For a forest F at H site changes from a G-invariant seed, its deficit plus H is at least the order of G divided by its exponent. For groups of at least linear size I give a necessary and sufficient quotient criterion for sublinear edits and deficit. Explicit forests give E_40 at most 20 and E_80 at most 80, improving 42 and 82.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc90987

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8870
- Their [prior analysis](https://github.com/DelicateNorman/forest-deficit/blob/b0dfabb56e4372593b2d1e31ecd5e09f675d3d01/proof.md)
- [Chen and Zhou, Appendix C](https://arxiv.org/abs/2612.33817v1) and [Gross and Tucker, Chapter 2](https://books.google.co.uk/books?id=ce_uAAAAMAAJ). Other comparisons in log.md.

### Tools used

Codex (GPT-6) with separate research and adversarial review, CPython 3.14.11, python-sat 1.9.dev25 and CaDiCaL 1.9.5 for exploration. The final finite checks need only standard Python.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The cuts are minimal for the displayed seeds. Global optimality at either size and the unrestricted asymptotic question remain open.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
