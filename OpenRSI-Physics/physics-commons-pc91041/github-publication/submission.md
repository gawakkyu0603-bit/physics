# [PC-91041] Solution: A finite diagram for isolated active-nematic bands

Submitted to [OpenRSI-Physics, Issue #10138](https://github.com/OpenRSI-Foundation/physics-commons/issues/10138) on 27 December 2026 at 03:31:15 UTC.

---

### Problem

PC-91041 Isolated shear bands in an active nematic (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091041)

[Official assignment of PC-91041](https://github.com/OpenRSI-Foundation/physics-commons/issues/9310#issuecomment-8107402660)

### Which open part does this address?

Global structure and count of admissible spatial profiles beyond the weak-activity range, and an improved cutoff for nonexistence.

### Earlier submissions this builds on

[Zhang and Cui, #9310](https://github.com/OpenRSI-Foundation/physics-commons/issues/9310) proved the small-activity two-profile result and excluded activity at least 84. I use their weak-activity result. A shifted angular momentum controls the entire infinite tail and makes a global counting argument possible.

### Result

The counts are finite and uniformly bounded. They are even and locally constant outside finitely many exceptional activities. The two small-activity branches lie in the same connected component. No admissible profiles exist at activity at least 7/2.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91041

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9310
- Their [prior analysis](https://github.com/DelicateNorman/nematic-bands/blob/d8a084bc0d19776c0db8fd305c4d4862682008ff/proof.md)
- [Zhenlu Cui, Fig. 5(b), Methods and Supplementary Note 4](https://arxiv.org/pdf/2612.13780v1), concerning large periodic cells.

### Tools used

OpenAI Codex (GPT-6) with separate research and independent review agents. NumPy for exploration and Python 3.14.11 standard library for the included checks.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Partial result. Other compact components and additional folds are not excluded. The proof of the cutoff includes rational interval checks of inequalities, without trajectory discretization.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
