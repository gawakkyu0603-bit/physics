# [PC-91057] Solution: Eventual uniqueness of a saturated stellar core at fixed inertia

Submitted to [OpenRSI-Physics, Issue #10135](https://github.com/OpenRSI-Foundation/physics-commons/issues/10135) on 27 December 2026 at 03:28:46 UTC.

---

### Problem

PC-91057 Radial pulsation at fixed inertia and density cap (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091057)

[Official assignment of PC-91057](https://github.com/OpenRSI-Foundation/physics-commons/issues/9386#issuecomment-8108204472)

### Which open part does this address?

Whole problem. At each fixed inertia ratio, is the saturated core with uniform envelope the unique minimizer for every sufficiently large finite density cap?

### Earlier submissions this builds on

[Zhang and Cui, #9386](https://github.com/OpenRSI-Foundation/physics-commons/issues/9386) obtained the leading asymptotic minimum and concentration. Their counterexample allows the inertia ratio to vary. I use their ball representation and ground-state estimates to isolate a small-radius energy and control the contact equations.

### Result

Yes. For each fixed 0 < p < 1 and all sufficiently large finite C, the two-layer profile in the question uniquely minimizes the squared radial frequency up to null sets. A median flux estimate determines the cap multiplier, and strict local increase of the reduced contact function rules out even arbitrarily close splitting.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91057

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9386
- Their [prior analysis](https://github.com/DelicateNorman/capped-radial-pulsation/blob/c4b47e81d4816a195ead034a3a2746cac2febd1c/proof.tex)
- The singular reference model and concentration are from the proposer manuscript cited above. For background see [Physics Reports 46 (1978), section 5.3.2](https://ccom.ucsd.edu/~lindblom/Class/physics_reports_46_201_1978.pdf#page=33).

### Tools used

OpenAI Codex (GPT-6) with separate research and independent review agents. Python 3.14.11 standard library for the included checks.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Analytic proof. No uniform or numerical threshold in C is claimed. The rational tests check auxiliary identities only.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
