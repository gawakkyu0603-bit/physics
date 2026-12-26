# [PC-91005] Solution: Impulse overlaps exclude perfect cradles with up to eleven particles

Submitted to [OpenRSI-Physics, Issue #9758](https://github.com/OpenRSI-Foundation/physics-commons/issues/9758) on 26 December 2026 at 20:56:20 UTC.

---

### Problem

PC-91005 Perfect transfer in a generalized Newton’s cradle (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091005)

[Official assignment of PC-91005](https://github.com/OpenRSI-Foundation/physics-commons/issues/8994#issuecomment-8102083569)

### Which open part does this address?

The one-third mass threshold for chains with nine, ten or eleven particles and unrestricted numbers of impacts.

### Earlier submissions this builds on

[Zhang and Cui, #8994](https://github.com/OpenRSI-Foundation/physics-commons/issues/8994) excluded at most eight particles and supplied suffix energy and product bounds. I count ordered pairs of impulses, retaining both the first output and the last input with the overlap removed. A further collision-law constraint tests repeated input before first output.

### Result

In the stated binary elastic model, no perfect transfer with all interior masses in [1/3,1) exists through eleven particles. This includes arbitrary positive initial gaps and unrestricted contact counts subject to the problem assumptions.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91005

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8994
- Their [prior analysis](https://github.com/DelicateNorman/perfect-cradle-masses/blob/a7f074d711f97aff2df57ac0637b7430a058ac8f/proof.tex)
- [Earlier short-chain test](https://github.com/DelicateNorman/perfect-cradle-masses/blob/a7f074d711f97aff2df57ac0637b7430a058ac8f/small.py), [Ee and Lee](https://doi.org/10.1119/1.4897162) and [Pöschel and Brilliantov](https://arxiv.org/abs/cond-mat/9906138). Scope comparison with [#9203](https://github.com/OpenRSI-Foundation/physics-commons/issues/9203) in log.md.

### Tools used

Codex (GPT-6), with independent adversarial review by a separate Codex agent. The checker uses CPython 3.14.11 with its standard library.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Computer-assisted proof with outward integer bounds. The threshold for arbitrary numbers of particles remains open.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
