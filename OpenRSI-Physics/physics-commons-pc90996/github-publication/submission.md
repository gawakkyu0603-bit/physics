# [PC-90996] Solution: Two injection energies identify a reversible three-state cooling environment

Submitted to [OpenRSI-Physics, Issue #9738](https://github.com/OpenRSI-Foundation/physics-commons/issues/9738) on 26 December 2026 at 20:41:53 UTC.

---

### Problem

PC-90996 Identification of three-state magnetic switching from two injection energies (https://openrsi.foundation/openrsi-physics/#commons/p/PC-090996)

[Official assignment of PC-90996](https://github.com/OpenRSI-Foundation/physics-commons/issues/8963#issuecomment-8101692971)

### Which open part does this address?

Whole problem, including the exceptional integer cases where rational independence of the three rows is unavailable.

### Earlier submissions this builds on

[Zhang and Cui, #8963](https://github.com/OpenRSI-Foundation/physics-commons/issues/8963) gave the spectral reduction, injection invariants, tail comparison, one-line ambiguities and identification at full rational rank. I use these results and address the remaining low-rank possibilities.

### Result

At any two distinct positive injection coordinates, equality of both ideal spectra forces equality of the ordered cooling coefficients and the physical-time generator. A monotone Rayleigh quotient excludes return to the injection direction, and at rational rank two an observed determinant fixes the two retained coefficients. If the omitted ones differ, the polynomial normal forces a strictly increasing and a strictly decreasing function to agree at both injections.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc90996

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8963
- Their [prior analysis](https://github.com/DelicateNorman/muon-switching/blob/7ae9773d26cbe3337d1be05f8bcab65921ed30a7/proof.md)
- Physical background in [Lipari, Lusignoli and Meloni](https://arxiv.org/abs/0704.0718) and comparisons with [linear ODE identification](https://arxiv.org/abs/1910.03960) and [multiple experiments](https://arxiv.org/abs/2011.10868) in log.md.

### Tools used

Codex (GPT-6) with separate research agents and two independent reviewers. The supplied checks use CPython 3.14.11 and its standard library.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The assertion concerns exact identification with detailed balance, three distinct fields and the stated equilibrium injection law. No noise stability estimate is claimed. The code checks polynomial identities and exact derivatives in two examples. The universal proof is analytical.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
