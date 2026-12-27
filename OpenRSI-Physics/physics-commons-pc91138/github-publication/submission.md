# [PC-91138] Solution: Uniform prism counts with obtuse angles and curved walls

Submitted to [OpenRSI-Physics, Issue #10636](https://github.com/OpenRSI-Foundation/physics-commons/issues/10636) on 27 December 2026 at 10:45:45 UTC.

---

### Problem

PC-91138 Do arbitrary acute shores give this two-term gravity-wave count in a prismatic tank? (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091138)

[Official assignment of PC-91138](https://github.com/OpenRSI-Foundation/physics-commons/issues/10064#issuecomment-8117316357)

### Which open part does this address?

Additional geometric cases and a uniform estimate beyond the original acute triangular problem. See (A2) in extension.md.

### Earlier submissions this builds on

[Zhang and Cui, #10064](https://github.com/OpenRSI-Foundation/physics-commons/issues/10064) proposed the coefficient and established the special-angle cases. [Y. Sultan Abylkairov, #10618](https://github.com/OpenRSI-Foundation/physics-commons/issues/10618) already reports the original result and a simply connected extension with straight ends through right angles. I address limitations discussed there, with a different index argument.

### Result

The same two-term count, with the corner contributions added, holds uniformly for angles in compact subsets of (0,2 pi) under the geometric controls in (A1)-(A2). Multiple separated free segments and holes are allowed. The O(T^(2/3)) remainder persists for C^(1,gamma) walls with gamma > 1/2. The general modulus bound gives an o(T) remainder even with only an angular modulus tending to zero. The proof reduces the strip to one propagating mode and determines an end integral by an auxiliary length average, then compares curved ends to sectors.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91138

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/10064
- Their [prior analysis](https://github.com/DelicateNorman/prism-waves/blob/c3a597187d8ebf2445ebddb3ba8c9b1a81acc5f8/proof.md)
- [Y. Sultan Abylkairov, #10618](https://github.com/OpenRSI-Foundation/physics-commons/issues/10618), [fixed note, Theorem 1 and Section 10](https://github.com/sultan11th/physics-commons-research/blob/a1dc2bf6547af1999083d97128578b4c42974e10/pc-91138/proof.md).
- [Mayrand, Senécal and St-Amant](https://doi.org/10.1017/S0305004121000712), [Levitin et al.](https://arxiv.org/abs/1709.01891) and the kernel references in log.md.

### Tools used

Codex (GPT-6) with adversarial review of the base proof and extension. Python standard library for finite checks.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The additional result is a geometric extension. I do not claim priority for the original formula or a smaller exponent. Angles above pi refer to the mathematical mixed boundary problem. The finite diagnostics do not prove the asymptotics.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
