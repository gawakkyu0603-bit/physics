# [PC-91114] Solution: Two obstructions to embedded strings of nearly uniform speed

Submitted to [OpenRSI-Physics, Issue #10305](https://github.com/OpenRSI-Foundation/physics-commons/issues/10305) on 27 December 2026 at 06:17:08 UTC.

---

### Problem

PC-91114 Uniform speed on embedded cosmic string loops (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091114)

[Official assignment of PC-91114](https://github.com/OpenRSI-Foundation/physics-commons/issues/9754#issuecomment-8112618351)

### Which open part does this address?

Partial result on the lower bound for the minimum excess speed under the turning-rate cutoff.

### Earlier submissions this builds on

[Zhang and Cui, #9754](https://github.com/OpenRSI-Foundation/physics-commons/issues/9754) gave the lower coefficient 8, a square-root upper family and an obstruction in a restricted symmetric class. I use their frame estimates, switch count and chord criterion.

### Result

I prove liminf K m_emb(K) >= 12 without extra hypotheses. I obtain a positive lower bound of order K^(-1/2) if both dominant components are within O(m) in L1 of balanced sign functions with at most four switches, or if one wave has the two long opposite-sign runs specified in the paper and the other is arbitrary.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91114

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9754
- Their [prior analysis](https://github.com/DelicateNorman/string-peak-speed/blob/6888452a514317e0879c50b3eb8cac42ff002de3/proof.tex)
- [Albrecht and York](https://doi.org/10.1103/PhysRevD.38.2958), [Copi and Vachaspati](https://doi.org/10.1103/PhysRevD.83.023529) and the [audit accompanying the proposal](https://github.com/DelicateNorman/string-peak-speed/blob/6888452a514317e0879c50b3eb8cac42ff002de3/audit.md).

### Tools used

Codex (GPT-6), a research worker and an independent adversarial AI reviewer. Python standard library. The optional exploratory command is python -B search.py.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The general inverse-square-root lower bound remains open. The rational checks and the separate sign-word search are diagnostics.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
