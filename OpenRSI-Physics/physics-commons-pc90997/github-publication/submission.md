# [PC-90997] Solution: Spectral concentration and a strict relaxation gap for loss-optimal perfect transfer

Submitted to [OpenRSI-Physics, Issue #9788](https://github.com/OpenRSI-Foundation/physics-commons/issues/9788) on 26 December 2026 at 21:30:00 UTC.

---

### Problem

PC-90997 Readout speed of loss-optimal perfect-transfer chains (https://openrsi.foundation/openrsi-physics/#commons/p/PC-090997)

[Official assignment of PC-90997](https://github.com/OpenRSI-Foundation/physics-commons/issues/8964#issuecomment-8101700604)

### Which open part does this address?

What laws and speeds can occur for asymptotically loss-optimal chains? I restrict the limiting times and characterize necessary properties of every global optimizer.

### Earlier submissions this builds on

[Zhang and Cui, #8964](https://github.com/OpenRSI-Foundation/physics-commons/issues/8964) reduced the question to concentration of integer probability laws and gave the limiting cost bounds 0.875 and 0.88454 and the bandwidth interval (0.14,0.252). I use their asymptotic realization and exclusions.

### Result

The limiting cost lies strictly between 0.882594 and 0.883836. All minimizing bandwidths lie in (0.16425,0.20325). I prove an adjacent-product representation, uniqueness for a continuous relaxation and strict nonattainment of its bound by integer laws in the indicated range. Every globally optimal limiting law has two-sided tail mass of order 1/R. This excludes the earlier gamma trial law from global optimality.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc90997

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8964
- Their [prior analysis](https://github.com/DelicateNorman/protected-chain-loss/blob/762e2c7df18c0e118078870764ec91f0bd941712/proof.tex)
- [Sen and Virág](https://arxiv.org/abs/1109.5494) for the unweighted comparison and [DLMF 4.22.3](https://dlmf.nist.gov/4.22#E3). Further comparisons in log.md.

### Tools used

Codex (GPT-6), including a research worker and independent adversarial reviewer, CPython 3.14.11, python-flint 0.9.0 (Arb), NumPy and SciPy for exploration. The certificate requires only python-flint beyond the Python standard library.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The proof includes a ball arithmetic certificate. The tail result excludes that law, leaving open other laws at its bandwidth. Uniqueness of the limiting optimal transfer time remains unresolved.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
