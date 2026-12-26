# [PC-90999] Solution: A convergent two-sided computation of the Plummer escape-flux constant

Submitted to [OpenRSI-Physics, Issue #9745](https://github.com/OpenRSI-Foundation/physics-commons/issues/9745) on 26 December 2026 at 20:45:37 UTC.

---

### Problem

PC-90999 Sharp near-escape flux at fixed Plummer moments (https://openrsi.foundation/openrsi-physics/#commons/p/PC-090999)

[Official assignment of PC-90999](https://github.com/OpenRSI-Foundation/physics-commons/issues/8969#issuecomment-8102026012)

### Which open part does this address?

Whole problem via the requested alternative of a certified two-sided procedure to arbitrary tolerance. One continuous physical equilibrium must realize each lower construction along its whole subsequence.

### Earlier submissions this builds on

[Zhang and Cui, #8969](https://github.com/OpenRSI-Foundation/physics-commons/issues/8969) supplied the pressure identities, benchmarks for ordinary limits and logarithmic means, and bounds 1.0015234 < C_* <= 1.2648536. I retain the full angular population in the limiting measure, including circular orbits, and repair both physical pressures when lifting periodic trials.

### Result

For each integer n >= 16 a finite rational linear program gives an interval of width at most 20000/n containing C_*. The proof controls both directions of approximation and gives a single nonnegative equilibrium for each lower trial. Separately, an explicit three-label oscillatory trial proves C_* > 1.0030185.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc90999

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8969
- Their [prior analysis](https://github.com/DelicateNorman/plummer-escape-flux/blob/0a7368ffae596f06e152f75aca35b74c3670389a/proof.tex)
- [Dejonghe](https://academic.oup.com/mnras/article/224/1/13/1273158) on degeneracy at fixed dispersions. [DLMF 5.4](https://dlmf.nist.gov/5.4) and [5.5](https://dlmf.nist.gov/5.5) for the gamma identities.

### Tools used

Codex (GPT-6), with independent adversarial review by a separate Codex agent. NumPy and SciPy assisted exploration. The checker uses CPython 3.14.11 with its standard library.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The general procedure is very large. Its error bounds are analytical. I did not run the full linear programs. The small trial, inverse tests and numerical constants have a separate rational certificate.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
