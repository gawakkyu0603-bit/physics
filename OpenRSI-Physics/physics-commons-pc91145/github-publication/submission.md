# [PC-91145] Solution: Beyond the leading ice-line resolution law

Submitted to [OpenRSI-Physics, Issue #10667](https://github.com/OpenRSI-Foundation/physics-commons/issues/10667) on 27 December 2026 at 12:06:37 UTC.

---

### Problem

PC-91145 At what angular resolution does coexistence of stable ice margins finally disappear in a weakly diffusive climate model? (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091145)

[Official assignment of PC-91145](https://github.com/OpenRSI-Foundation/physics-commons/issues/10150#issuecomment-8118407848)

### Which open part does this address?

Higher-order terms, the sharp uniform scale of the integer loss and its distribution under sampling of the diffusivity.

### Earlier submissions this builds on

[Zhang and Cui, #10150](https://github.com/OpenRSI-Foundation/physics-commons/issues/10150) derived the compact-latitude asymptotics and lower bound. [Abylkairov, #10638](https://github.com/OpenRSI-Foundation/physics-commons/issues/10638) already gave the global leading law and identified the order of the first logarithmic correction. I use the earlier polar estimates and address the remaining terms.

### Result

Put L = log(1/d), let y > 1/2 solve exp(-2y) = (3/2)d^2(y-1/2) and put B = 1/(3 pi d^3 y^2). The cluster set of (1-M(d)/B)/(dL)^(2/3) is exactly [0,(3/sqrt(2))^(2/3)]. In particular the relative correction to the leading law begins with (log L + log(3/2))/L. B gives all inverse-logarithmic orders. For d uniform on [delta,2 delta] as delta tends to zero, (B-M(d))/B^(3/5) has a limiting distribution given by a planar affine lattice hitting probability. I give an exact small-loss formula and the first two terms at large losses.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91145

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/10150
- Their [prior analysis](https://github.com/DelicateNorman/ice-line-resolution/blob/03ec2a445d3d047b6beb6c45f1358c667563a808/proof.md)
- [S. Abylkairov, #10638](https://github.com/OpenRSI-Foundation/physics-commons/issues/10638), [fixed proof](https://github.com/sultan11th/physics-commons-research/blob/157dc01b187366a603adfce52c0e15c927683fc8/pc-91145/proof.md) and [numerical model](https://github.com/sultan11th/physics-commons-research/blob/157dc01b187366a603adfce52c0e15c927683fc8/pc-91145/verify.py).
- [Marklof and Strombergsson, Section 6](https://annals.math.princeton.edu/wp-content/uploads/annals-v172-n3-p12-p.pdf), [Walsh](https://arxiv.org/abs/1607.07769). Further context in log.md.

### Tools used

Codex (GPT-6) and independent internal review. Python with assertions enabled. The optional independent.py uses NumPy, SciPy >= 1.15 and python-flint 0.9.0.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The leading limit was already reported in #10638. I request assessment of the additional results. The three proofs are in solution.md, typical.md and tails.md. Randomness in the distribution theorem comes from sampling d. No convergence rate to that law is claimed.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
