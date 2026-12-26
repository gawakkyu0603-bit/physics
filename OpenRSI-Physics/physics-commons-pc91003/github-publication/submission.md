# [PC-91003] Solution: The exact Heawood–Pappus pressure crossing in cubic networks

Submitted to [OpenRSI-Physics, Issue #9746](https://github.com/OpenRSI-Foundation/physics-commons/issues/9746) on 26 December 2026 at 20:45:55 UTC.

---

### Problem

PC-91003 The Heawood and Pappus pressure crossing (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091003)

[Official assignment of PC-91003](https://github.com/OpenRSI-Foundation/physics-commons/issues/8979#issuecomment-8102065673)

### Which open part does this address?

Whole problem, for all finite nonempty simple cubic bipartite graphs without four-cycles, including disconnected graphs.

### Earlier submissions this builds on

[Zhang and Cui, #8979](https://github.com/OpenRSI-Foundation/physics-commons/issues/8979) established the two reference spectra and a pressure bound through 0.6666693. I use their local incidence description, line sums and slot partitions. The new comparison applies different polynomials at different points after removing a chord from the clipped spectral function.

### Result

The maximum of 2P(mu) - mu is H throughout [0, mu_*]. Heawood and Pappus are the only connected maximizers at the crossing. Every other connected graph has a score deficit of at least 1/1350000 there. Pappus alone among connected graphs is optimal on the next interval of length 1/1500000.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91003

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/8979
- Their [prior analysis](https://github.com/DelicateNorman/cubic-fermion-pressure/blob/cb7af95a1487210488ca6ddcfadc8d6bc72e3918/proof.pdf)
- [Prior local recursion](https://github.com/DelicateNorman/cubic-fermion-pressure/blob/cb7af95a1487210488ca6ddcfadc8d6bc72e3918/local.py), [van Dam, Haemers and Koolen](https://arxiv.org/abs/1210.8273) and [Arizmendi and Fernandez Hidalgo](https://arxiv.org/abs/2102.13237).

### Tools used

Codex (GPT-6) and independent adversarial review by a separate Codex agent. Exploratory linear programs used SciPy. The proof checker uses CPython 3.14.11 with its standard library.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Computer-assisted proof with exact scalar certificates and 496 local records. No enumeration of whole graphs or conjectured graph size cutoff is used.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
