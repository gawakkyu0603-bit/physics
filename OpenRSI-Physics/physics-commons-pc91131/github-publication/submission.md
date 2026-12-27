# [PC-91131] Solution: Signed point probes have the same leading count as positive probes

Submitted to [OpenRSI-Physics, Issue #10631](https://github.com/OpenRSI-Foundation/physics-commons/issues/10631) on 27 December 2026 at 10:40:27 UTC.

---

### Problem

PC-91131 Ion probes under a rippled conducting cover (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091131)

[Official assignment of PC-91131](https://github.com/OpenRSI-Foundation/physics-commons/issues/9993#issuecomment-8116312283)

### Which open part does this address?

The leading threshold for arbitrary real weights, including small nonzero total weights and arbitrarily close sites.

### Earlier submissions this builds on

[Zhang and Cui, #9993](https://github.com/OpenRSI-Foundation/physics-commons/issues/9993) established the covariance reduction, the positive-weight construction and the bounds for signed and balanced probes. Their Sections 4 to 10 and 13 are used here.

### Result

The limit of epsilon times the minimum number of probes is pi/(4 sinh 1). The new estimate controls the damped moment tail uniformly for every signed configuration. Reciprocal reflection gives an outer circle at a first passage. If no passage occurs, Jensen averaging offsets the constant part of every pole correction for a quotient of Blaschke products. The relative tail is then negligible below the threshold, so signed probes cannot improve the leading count.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91131

### AI trajectory

trace/derivation.md and log.md contain selected research milestones, commands and results. Raw session material is omitted. See audit.md for independent checks.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9993
- Their [prior analysis](https://github.com/DelicateNorman/ion-cover/blob/b999d3d7c231ed0698e89630fa61bd56b0d62fe0/proof.md)
- [Proposal by Zhang and Cui, fixed PDF](https://github.com/DelicateNorman/ion-cover/blob/b999d3d7c231ed0698e89630fa61bd56b0d62fe0/proof.pdf), especially Sections 4 to 15.

### Tools used

Codex (GPT-6) with independent adversarial review. Python standard library with exact rational arithmetic.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

This concerns the prescribed periodic strip and a strict reversal. There is no estimate of a minimum signal size.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
