# [PC-91070] Solution: A single preservation threshold for band-limited static dephasing

Submitted to [OpenRSI-Physics, Issue #10126](https://github.com/OpenRSI-Foundation/physics-commons/issues/10126) on 27 December 2026 at 03:02:02 UTC.

---

### Problem

PC-91070 The bandwidth transition in static dephasing (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091070)

[Official assignment of PC-91070](https://github.com/OpenRSI-Foundation/physics-commons/issues/9474#issuecomment-8109330324)

### Which open part does this address?

The whole positive bandwidth axis, including whether the preservation set has a single endpoint and whether this endpoint is included.

### Earlier submissions this builds on

[Zhang and Cui, #9474](https://github.com/OpenRSI-Foundation/physics-commons/issues/9474) proved preservation for bandwidth at least 250, strict loss for bandwidth at most 10^(-6) and closedness. I use their cosine expansion and optimality test. The new argument controls the full intermediate region and proves a single crossing.

### Result

The unrestricted optimizer is unique for every positive bandwidth. Preserving the in-band Cauchy law costs nothing exactly at and above one threshold strictly between 0 and 1/20. Invariant coefficient boxes control the broad regime. A sensitivity estimate for the total density gives a strict crossing at the narrow end.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91070

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9474
- Their [prior analysis](https://github.com/DelicateNorman/dephasing-bandwidth-transition/blob/c1338e1836a3a0caade40fca4527b2b38daa29d1/proof.tex)
- The cosine expansion, signed contact map and residue test are from Sections 3 and 9 to 10 of that note.

### Tools used

OpenAI Codex (GPT-6) with separate research and adversarial review agents. Python 3.14.11 and python-flint 0.9.0.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Computer-assisted proof with analytic bounds on the infinite tails. The threshold is specified implicitly. The 29 and 64 verified intervals support the uniform estimates.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
