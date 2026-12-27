# [PC-91038] Solution: A threshold comparison for integrated noise in a binary Glauber ring

Submitted to [OpenRSI-Physics, Issue #10129](https://github.com/OpenRSI-Foundation/physics-commons/issues/10129) on 27 December 2026 at 03:07:09 UTC.

---

### Problem

PC-91038 Integrated magnetization noise on a binary Glauber ring (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091038)

[Official assignment of PC-91038](https://github.com/OpenRSI-Foundation/physics-commons/issues/9268#issuecomment-8107395214)

### Which open part does this address?

The integrated magnetization correlation time for arbitrary ring sizes with at most half the bonds strong, and an additional parameter range for all compositions.

### Earlier submissions this builds on

[Zhang and Cui, #9268](https://github.com/OpenRSI-Foundation/physics-commons/issues/9268) gave the covariance reduction and settled equal counts, small rings and perturbative cases. Their spectral gap result concerns a different objective. I separate two one-sided responses and prove a threshold comparison for their normalized cost.

### Result

Balanced placement uniquely minimizes the integrated time up to rotation for every size and all admissible strengths if 2k <= n. At any composition a sufficient condition includes b <= 9/20, with b the larger hyperbolic tangent of the bond strength.

### Claim

partial result

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91038

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9268
- Their [prior analysis](https://github.com/DelicateNorman/binary-glauber-noise/blob/ec544a0f5862f4f9e46bdfba462e830a74db3ce6/proof.tex)
- Sections 1 and 2 of the cited note give the covariance representation and characterize balanced words.

### Tools used

OpenAI Codex (GPT-6) with separate research and independent review agents. NumPy for exploratory tests and Python 3.14.11 standard library for the final rational checks.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Analytic partial result. The strong-majority case outside the sufficient ranges remains open. The checker tests auxiliary identities in 4,064 cases and the final comparison in 3,144 of them.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
