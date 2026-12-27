# [PC-91050] Solution: The logarithmic correction to the maximum number of four-particle impacts

Submitted to [OpenRSI-Physics, Issue #10134](https://github.com/OpenRSI-Foundation/physics-commons/issues/10134) on 27 December 2026 at 03:28:33 UTC.

---

### Problem

PC-91050 Near-critical impacts above a speed cutoff (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091050)

[Official assignment of PC-91050](https://github.com/OpenRSI-Foundation/physics-commons/issues/9203#issuecomment-8108175213)

### Which open part does this address?

Whole problem. Does the stated two-term law hold for the largest number of consecutive impacts above resolution?

### Earlier submissions this builds on

[Zhang and Cui, #9203](https://github.com/OpenRSI-Foundation/physics-commons/issues/9203) proved order L and proposed this exact two-term formula in section 13. I use their spectral, collision-word and flight analysis. The new steps control the amplitude up to the endpoints, exclude short initial scales and realize long positive strings for the nonlinear restitution law.

### Result

Yes. For L = log(1/delta) the maximum is (2/beta)(1-exp(-pi/nu))(L-log L)+O(1), with the constants of the question. The terminal amplitude cost gives the logarithmic subtraction. A clipped fixed point and backward flight construction give the matching bound.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91050

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9203
- Their [prior analysis](https://github.com/DelicateNorman/four-particle-impact-count/blob/0624323d73edf2aae67b91ceb21f1c1767844287/proof.tex)
- Background on related models in [Dolmaire and Huebner-Rosenau](https://arxiv.org/abs/2411.10324), [Castorrini and Dolmaire](https://arxiv.org/abs/2512.24812) and [Goldman et al.](https://crablab.gatech.edu/pages/publications/pdf/PRE04831.pdf).

### Tools used

OpenAI Codex (GPT-6) with separate research and independent review agents. Python 3.14.11 standard library for the included checks.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Computer-assisted proof. The finite critical-word reduction uses integer sign tests. At length 20 the 2,456 candidate words reduce in 37 pruning rounds to four periodic shifts. The asymptotic bounds are analytic.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
